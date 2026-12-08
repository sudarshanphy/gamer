#include "GAMER.h"

// Mapping flow: MapInitialState chooses the region in one if/else sequence.
// Below are the interpolation helpers and the CHIMERA preload/cleanup routines.
// All mapped State values remain in cgs; SetGridIC later converts them to code units.

#if ( MODEL == HYDRO && defined SUPPORT_HDF5 )
#include "Chimera_State.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <new>
#include <string>
#include <vector>

// store the lower neighbor index and the weight of the upper neighbor
struct ChimeraBracket_t
{
   size_t Idx;      // lower neighbour
   double Weight;   // contribution of the upper neighbour
};

// populate immutable source storage before threaded mapping
static std::vector<double> Chimera_ResidentState;
static bool Chimera_ResidentReady = false;
static bool Chimera_FlashXMapping = false;
static size_t Chimera_FlashXRadius = 0;
static std::vector<double> Chimera_FlashXReference;
// use zero-based yin theta 14, phi 59 and progenitor row 425 for the flash-x bridge
static const size_t Chimera_FlashXTheta = 14, Chimera_FlashXPhi = 59, Chimera_FlashXProgenitor = 425;

// local interpolation and sampling helpers
static ChimeraBracket_t Chimera_FindBracket( const std::vector<double>& a, double q );
static double Chimera_ClampCos( double q );
static const double* Chimera_GetCell( size_t grid, size_t p, size_t t, size_t r );
static void Chimera_NormalizeMassFractions( std::vector<double>& State );
static std::vector<double> Chimera_SampleChimera( double Radius_cm,
                     const std::array<double, 3>& RadialUnit, bool ExtendInner );
static std::vector<double> Chimera_SampleProgenitor( double Radius_cm,
                     const std::array<double, 3>& RadialUnit );

// return the lower neighbor index and upper-neighbor weight for a query coordinate
// clamp outside queries to the nearest endpoint of a strictly increasing axis
static ChimeraBracket_t Chimera_FindBracket( const std::vector<double> &Coordinates, const double Position )
{
   // Outside the sampled centres, use the nearest endpoint value.
   if ( Position <= Coordinates.front() )
   {
      return {0, 0.0};
   }
   else if ( Position >= Coordinates.back() )
   {
      return {Coordinates.size()-2, 1.0};
   }

   // Find Coordinates[Left] <= Position < Coordinates[Left+1].
   // upper_bound uses a binary search, which is important for repeated cell mapping.
   const size_t Left = std::upper_bound(Coordinates.begin(), Coordinates.end(), Position)-Coordinates.begin()-1;
   const double Weight = (Position-Coordinates[Left])/(Coordinates[Left+1]-Coordinates[Left]);
   return {Left, Weight};
}

// clamp a cosine to [-1, 1] so inverse cosine remains defined
static double Chimera_ClampCos( double q )
{
   return std::max(-1., std::min(1., q));
}

// return a pointer to one reduced source-cell state in resident storage
// flatten grid, phi, theta and radius indices without reading source files
static const double* Chimera_GetCell( const size_t Grid, const size_t Phi, const size_t Theta, const size_t Radius )
{
   if ( !Chimera_ResidentReady )
   {
      Chimera_Require(false, "preload source before mapping; on-demand file reads are disabled");
   }

   // Each source cell stores Chimera_NVar consecutive primitive values.
   // The surrounding array order is [grid][phi][theta][radius][variable].
   const size_t CellIndex = ((Grid*Chimera_PhiCenter.size()+Phi)*Chimera_ThetaVolumeCenter.size()+Theta)
                             *Chimera_RadiusVolumeCenter.size()+Radius;
   return Chimera_ResidentState.data()+CellIndex*Chimera_NVar;
}

// clip small negative roundoff and normalize mapped species plus auxiliary mass
// leave electron fraction and mean nuclear abundance outside the species normalization
static void Chimera_NormalizeMassFractions( std::vector<double>& State )
{
   double total = 0.;
   for ( size_t j = CHIM_SPECIES_BEGIN;j<State.size();++j )
   {
      Chimera_Require(State[j] >= -1.e-12 && std::isfinite(State[j]), "invalid mapped composition");
      State[j] = std::max(0., State[j]);
      total += State[j];
   }
   Chimera_Require(total>0., "empty composition");
   for ( size_t j = CHIM_SPECIES_BEGIN;j<State.size();++j )
   {
      State[j] /= total;
   }
}

// select the owning yin or yang patch and interpolate eight neighboring source cells
// use volume coordinates for radius and polar angle, then rotate velocity into cartesian components
static std::vector<double> Chimera_SampleChimera( double Radius_cm, const std::array<double, 3>& RadialUnit, bool ExtendInner )
{
   const double pi = std::acos(-1.);
   Chimera_Require(Radius_cm <= Chimera_RadiusEdge.back()*(1.+1.e-14), "outside CHIMERA radial coverage");
   Chimera_Require(ExtendInner || Radius_cm >= Chimera_RadiusEdge.front(), "inside CHIMERA radial hole: choose an explicit inner treatment");
   double Theta = std::acos(Chimera_ClampCos(RadialUnit[2]));
   double Phi = std::atan2(RadialUnit[1], RadialUnit[0]);
   // same yin ownership and corner exclusion as simulation_initblock.f90.
   bool IsCorner = false;
   if ( std::abs(Phi)>pi/2. )
   {
      double CotPhi = std::cos(Phi)/std::sin(Phi);
      IsCorner = 2.*RadialUnit[2]*RadialUnit[2]+CotPhi*CotPhi>1.;
   }
   size_t GridID;
   if ( Theta >= pi/4. && Theta <= 3.*pi/4. && std::abs(Phi) <= 3.*pi/4. && !IsCorner )
   {
      GridID = 0; // Yin owns this position.
   }
   else
   {
      GridID = 1; // Use Yang where Yin does not own the position.
   }
   if ( GridID == 1 )
   {
      // r maps global/yin coordinates to yang; r is its own inverse.
      Theta = std::acos(Chimera_ClampCos(RadialUnit[1]));
      Phi = std::atan2(RadialUnit[2], -RadialUnit[0]);
   }
   const double eps = 1.e-10;
   Chimera_Require(Theta >= Chimera_ThetaEdge.front()-eps && Theta <= Chimera_ThetaEdge.back()+eps && Phi >= Chimera_PhiEdge.front()-eps && Phi <= Chimera_PhiEdge.back()+eps,
   "selected Yin/Yang patch does not cover coordinate");
   // bracket radius in volume coordinates, polar angle in solid-angle coordinates and azimuth
   ChimeraBracket_t Bracket[3];
   Bracket[0] = Chimera_FindBracket( Chimera_RadiusVolumeCenter, Radius_cm*Radius_cm*Radius_cm/3.0 );
   Bracket[1] = Chimera_FindBracket( Chimera_ThetaVolumeCenter, 1.0-std::cos(Theta) );
   Bracket[2] = Chimera_FindBracket( Chimera_PhiCenter, Phi );

   // For each coordinate, the lower neighbour contributes (1-w), the upper w.
   const double RadialWeight[2]  = {1.0-Bracket[0].Weight, Bracket[0].Weight};
   const double PolarWeight[2]   = {1.0-Bracket[1].Weight, Bracket[1].Weight};
   const double AzimuthWeight[2] = {1.0-Bracket[2].Weight, Bracket[2].Weight};
   std::vector<double> State(Chimera_NVar, 0.0);

   // Add the eight neighbours in the same radius/theta/phi order as the source.
   for ( size_t k=0; k<2; k++ )
   {
      for ( size_t j=0; j<2; j++ )
      {
         for ( size_t i=0; i<2; i++ )
         {
            const double Weight = RadialWeight[i]*PolarWeight[j]*AzimuthWeight[k];
            const double *CellState = Chimera_GetCell( GridID, Bracket[2].Idx+k,
                                                        Bracket[1].Idx+j, Bracket[0].Idx+i );
            for ( size_t v=0; v<Chimera_NVar; v++ )
            {
               State[v] += Weight*CellState[v];
            }
         } // radial neighbours
      } // polar neighbours
   } // azimuthal neighbours
   // convert the interpolated physical spherical components once, in the owning patch frame.
   double VelCartesian[3];
   Chimera_Spherical2Cartesian( Theta, Phi, State[CHIM_VELX], State[CHIM_VELY], State[CHIM_VELZ],
                               GridID==1, VelCartesian );
   for ( int d=0; d<3; d++ )
   {
      State[CHIM_VELX+d] = VelCartesian[d];
   }
   if ( Radius_cm == 0. )
   {
      State[CHIM_VELX] = State[CHIM_VELY] = State[CHIM_VELZ] = 0.;
   }
   return State;
}

// interpolate thermodynamic and composition fields at radial cell centers
// interpolate radial velocity at outer edges and rotate it into cartesian components
// this helper samples the star only; CSM is handled separately
static std::vector<double> Chimera_SampleProgenitor( double Radius_cm, const std::array<double, 3>& RadialUnit )
{
   Chimera_Require(Radius_cm <= Chimera_ProgenitorRadiusEdge.back(), "progenitor query lies outside the star");
   // Scalars live at shell centres. Radial velocities live at shell outer edges.
   const ChimeraBracket_t Scalar = Chimera_FindBracket( Chimera_ProgenitorRadiusCenter, Radius_cm );
   const ChimeraBracket_t Velocity = Chimera_FindBracket( Chimera_ProgenitorRadiusEdge, Radius_cm );
   const size_t ScalarLeft = Scalar.Idx*Chimera_NVar;
   const size_t ScalarRight = (Scalar.Idx+1)*Chimera_NVar;
   std::vector<double> State(Chimera_NVar);

   for ( size_t v=0; v<Chimera_NVar; v++ )
   {
      State[v] = (1.0-Scalar.Weight)*Chimera_ProgenitorState[ScalarLeft+v]
                           + Scalar.Weight*Chimera_ProgenitorState[ScalarRight+v];
   }

   const size_t VelocityLeft = Velocity.Idx*Chimera_NVar+CHIM_VELX;
   const size_t VelocityRight = (Velocity.Idx+1)*Chimera_NVar+CHIM_VELX;
   const double VelocityR = (1.0-Velocity.Weight)*Chimera_ProgenitorState[VelocityLeft]
                               + Velocity.Weight*Chimera_ProgenitorState[VelocityRight];
   Chimera_Radial2Cartesian( VelocityR, RadialUnit.data(), State.data()+CHIM_VELX );
   return State;
}

// derive the native chimera cutoff and progenitor bridge endpoint from fixed source indices
// retain the source neighbors needed at the cutoff and enable the flash-x bridge
// the cutoff and progenitor endpoint determine where chimera sampling ends and the bridge ends
void Chimera_ConfigureFlashXMapping( double &JoinStart_cm, double &JoinEnd_cm )
{
   Chimera_Require(!Chimera_NativeRadiusCenter.empty(),
                    "Flash-X mapping requires native /mesh/x_cf radial centers");
   const size_t StoredNR = Chimera_NativeRadiusCenter.size();
   Chimera_Require(StoredNR>21,"Flash-X mapping requires at least 22 stored radial entries");
   const size_t Cutoff = StoredNR-21; // fortran nx_chim-20 -> zero-based index
   Chimera_Require(Cutoff>=Chimera_RadialOffset &&
                    Cutoff-Chimera_RadialOffset<Chimera_RadiusVolumeCenter.size(),
                    "Flash-X cutoff lies outside physical radial_index_bound");
   Chimera_Require(Chimera_ThetaVolumeCenter.size()>Chimera_FlashXTheta &&
                    Chimera_PhiCenter.size()>Chimera_FlashXPhi,
                    "Flash-X bridge requires Yin theta index 15 and phi index 60 (Fortran)");
   Chimera_Require(Chimera_ProgenitorRadiusCenter.size()>Chimera_FlashXProgenitor,
                    "Flash-X bridge requires progenitor row 426 (Fortran)");
   // the native center at the cutoff ends chimera mapping and starts the bridge
   const double Start = Chimera_NativeRadiusCenter[Cutoff];
   // the selected progenitor center ends the bridge, independently of the stellar surface
   const double End = Chimera_ProgenitorRadiusCenter[Chimera_FlashXProgenitor];
   Chimera_Require(Start>0. && End>Start &&
                    Chimera_ProgenitorRadiusEdge[Chimera_FlashXProgenitor]>Start,
                    "invalid Flash-X bridge endpoints");
   JoinStart_cm = Start; JoinEnd_cm = End;
   Chimera_FlashXRadius = Cutoff-Chimera_RadialOffset;
   // retain the exact reference cell and all neighbors needed to interpolate
   // at/below the cutoff. a valid neighbor above the center is kept if needed.
   const auto Bracket = Chimera_FindBracket(Chimera_RadiusVolumeCenter,Start*Start*Start/3.);
   const size_t RetainedNR = std::max(Chimera_FlashXRadius+1,Bracket.Idx+2);
   Chimera_Require(RetainedNR>=2 && Start>=Chimera_RadiusEdge[Chimera_FlashXRadius] &&
                    Start<=Chimera_RadiusEdge[Chimera_FlashXRadius+1],
                    "Flash-X reference x_cf lies outside its radial cell");
   Chimera_RadiusVolumeCenter.resize(RetainedNR);
   Chimera_RadiusEdge.resize(RetainedNR+1);
   Chimera_FlashXReference.clear();
   Chimera_FlashXMapping = true;
   if ( MPI_Rank==0 )
   {
      Aux_Message(stdout,"   Flash-X mapping: stored Nr=%zu, cutoff C index=%zu, retained radial cells=%zu; bridge %.17g -> %.17g cm\n",
                  StoredNR,Cutoff,RetainedNR,Start,End);
   }
}

// copy the fixed yin reference cell from resident storage into the bridge state
// this state supplies the inner thermodynamic values and radial velocity for every bridge direction
void Chimera_PrepareFlashXBridge()
{
   if ( !Chimera_FlashXMapping )
   {
      return;
   }
   const double *Reference = Chimera_GetCell(0,Chimera_FlashXPhi,Chimera_FlashXTheta,Chimera_FlashXRadius);
   Chimera_FlashXReference.assign(Reference,Reference+Chimera_NVar);
}

//-------------------------------------------------------------------------------------------------------
// Function    :  MapInitialState
// Description :  Select the core, CHIMERA, transition, progenitor or CSM state at one position
// Parameter   :  x/y/z : GAMER code-unit position; lv : refinement level
//                CoreRadius/CoreDensity/CorePressure and JoinStart/JoinEnd : cgs units
//                ArgonSlot : Ar40 entry in the retained species list
//                ExtendInner/WindExterior : inner/exterior sampling policies
//                InCore/InCSM : returned flags used to select the EOS initialization policy
// Return      :  Primitive State in cgs units; velocities are Cartesian and species are fractions
// Note        :  CoreRadius=0 disables core replacement when integrating original source mass.
//-------------------------------------------------------------------------------------------------------
std::vector<double> MapInitialState( const double x, const double y, const double z, const int lv,
   const double CoreRadius, const double CoreDensity, const double CorePressure, const size_t ArgonSlot,
   const double JoinStart, const double JoinEnd, const bool ExtendInner, const bool WindExterior,
   bool &InCore, bool &InCSM )
{
   // 1. Find the patch-centre radius for the whole-patch cutout rule.
   //    Also find the cell position in cm for sampling the stellar model.
   const double Position[3] = {x, y, z};
   const double PatchWidth = PS1*amr->dh[lv];
   double PatchRadiusSquared = 0.0;
   double CellPosition_cm[3], CellRadiusSquared = 0.0;

   for ( int d=0; d<3; d++ )
   {
      const double PatchCenter = ( std::floor(Position[d]/PatchWidth) + 0.5 )*PatchWidth;
      const double Distance = (PatchCenter-amr->BoxCenter[d])*UNIT_L;
      PatchRadiusSquared += Distance*Distance;

      CellPosition_cm[d] = (Position[d]-amr->BoxCenter[d])*UNIT_L;
      CellRadiusSquared += CellPosition_cm[d]*CellPosition_cm[d];
   }

   const double Radius_cm = std::sqrt(CellRadiusSquared);
   InCore = CoreRadius > 0.0 && PatchRadiusSquared <= CoreRadius*CoreRadius;
   InCSM = false;

   // 2. Core: prescribe a uniform, stationary Ar40 state.
   //    Zero initialization gives zero velocity. Its pressure will determine
   //    internal energy in the EOS call; no temperature guess is supplied.
   std::vector<double> State;
   if ( InCore )
   {
      State.assign( Chimera_NVar, 0.0 );
      State[CHIM_DENS] = CoreDensity;
      State[CHIM_PRES] = CorePressure;
      State[CHIM_SPECIES_BEGIN+ArgonSlot] = 1.0;
      State[CHIM_YE] = 18.0/40.0;
#     if ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
      State[CHIM_SUMY] = 1.0/40.0;
#     endif
      return State;
   } // if (InCore): uniform core

   // 3. Outside the core, check the source limits and obtain the radial direction.
   Chimera_Require( !Chimera_ProgenitorRadiusEdge.empty(), "no progenitor is loaded" );
   const bool ProgenitorOnly = Chimera_RadiusEdge.empty();
   const double SurfaceRadius = Chimera_ProgenitorRadiusEdge.back();

   if ( !ProgenitorOnly )
   {
      Chimera_Require( JoinStart>0.0 && JoinEnd>=JoinStart && JoinStart<=Chimera_RadiusEdge.back(),
                        "invalid bridge radii" );
      Chimera_Require( JoinEnd<=SurfaceRadius, "bridge extends outside progenitor" );
   }

   std::array<double, 3> RadialUnit = {{1.0, 0.0, 0.0}};
   if ( Radius_cm > 0.0 )
   {
      for ( int d=0; d<3; d++ )
      {
         RadialUnit[d] = CellPosition_cm[d]/Radius_cm;
      }
   }
   else if ( ProgenitorOnly )
   {
      for ( int d=0; d<3; d++ )
      {
         RadialUnit[d] = 0.0;
      }
   }

   // 4. Select the region. These are the only branches that choose the source state.
   if ( !ProgenitorOnly && Radius_cm <= JoinStart )
   {
      // CHIMERA: interpolate the owning Yin/Yang grid and rotate its velocity.
      State = Chimera_SampleChimera( Radius_cm, RadialUnit, ExtendInner );
   } // CHIMERA region
   else if ( !ProgenitorOnly &&
             (Radius_cm < JoinEnd || (Chimera_FlashXMapping && Radius_cm == JoinEnd)) )
   {
      // Transition: interpolate from the CHIMERA endpoint to the progenitor endpoint.
      const double Weight = (Radius_cm-JoinStart)/(JoinEnd-JoinStart);

      if ( Chimera_FlashXMapping )
      {
         // Flash-X: composition comes from the progenitor at this radius.
         // Only rho, T, P and specific energy blend the fixed reference states.
         Chimera_Require( !Chimera_FlashXReference.empty(), "Flash-X bridge was not prepared before sampling" );
         State = Chimera_SampleProgenitor( Radius_cm, RadialUnit );
         const double *Outer = Chimera_ProgenitorState.data()+Chimera_FlashXProgenitor*Chimera_NVar;
         const int Field[4] = {CHIM_DENS, CHIM_TEMP, CHIM_PRES, CHIM_EINT_SPEC};

         for ( int n=0; n<4; n++ )
         {
            const int v = Field[n];
            State[v] = (1.0-Weight)*Chimera_FlashXReference[v] + Weight*Outer[v];
         }

         // Radial velocity uses the progenitor row's OUTER EDGE as its endpoint.
         // There is no transverse velocity in the bridge.
         const double VelocityWeight = (Radius_cm-JoinStart)/
            (Chimera_ProgenitorRadiusEdge[Chimera_FlashXProgenitor]-JoinStart);
         const double VelocityR = (1.0-VelocityWeight)*Chimera_FlashXReference[CHIM_VELX]
                                  + VelocityWeight*Outer[CHIM_VELX];
         Chimera_Radial2Cartesian( VelocityR, RadialUnit.data(), State.data()+CHIM_VELX );
      } // Flash-X transition
      else
      {
         // Generic input: interpolate every primitive between the two endpoints.
         State = Chimera_SampleChimera( JoinStart, RadialUnit, ExtendInner );
         const std::vector<double> OuterState = Chimera_SampleProgenitor( JoinEnd, RadialUnit );

         for ( size_t v=0; v<Chimera_NVar; v++ )
         {
            State[v] = (1.0-Weight)*State[v] + Weight*OuterState[v];
         }
      } // generic transition
   } // transition region
   else if ( Radius_cm <= SurfaceRadius )
   {
      // Progenitor: interpolate the 1D radial profile inside the stellar surface.
      State = Chimera_SampleProgenitor( Radius_cm, RadialUnit );
   } // progenitor region
   else
   {
      // CSM: copy the last complete progenitor row, then apply its r^-2 exterior.
      // The EOS uses the resulting rho and T; velocities are zero.
      Chimera_Require( WindExterior, "outside star: enable r^-2 exterior or enlarge profile" );
      InCSM = true;
      const double Factor = std::pow(SurfaceRadius/Radius_cm, 2.0);
      const size_t SurfaceOffset = Chimera_ProgenitorState.size()-Chimera_NVar;
      State.resize(Chimera_NVar);

      for ( size_t v=0; v<Chimera_NVar; v++ )
      {
         State[v] = Chimera_ProgenitorState[SurfaceOffset+v];
      }

      State[CHIM_DENS] *= Factor;
      State[CHIM_TEMP] *= Factor;
      State[CHIM_PRES] *= Factor;
      for ( int d=0; d<3; d++ )
      {
         State[CHIM_VELX+d] = 0.0;
      }
   } // CSM region

   // 5. Normalize interpolated fractions and reject an invalid mapped state.
   Chimera_NormalizeMassFractions(State);
   for ( size_t v=0; v<Chimera_NVar; v++ )
   {
      Chimera_Require( std::isfinite(State[v]), "nonfinite mapped state" );
   }
   Chimera_Require( State[CHIM_DENS]>0.0 && State[CHIM_TEMP]>0.0 && State[CHIM_PRES]>0.0 &&
                   State[CHIM_YE]>=0.0 && State[CHIM_YE]<=1.0, "invalid thermodynamic state" );
   return State;
}

// calculate the bytes needed for both grids of retained source primitives on one mpi rank
// return zero for a progenitor-only model and reject address-space overflow
size_t Chimera_SourceSizeBytes()
{
   if ( Chimera_RadiusEdge.empty() )
   {
      return 0;
   } // radial-only progenitor
   size_t Bytes = sizeof(double);
   for ( const size_t Extent : {size_t(2), Chimera_PhiCenter.size(),
                               Chimera_ThetaVolumeCenter.size(), Chimera_RadiusVolumeCenter.size(), Chimera_NVar} )
   {
      Chimera_Require( Extent > 0 && Bytes <= std::numeric_limits<size_t>::max()/Extent,
                       "resident source size overflows address space" );
      Bytes *= Extent;
   }
   return Bytes;
}

// report whether source sampling can use resident storage
// a progenitor-only model is already resident after loading its radial profile
bool Chimera_SourceIsResident()
{
   return Chimera_ResidentReady || Chimera_RadiusEdge.empty();
}

// read reduced source states into resident storage in bounded phi and radial slabs
// broadcast each slab from rank zero in mpi builds and enforce a nonzero memory limit in gib
size_t Chimera_PreloadSource( const double MaxGiB )
{
   Chimera_Require( std::isfinite(MaxGiB) && MaxGiB >= 0., "invalid preload memory limit" );
   const size_t Bytes = Chimera_SourceSizeBytes();
   Chimera_Require( MaxGiB == 0. || double(Bytes)/(1024.*1024.*1024.) <= MaxGiB,
                    "resident source exceeds the supplied memory limit per MPI rank" );
   if ( Bytes == 0 || Chimera_ResidentReady )
   {
      return Bytes;
   }
   try { Chimera_ResidentState.resize(Bytes/sizeof(double)); }
   catch ( const std::bad_alloc& )
   {
      Chimera_Require( false, "cannot allocate resident source; provide more memory per MPI rank" );
   }
   const size_t NP = Chimera_PhiCenter.size(), NT = Chimera_ThetaVolumeCenter.size();
   const size_t NR = Chimera_RadiusVolumeCenter.size();
   // at most 4 phi x all theta x 128 radial cells of full composition in temporary storage.
   for ( size_t g=0; g<2; ++g )
   {
      for ( size_t p=0; p<NP; p+=4 )
      {
         for ( size_t r=0; r<NR; r+=128 )
         {
            const size_t Np = std::min<size_t>(4,NP-p), Nr = std::min<size_t>(128,NR-r);
            std::vector<double> Slab;
#     ifndef SERIAL
            // rank 0 reads full native composition once; broadcast only the reduced state.
            // all hdf5 and mpi operations precede threaded sampling.
            const size_t Values = Np*NT*Nr*Chimera_NVar;
            Chimera_Require( Values <= size_t(std::numeric_limits<int>::max()), "preload broadcast slab exceeds MPI count limit" );
            if ( MPI_Rank == 0 )
            {
               Slab = Chimera_ReadStateTile(g,p,0,r,Np,NT,Nr);
            }
            else
            {
               Slab.resize(Values);
            }
            MPI_Bcast(Slab.data(),int(Values),MPI_DOUBLE,0,MPI_COMM_WORLD);
#     else
            Slab = Chimera_ReadStateTile(g,p,0,r,Np,NT,Nr);
#     endif
            for ( size_t ip=0; ip<Np; ++ip )
            {
               for ( size_t t=0; t<NT; ++t )
               {
                  const double *From = Slab.data()+(ip*NT+t)*Nr*Chimera_NVar;
                  double *To = Chimera_ResidentState.data()+(((g*NP+p+ip)*NT+t)*NR+r)*Chimera_NVar;
                  std::copy(From,From+Nr*Chimera_NVar,To);
               }
            }
         }
      }
   }
   Chimera_ResidentReady = true;
   return Bytes;
}

// release resident states and the cached bridge reference
// reset bridge flags while leaving reader metadata and progenitor records available
void Chimera_FreeMappingData()
{
   // called after all initialization threads have joined, or before loading another source.
   Chimera_ResidentReady = false;
   Chimera_FlashXMapping = false;
   Chimera_FlashXRadius = 0;
   std::vector<double>().swap(Chimera_FlashXReference);
   std::vector<double>().swap(Chimera_ResidentState);
}

#endif // hydro + hdf5
