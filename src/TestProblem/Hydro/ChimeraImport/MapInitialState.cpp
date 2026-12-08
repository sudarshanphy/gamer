#include "GAMER.h"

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
struct ChimeraBracket_t { size_t Idx; double Weight; };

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
static void Chimera_ApplyCSM( double Radius_cm, std::vector<double>& State );
static std::vector<double> Chimera_SampleChimera( double Radius_cm,
                     const std::array<double, 3>& RadialUnit, bool ExtendInner );
static std::vector<double> Chimera_SampleProgenitor( double Radius_cm,
                     const std::array<double, 3>& RadialUnit, bool WindExterior );

// return the lower neighbor index and upper-neighbor weight for a query coordinate
// clamp outside queries to the nearest endpoint of a strictly increasing axis
static ChimeraBracket_t Chimera_FindBracket( const std::vector<double>& a, double q )
{
   // clamp queries outside the coordinate range to the nearest endpoint
   if ( q <= a.front() ) return {0, 0.};
   if ( q >= a.back()) return {a.size( )-2, 1.};
   // find the interval containing q and its fractional distance across that interval
   size_t i = std::upper_bound(a.begin(), a.end(), q)-a.begin()-1;
   return {i, (q-a[i])/(a[i+1]-a[i])};
}


// clamp a cosine to [-1, 1] so inverse cosine remains defined
static double Chimera_ClampCos( double q )
{
   return std::max(-1., std::min(1., q));
}


// return a pointer to one reduced source-cell state in resident storage
// flatten grid, phi, theta and radius indices without reading source files
static const double* Chimera_GetCell( size_t grid, size_t p, size_t t, size_t r )
{
   if ( !Chimera_ResidentReady )
      Chimera_Require(false,"preload source before mapping; on-demand file reads are disabled");
   return Chimera_ResidentState.data() +
          (((grid*Chimera_PhiCenter.size()+p)*Chimera_ThetaVolumeCenter.size()+t)
            *Chimera_RadiusVolumeCenter.size()+r)*Chimera_NVar;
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
   for ( size_t j = CHIM_SPECIES_BEGIN;j<State.size();++j ) State[j] /= total;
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
   size_t GridID = (Theta >= pi/4. && Theta <= 3.*pi/4. && std::abs(Phi) <= 3.*pi/4. && !IsCorner)?0:1;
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
   ChimeraBracket_t b[3] = {Chimera_FindBracket(Chimera_RadiusVolumeCenter, Radius_cm*Radius_cm*Radius_cm/3.), Chimera_FindBracket(Chimera_ThetaVolumeCenter, 1.-std::cos(Theta)), Chimera_FindBracket(Chimera_PhiCenter, Phi)};
   std::vector<double> State(Chimera_NVar, 0.);
   // combine the eight neighboring cells using the product of their coordinate weights
   for ( size_t k = 0;k<2;++k) for (size_t j = 0;j<2;++j) for (size_t i = 0;i<2;++i )
   {
      double Weight = (i?b[0].Weight:1.-b[0].Weight)*(j?b[1].Weight:1.-b[1].Weight)*(k?b[2].Weight:1.-b[2].Weight);
      const double* CellState = Chimera_GetCell(GridID, b[2].Idx+k, b[1].Idx+j, b[0].Idx+i);
      for ( size_t v = 0;v<Chimera_NVar;++v ) State[v] += Weight*CellState[v];
   }
   // convert the interpolated physical spherical components once, in the owning patch frame.
   double VelCartesian[3];
   Chimera_Spherical2Cartesian( Theta, Phi, State[CHIM_VELX], State[CHIM_VELY], State[CHIM_VELZ],
                               GridID==1, VelCartesian );
   for ( int d=0; d<3; d++ )    State[CHIM_VELX+d] = VelCartesian[d];
   if ( Radius_cm == 0. ) State[CHIM_VELX] = State[CHIM_VELY] = State[CHIM_VELZ] = 0.;
   return State;
}


// interpolate thermodynamic and composition fields at radial cell centers
// interpolate radial velocity at outer edges and rotate it into cartesian components
// outside the last progenitor edge, apply the csm prescription only when enabled
static std::vector<double> Chimera_SampleProgenitor( double Radius_cm, const std::array<double, 3>& RadialUnit,
                                                     bool WindExterior )
{
   Chimera_Require(WindExterior || Radius_cm <= Chimera_ProgenitorRadiusEdge.back(), "outside star: enable r^-2 exterior or enlarge profile");
   if ( Radius_cm > Chimera_ProgenitorRadiusEdge.back() )
   {
      // copy every primitive from the last complete progenitor row before applying exterior profiles
      std::vector<double> State(Chimera_ProgenitorState.end()-Chimera_NVar, Chimera_ProgenitorState.end());
      Chimera_ApplyCSM(Radius_cm,State);
      return State;
   }
   const double SampleRadius_cm = Radius_cm;
   // use cell centers for thermodynamic fields and outer edges for radial velocity
   ChimeraBracket_t b = Chimera_FindBracket(Chimera_ProgenitorRadiusCenter, SampleRadius_cm), vel = Chimera_FindBracket(Chimera_ProgenitorRadiusEdge, SampleRadius_cm);
   std::vector<double> State(Chimera_NVar);
   for ( size_t v = 0;v<Chimera_NVar;++v) State[v] = (1.-b.Weight)*Chimera_ProgenitorState[b.Idx*Chimera_NVar+v]+b.Weight*Chimera_ProgenitorState[(b.Idx+1 )*Chimera_NVar+v];
   double VelR = (1.-vel.Weight)*Chimera_ProgenitorState[vel.Idx*Chimera_NVar+CHIM_VELX]
                   + vel.Weight*Chimera_ProgenitorState[(vel.Idx+1)*Chimera_NVar+CHIM_VELX];
   Chimera_Radial2Cartesian( VelR, RadialUnit.data(), State.data()+CHIM_VELX );
   return State;
}


// extend the surface density, temperature and pressure with an r^-2 circumstellar profile
// set all velocity components to zero and retain surface composition and specific internal energy
static void Chimera_ApplyCSM( double Radius_cm, std::vector<double>& State )
{
   // scale density, temperature and pressure by the squared surface-to-query radius ratio
   double f = std::pow(Chimera_ProgenitorRadiusEdge.back()/Radius_cm, 2.);
   State[CHIM_DENS] *= f;
   State[CHIM_TEMP] *= f;
   State[CHIM_PRES] *= f;
   // supplied flash exterior prescription
   State[CHIM_VELX] = State[CHIM_VELY] = State[CHIM_VELZ] = 0.;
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
      Aux_Message(stdout,"   Flash-X mapping: stored Nr=%zu, cutoff C index=%zu, retained radial cells=%zu; bridge %.17g -> %.17g cm\n",
                  StoredNR,Cutoff,RetainedNR,Start,End);
}

// copy the fixed yin reference cell from resident storage into the bridge state
// this state supplies the inner thermodynamic values and radial velocity for every bridge direction
void Chimera_PrepareFlashXBridge()
{
   if ( !Chimera_FlashXMapping ) return;
   const double *Reference = Chimera_GetCell(0,Chimera_FlashXPhi,Chimera_FlashXTheta,Chimera_FlashXRadius);
   Chimera_FlashXReference.assign(Reference,Reference+Chimera_NVar);
}

// linearly bridge density, temperature, pressure and specific internal energy between fixed endpoints
// bridge radial velocity to the progenitor row edge and suppress transverse motion
// sample composition, electron fraction and mean nuclear abundance from the progenitor at the query radius
static std::vector<double> Chimera_SampleFlashXBridge( double Radius_cm,
                    const std::array<double,3>& RadialUnit, double Start, double End )
{
   Chimera_Require(!Chimera_FlashXReference.empty(),"Flash-X bridge was not prepared before sampling");
   // take composition, electron fraction and mean nuclear abundance from the local progenitor
   std::vector<double> State = Chimera_SampleProgenitor(Radius_cm,RadialUnit,false);
   const double *Outer = Chimera_ProgenitorState.data()+Chimera_FlashXProgenitor*Chimera_NVar;
   // increase the progenitor contribution linearly from zero to one across the bridge
   const double Weight = (Radius_cm-Start)/(End-Start);
   for ( const int v : {CHIM_DENS,CHIM_TEMP,CHIM_PRES,CHIM_EINT_SPEC} )
      State[v] = (1.-Weight)*Chimera_FlashXReference[v]+Weight*Outer[v];
   // use the progenitor row edge as the radial-velocity endpoint
   const double VelWeight = (Radius_cm-Start)/
                            (Chimera_ProgenitorRadiusEdge[Chimera_FlashXProgenitor]-Start);
   const double VelR = (1.-VelWeight)*Chimera_FlashXReference[CHIM_VELX]+VelWeight*Outer[CHIM_VELX];
   // flash-x's spherical bridge suppresses both transverse components. rotate
   // that same physical radial vector into our full cartesian target frame.
   Chimera_Radial2Cartesian(VelR,RadialUnit.data(),State.data()+CHIM_VELX);
   return State;
}

// select chimera, bridge or progenitor data from a position relative to the stellar center in cm
// return cgs primitive fields with cartesian velocities and normalized mass fractions
std::vector<double> Chimera_Sample( double x, double y, double z, double JoinStart_cm, double JoinEnd_cm, bool ExtendInner,
                                    bool WindExterior )
{
   Chimera_Require(!Chimera_ProgenitorRadiusEdge.empty(), "no progenitor is loaded");
   const bool ProgenitorOnly = Chimera_RadiusEdge.empty();
   if ( !ProgenitorOnly )
   {
      Chimera_Require(JoinStart_cm>0 && JoinEnd_cm >= JoinStart_cm && JoinStart_cm <= Chimera_RadiusEdge.back(), "invalid bridge radii");
      Chimera_Require(JoinEnd_cm <= Chimera_ProgenitorRadiusEdge.back(), "bridge extends outside progenitor");
   }
   // measure the query radius and radial direction relative to the stellar center
   double Radius_cm = std::sqrt(x*x+y*y+z*z);
   std::array<double, 3> RadialUnit = {{1., 0., 0.}};
   if ( Radius_cm>0. ) RadialUnit = {{x/Radius_cm, y/Radius_cm, z/Radius_cm}};
   std::vector<double> State;
   if ( ProgenitorOnly )
   {
      if ( Radius_cm == 0. ) RadialUnit = {{0., 0., 0.}};
      State = Chimera_SampleProgenitor(Radius_cm, RadialUnit, WindExterior);
   }
   else if ( Radius_cm <= JoinStart_cm) State = Chimera_SampleChimera(Radius_cm, RadialUnit, ExtendInner );
   else if ( Chimera_FlashXMapping && Radius_cm<=JoinEnd_cm )
      State = Chimera_SampleFlashXBridge(Radius_cm,RadialUnit,JoinStart_cm,JoinEnd_cm);
   else if ( Radius_cm<JoinEnd_cm )
   {
      State = Chimera_SampleChimera(JoinStart_cm, RadialUnit, ExtendInner);
      auto OuterState = Chimera_SampleProgenitor(JoinEnd_cm, RadialUnit, false);
      double Weight = (Radius_cm-JoinStart_cm)/(JoinEnd_cm-JoinStart_cm);
      for ( size_t v = 0;v<Chimera_NVar;++v) State[v] = (1.-Weight )*State[v]+Weight*OuterState[v];
   }
   else State = Chimera_SampleProgenitor(Radius_cm, RadialUnit, WindExterior);
   Chimera_NormalizeMassFractions(State);
   for ( double v:State) Chimera_Require(std::isfinite(v), "nonfinite mapped state" );
   Chimera_Require(State[CHIM_DENS]>0 && State[CHIM_TEMP]>0 && State[CHIM_PRES]>0 && State[CHIM_YE] >= 0 && State[CHIM_YE] <= 1, "invalid thermodynamic state");
   return State;
}


// calculate the bytes needed for both grids of retained source primitives on one mpi rank
// return zero for a progenitor-only model and reject address-space overflow
size_t Chimera_SourceSizeBytes()
{
   if ( Chimera_RadiusEdge.empty() ) return 0; // radial-only progenitor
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
   if ( Bytes == 0 || Chimera_ResidentReady ) return Bytes;
   try { Chimera_ResidentState.resize(Bytes/sizeof(double)); }
   catch ( const std::bad_alloc& )
   {
      Chimera_Require( false, "cannot allocate resident source; provide more memory per MPI rank" );
   }
   const size_t NP = Chimera_PhiCenter.size(), NT = Chimera_ThetaVolumeCenter.size();
   const size_t NR = Chimera_RadiusVolumeCenter.size();
   // at most 4 phi x all theta x 128 radial cells of full composition in temporary storage.
   for ( size_t g=0; g<2; ++g )
   for ( size_t p=0; p<NP; p+=4 )
   for ( size_t r=0; r<NR; r+=128 )
   {
      const size_t Np = std::min<size_t>(4,NP-p), Nr = std::min<size_t>(128,NR-r);
      std::vector<double> Slab;
#     ifndef SERIAL
      // rank 0 reads full native composition once; broadcast only the reduced state.
      // all hdf5 and mpi operations precede threaded sampling.
      const size_t Values = Np*NT*Nr*Chimera_NVar;
      Chimera_Require( Values <= size_t(std::numeric_limits<int>::max()), "preload broadcast slab exceeds MPI count limit" );
      if ( MPI_Rank == 0 ) Slab = Chimera_ReadStateTile(g,p,0,r,Np,NT,Nr);
      else Slab.resize(Values);
      MPI_Bcast(Slab.data(),int(Values),MPI_DOUBLE,0,MPI_COMM_WORLD);
#     else
      Slab = Chimera_ReadStateTile(g,p,0,r,Np,NT,Nr);
#     endif
      for ( size_t ip=0; ip<Np; ++ip )
      for ( size_t t=0; t<NT; ++t )
      {
         const double *From = Slab.data()+(ip*NT+t)*Nr*Chimera_NVar;
         double *To = Chimera_ResidentState.data()+(((g*NP+p+ip)*NT+t)*NR+r)*Chimera_NVar;
         std::copy(From,From+Nr*Chimera_NVar,To);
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
