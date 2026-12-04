#ifndef CHIMERA_IMPORT_STANDALONE
#include "GAMER.h"
#endif

#if defined CHIMERA_IMPORT_STANDALONE || ( MODEL == HYDRO && defined SUPPORT_HDF5 )
#include "Chimera_State.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <new>
#include <string>
#include <vector>

// Immutable reduced source storage, populated once before threaded mapping.
struct ChimeraBracket_t { size_t Idx; double Weight; };
static std::vector<double> Chimera_ResidentState;
static bool Chimera_ResidentReady = false;
static bool Chimera_FlashXMapping = false;
static size_t Chimera_FlashXRadius = 0;
static std::vector<double> Chimera_FlashXReference;
static const size_t Chimera_FlashXTheta = 14, Chimera_FlashXPhi = 59, Chimera_FlashXProgenitor = 425;
// =======================================================================================

// source metadata owned by Read_Chimera.cpp
extern size_t Chimera_NVar, Chimera_RadialOffset;
extern std::vector<double> Chimera_NativeRadiusCenter;
extern std::vector<double> Chimera_RadiusEdge, Chimera_ThetaEdge, Chimera_PhiEdge;
extern std::vector<double> Chimera_RadiusVolumeCenter, Chimera_ThetaVolumeCenter, Chimera_PhiCenter;
extern std::vector<double> Chimera_ProgenitorRadiusCenter, Chimera_ProgenitorRadiusEdge, Chimera_ProgenitorState;

// problem-specific function prototypes
void Chimera_Require( bool Condition, const std::string& Message );
std::vector<double> Chimera_ReadStateTile( size_t GridID, size_t PhiIdx, size_t ThetaIdx, size_t RadiusIdx,
                                          size_t NPhiRead, size_t NThetaRead, size_t NRRead );
void Chimera_Spherical2Cartesian( double Theta, double Phi, double VelR, double VelTheta,
                                  double VelPhi, bool IsYang, double VelCartesian[] );
void Chimera_Radial2Cartesian( double VelR, const double RadialUnit[], double VelCartesian[] );
static ChimeraBracket_t Chimera_FindBracket( const std::vector<double>& a, double q );
static double Chimera_ClampCos( double q );
static const double* Chimera_GetCell( size_t grid, size_t p, size_t t, size_t r );
static void Chimera_NormalizeMassFractions( std::vector<double>& State );
static std::vector<double> Chimera_SampleChimera( double Radius_cm, const std::array<double, 3>& RadialUnit, bool ExtendInner );
static std::vector<double> Chimera_SampleProgenitor( double Radius_cm, const std::array<double, 3>& RadialUnit,
                                                     bool WindExterior );
std::vector<double> Chimera_Sample( double x, double y, double z, double JoinStart_cm, double JoinEnd_cm, bool ExtendInner,
                                    bool WindExterior );

//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_FindBracket
// Description :  Find linear interpolation neighbors with endpoint clamping
// Parameter   :  a : source coordinates; q : query coordinate
// Return      :  Lower index and upper-neighbor weight
//-------------------------------------------------------------------------------------------------------
static ChimeraBracket_t Chimera_FindBracket( const std::vector<double>& a, double q )
{
   if ( q <= a.front() ) return {0, 0.};
   if ( q >= a.back()) return {a.size( )-2, 1.};
   size_t i = std::upper_bound(a.begin(), a.end(), q)-a.begin()-1;
   return {i, (q-a[i])/(a[i+1]-a[i])};
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_ClampCos
// Description :  Keep an inverse-cosine argument inside [-1,1]
// Parameter   :  q : floating-point cosine
// Return      :  Clamped cosine
//-------------------------------------------------------------------------------------------------------
static double Chimera_ClampCos( double q )
{
   return std::max(-1., std::min(1., q));
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_GetCell
// Description :  Locate a source cell in immutable resident storage; never read files during mapping
// Parameter   :  grid/p/t/r : source indices
// Return      :  Pointer to one source-cell state
//-------------------------------------------------------------------------------------------------------
static const double* Chimera_GetCell( size_t grid, size_t p, size_t t, size_t r )
{
   if ( !Chimera_ResidentReady )
      Chimera_Require(false,"preload source before mapping; on-demand file reads are disabled");
   return Chimera_ResidentState.data() +
          (((grid*Chimera_PhiCenter.size()+p)*Chimera_ThetaVolumeCenter.size()+t)
            *Chimera_RadiusVolumeCenter.size()+r)*Chimera_NVar;
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_NormalizeMassFractions
// Description :  Normalize species plus auxiliary mass after interpolation
// Parameter   :  State : primitive state ending in fractions
// Return      :  Updated primitive state
//-------------------------------------------------------------------------------------------------------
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


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_SampleChimera
// Description :  Interpolate Yin/Yang data and rotate spherical velocity to Cartesian
// Parameter   :  Radius_cm : radius; RadialUnit : global direction; ExtendInner : inner policy
// Return      :  Cgs primitives with global Cartesian velocity
//-------------------------------------------------------------------------------------------------------
static std::vector<double> Chimera_SampleChimera( double Radius_cm, const std::array<double, 3>& RadialUnit, bool ExtendInner )
{
   const double pi = std::acos(-1.);
   Chimera_Require(Radius_cm <= Chimera_RadiusEdge.back()*(1.+1.e-14), "outside CHIMERA radial coverage");
   Chimera_Require(ExtendInner || Radius_cm >= Chimera_RadiusEdge.front(), "inside CHIMERA radial hole: choose an explicit inner treatment");
   double Theta = std::acos(Chimera_ClampCos(RadialUnit[2]));
   double Phi = std::atan2(RadialUnit[1], RadialUnit[0]);
   // Same Yin ownership and corner exclusion as Simulation_initBlock.F90.
   bool IsCorner = false;
   if ( std::abs(Phi)>pi/2. )
   {
      double CotPhi = std::cos(Phi)/std::sin(Phi);
      IsCorner = 2.*RadialUnit[2]*RadialUnit[2]+CotPhi*CotPhi>1.;
   }
   size_t GridID = (Theta >= pi/4. && Theta <= 3.*pi/4. && std::abs(Phi) <= 3.*pi/4. && !IsCorner)?0:1;
   if ( GridID == 1 )
   {
      // R maps global/Yin coordinates to Yang; R is its own inverse.
      Theta = std::acos(Chimera_ClampCos(RadialUnit[1]));
      Phi = std::atan2(RadialUnit[2], -RadialUnit[0]);
   }
   const double eps = 1.e-10;
   Chimera_Require(Theta >= Chimera_ThetaEdge.front()-eps && Theta <= Chimera_ThetaEdge.back()+eps && Phi >= Chimera_PhiEdge.front()-eps && Phi <= Chimera_PhiEdge.back()+eps,
   "selected Yin/Yang patch does not cover coordinate");
   ChimeraBracket_t b[3] = {Chimera_FindBracket(Chimera_RadiusVolumeCenter, Radius_cm*Radius_cm*Radius_cm/3.), Chimera_FindBracket(Chimera_ThetaVolumeCenter, 1.-std::cos(Theta)), Chimera_FindBracket(Chimera_PhiCenter, Phi)};
   std::vector<double> State(Chimera_NVar, 0.);
   for ( size_t k = 0;k<2;++k) for (size_t j = 0;j<2;++j) for (size_t i = 0;i<2;++i )
   {
      double Weight = (i?b[0].Weight:1.-b[0].Weight)*(j?b[1].Weight:1.-b[1].Weight)*(k?b[2].Weight:1.-b[2].Weight);
      const double* CellState = Chimera_GetCell(GridID, b[2].Idx+k, b[1].Idx+j, b[0].Idx+i);
      for ( size_t v = 0;v<Chimera_NVar;++v ) State[v] += Weight*CellState[v];
   }
   // Convert the interpolated physical spherical components once, in the owning patch frame.
   double VelCartesian[3];
   Chimera_Spherical2Cartesian( Theta, Phi, State[CHIM_VELX], State[CHIM_VELY], State[CHIM_VELZ],
                               GridID==1, VelCartesian );
   for ( int d=0; d<3; d++ )    State[CHIM_VELX+d] = VelCartesian[d];
   if ( Radius_cm == 0. ) State[CHIM_VELX] = State[CHIM_VELY] = State[CHIM_VELZ] = 0.;
   return State;
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_SampleProgenitor
// Description :  Sample radial progenitor/exterior data with Cartesian velocity
// Parameter   :  Radius_cm : radius; RadialUnit : direction; WindExterior : exterior policy
// Return      :  Cgs primitive state
//-------------------------------------------------------------------------------------------------------
static std::vector<double> Chimera_SampleProgenitor( double Radius_cm, const std::array<double, 3>& RadialUnit,
                                                     bool WindExterior )
{
   Chimera_Require(WindExterior || Radius_cm <= Chimera_ProgenitorRadiusEdge.back(), "outside star: enable r^-2 exterior or enlarge profile");
   double SampleRadius_cm = std::min(Radius_cm, Chimera_ProgenitorRadiusEdge.back());
   ChimeraBracket_t b = Chimera_FindBracket(Chimera_ProgenitorRadiusCenter, SampleRadius_cm), vel = Chimera_FindBracket(Chimera_ProgenitorRadiusEdge, SampleRadius_cm);
   std::vector<double> State(Chimera_NVar);
   for ( size_t v = 0;v<Chimera_NVar;++v) State[v] = (1.-b.Weight)*Chimera_ProgenitorState[b.Idx*Chimera_NVar+v]+b.Weight*Chimera_ProgenitorState[(b.Idx+1 )*Chimera_NVar+v];
   double VelR = (1.-vel.Weight)*Chimera_ProgenitorState[vel.Idx*Chimera_NVar+CHIM_VELX]
                   + vel.Weight*Chimera_ProgenitorState[(vel.Idx+1)*Chimera_NVar+CHIM_VELX];
   Chimera_Radial2Cartesian( VelR, RadialUnit.data(), State.data()+CHIM_VELX );
   if ( Radius_cm>Chimera_ProgenitorRadiusEdge.back() )
   {
      double f = std::pow(Chimera_ProgenitorRadiusEdge.back()/Radius_cm, 2.);
      State[CHIM_DENS] *= f;
      State[CHIM_TEMP] *= f;
      State[CHIM_PRES] *= f;
      // supplied FLASH exterior prescription
      State[CHIM_VELX] = State[CHIM_VELY] = State[CHIM_VELZ] = 0.;
   }
   return State;
}


// Match the supplied Flash-X D9.6 3D prescription. Indices are defined from
// the ORIGINAL stored dimensions, never from the physical/cropped count.
void Chimera_ConfigureFlashXMapping( double &JoinStart_cm, double &JoinEnd_cm )
{
   Chimera_Require(!Chimera_NativeRadiusCenter.empty(),
                    "Flash-X mapping requires native /mesh/x_cf radial centers");
   const size_t StoredNR = Chimera_NativeRadiusCenter.size();
   Chimera_Require(StoredNR>21,"Flash-X mapping requires at least 22 stored radial entries");
   const size_t Cutoff = StoredNR-21; // Fortran nx_chim-20 -> zero-based index
   Chimera_Require(Cutoff>=Chimera_RadialOffset &&
                    Cutoff-Chimera_RadialOffset<Chimera_RadiusVolumeCenter.size(),
                    "Flash-X cutoff lies outside physical radial_index_bound");
   Chimera_Require(Chimera_ThetaVolumeCenter.size()>Chimera_FlashXTheta &&
                    Chimera_PhiCenter.size()>Chimera_FlashXPhi,
                    "Flash-X bridge requires Yin theta index 15 and phi index 60 (Fortran)");
   Chimera_Require(Chimera_ProgenitorRadiusCenter.size()>Chimera_FlashXProgenitor,
                    "Flash-X bridge requires progenitor row 426 (Fortran)");
   const double Start = Chimera_NativeRadiusCenter[Cutoff];
   const double End = Chimera_ProgenitorRadiusCenter[Chimera_FlashXProgenitor];
   Chimera_Require(Start>0. && End>Start &&
                    Chimera_ProgenitorRadiusEdge[Chimera_FlashXProgenitor]>Start,
                    "invalid Flash-X bridge endpoints");
   JoinStart_cm = Start; JoinEnd_cm = End;
   Chimera_FlashXRadius = Cutoff-Chimera_RadialOffset;
   // Retain the exact reference cell and all neighbors needed to interpolate
   // at/below the cutoff. A valid neighbor above the center is kept if needed.
   const auto Bracket = Chimera_FindBracket(Chimera_RadiusVolumeCenter,Start*Start*Start/3.);
   const size_t RetainedNR = std::max(Chimera_FlashXRadius+1,Bracket.Idx+2);
   Chimera_Require(RetainedNR>=2 && Start>=Chimera_RadiusEdge[Chimera_FlashXRadius] &&
                    Start<=Chimera_RadiusEdge[Chimera_FlashXRadius+1],
                    "Flash-X reference x_cf lies outside its radial cell");
   Chimera_RadiusVolumeCenter.resize(RetainedNR);
   Chimera_RadiusEdge.resize(RetainedNR+1);
   Chimera_FlashXReference.clear();
   Chimera_FlashXMapping = true;
#  ifndef CHIMERA_IMPORT_STANDALONE
   if ( MPI_Rank==0 )
      Aux_Message(stdout,"   Flash-X mapping: stored Nr=%zu, cutoff C index=%zu, retained radial cells=%zu; bridge %.17g -> %.17g cm\n",
                  StoredNR,Cutoff,RetainedNR,Start,End);
#  endif
}

void Chimera_PrepareFlashXBridge()
{
   if ( !Chimera_FlashXMapping ) return;
   const double *Reference = Chimera_GetCell(0,Chimera_FlashXPhi,Chimera_FlashXTheta,Chimera_FlashXRadius);
   Chimera_FlashXReference.assign(Reference,Reference+Chimera_NVar);
}

static std::vector<double> Chimera_SampleFlashXBridge( double Radius_cm,
                    const std::array<double,3>& RadialUnit, double Start, double End )
{
   Chimera_Require(!Chimera_FlashXReference.empty(),"Flash-X bridge was not prepared before sampling");
   // Composition, Ye and SumY follow the progenitor at the query radius rather
   // than being blended from the fixed ray. Full-network Ye renormalization is
   // a separate operation and is not introduced by this bridge update.
   std::vector<double> State = Chimera_SampleProgenitor(Radius_cm,RadialUnit,false);
   const double *Outer = Chimera_ProgenitorState.data()+Chimera_FlashXProgenitor*Chimera_NVar;
   const double Weight = (Radius_cm-Start)/(End-Start);
   for ( const int v : {CHIM_DENS,CHIM_TEMP,CHIM_PRES,CHIM_EINT_SPEC} )
      State[v] = (1.-Weight)*Chimera_FlashXReference[v]+Weight*Outer[v];
   const double VelWeight = (Radius_cm-Start)/
                            (Chimera_ProgenitorRadiusEdge[Chimera_FlashXProgenitor]-Start);
   const double VelR = (1.-VelWeight)*Chimera_FlashXReference[CHIM_VELX]+VelWeight*Outer[CHIM_VELX];
   // Flash-X's spherical bridge suppresses both transverse components. Rotate
   // that same physical radial vector into our full Cartesian target frame.
   Chimera_Radial2Cartesian(VelR,RadialUnit.data(),State.data()+CHIM_VELX);
   return State;
}

//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_Sample
// Description :  Sample a radial-only profile or select CHIMERA, bridge or progenitor data
// Parameter   :  x/y/z and JoinStart_cm/JoinEnd_cm : cm; booleans : inner/exterior policies
// Return      :  Cgs primitive state; velocity is Cartesian and species are fractions
//-------------------------------------------------------------------------------------------------------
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


// Full reduced source storage. HDF5 is used only here, before any mapping threads run.
// Read bounded slabs so the full native isotope network is never retained globally.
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

bool Chimera_SourceIsResident()
{
   return Chimera_ResidentReady || Chimera_RadiusEdge.empty();
}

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
   // At most 4 phi x all theta x 128 radial cells of full composition in temporary storage.
   for ( size_t g=0; g<2; ++g )
   for ( size_t p=0; p<NP; p+=4 )
   for ( size_t r=0; r<NR; r+=128 )
   {
      const size_t Np = std::min<size_t>(4,NP-p), Nr = std::min<size_t>(128,NR-r);
      std::vector<double> Slab;
#     if !defined CHIMERA_IMPORT_STANDALONE && !defined SERIAL
      // Rank 0 reads full native composition once; broadcast only the reduced state.
      // All HDF5 and MPI operations precede threaded sampling.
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

void Chimera_FreeMappingData()
{
   // Called after all initialization threads have joined, or before loading another source.
   Chimera_ResidentReady = false;
   Chimera_FlashXMapping = false;
   Chimera_FlashXRadius = 0;
   std::vector<double>().swap(Chimera_FlashXReference);
   std::vector<double>().swap(Chimera_ResidentState);
}

#endif // standalone mapper or HYDRO + HDF5
