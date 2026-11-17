// GAMER placement: src/TestProblem/Hydro/ChimeraImport/Map_Chimera.cpp

#ifndef CHIMERA_IMPORT_STANDALONE
#include "GAMER.h"
#endif

#if defined CHIMERA_IMPORT_STANDALONE || ( MODEL == HYDRO && defined SUPPORT_HDF5 )
#include "Chimera_State.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <list>
#include <string>
#include <vector>

// problem-specific interpolation cache
// =======================================================================================
struct ChimeraBracket_t { size_t Idx; double Weight; };
struct ChimeraTile_t
{
   std::array<size_t,4> Key;
   size_t NR, NTheta, NPhi;
   std::vector<double> Data;
};
static std::list<ChimeraTile_t> Chimera_Cache;
static size_t Chimera_CacheLimit;
static const size_t Chimera_TILE_R = 16, Chimera_TILE_THETA = 8, Chimera_TILE_PHI = 4;
// =======================================================================================

// source metadata owned by Read_Chimera.cpp
extern size_t Chimera_NVar;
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
static const double* Chimera_GetTileCell( const ChimeraTile_t& tile, size_t p, size_t t, size_t r );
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
// Function    :  Chimera_GetTileCell
// Description :  Locate a source cell in a flattened cached tile
// Parameter   :  tile : cached data; p/t/r : source indices
// Return      :  Pointer to one source-cell state
//-------------------------------------------------------------------------------------------------------
static const double* Chimera_GetTileCell( const ChimeraTile_t& tile, size_t p, size_t t, size_t r )
{
   return tile.Data.data()+(((p-tile.Key[1])*tile.NTheta+t-tile.Key[2])*tile.NR+r-tile.Key[3])*Chimera_NVar;
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_GetCell
// Description :  Reuse or load the source tile containing a requested cell
// Parameter   :  grid/p/t/r : source indices
// Return      :  Pointer to one source-cell state
//-------------------------------------------------------------------------------------------------------
static const double* Chimera_GetCell( size_t grid, size_t p, size_t t, size_t r )
{
   std::array<size_t, 4> Key = {{grid, p/Chimera_TILE_PHI*Chimera_TILE_PHI, t/Chimera_TILE_THETA*Chimera_TILE_THETA, r/Chimera_TILE_R*Chimera_TILE_R}};
   for ( auto it = Chimera_Cache.begin(); it != Chimera_Cache.end(); ++it )
   {
      if ( it->Key == Key )
      {
         Chimera_Cache.splice(Chimera_Cache.begin(), Chimera_Cache, it);
         return Chimera_GetTileCell(Chimera_Cache.front(), p, t, r);
      }
   }
   ChimeraTile_t tile;
   tile.Key = Key;
   tile.NPhi = std::min<size_t>(Chimera_TILE_PHI, Chimera_PhiCenter.size()-Key[1]);
   tile.NTheta = std::min<size_t>(Chimera_TILE_THETA, Chimera_ThetaVolumeCenter.size()-Key[2]);
   tile.NR = std::min<size_t>(Chimera_TILE_R, Chimera_RadiusVolumeCenter.size()-Key[3]);
   tile.Data = Chimera_ReadStateTile( grid, Key[1], Key[2], Key[3], tile.NPhi, tile.NTheta, tile.NR );
   Chimera_Cache.push_front(std::move(tile));
   if ( Chimera_Cache.size()>Chimera_CacheLimit) Chimera_Cache.pop_back( );
   return Chimera_GetTileCell(Chimera_Cache.front(), p, t, r);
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


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_ClearCache
// Description :  Release cached source tiles after initialization or before closing a source
// Parameter   :  None
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Chimera_ClearCache()
{
   Chimera_Cache.clear();
}

//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_SetCacheCapacity
// Description :  Set the maximum number of cached source tiles per rank
// Parameter   :  CacheTiles : positive tile capacity
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Chimera_SetCacheCapacity( const size_t CacheTiles )
{
   Chimera_Require( CacheTiles > 0, "cache must hold at least one tile" );
   Chimera_CacheLimit = CacheTiles;
}

#endif // standalone mapper or HYDRO + HDF5
