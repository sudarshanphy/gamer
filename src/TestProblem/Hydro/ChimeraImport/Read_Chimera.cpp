#ifndef CHIMERA_IMPORT_STANDALONE
#include "GAMER.h"
#endif

#if defined CHIMERA_IMPORT_STANDALONE || ( MODEL == HYDRO && defined SUPPORT_HDF5 )
#include "Chimera_State.h"
#include <hdf5.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// problem-specific source storage (cgs)
// =======================================================================================
static hid_t Chimera_PreparedFileID = -1;
static hid_t Chimera_PreparedStateID = -1;
static bool Chimera_UseNative = false;
static size_t Chimera_SourceReadCount = 0;
size_t Chimera_GetSourceReadCount() { return Chimera_SourceReadCount; }
static std::string Chimera_FilePrefix;
static size_t Chimera_NR, Chimera_NTheta, Chimera_NPhi, Chimera_NPhiPerFile;
static std::vector<double> Chimera_MassNumber, Chimera_ChargeNumber, Chimera_MassExcess, Chimera_BindingEnergy;
static std::vector<std::string> Chimera_NativeSpeciesNames;
static std::vector<int> Chimera_SpeciesMap;

       size_t Chimera_RadialOffset = 0; // first physical radial index in the stored file
       std::vector<double> Chimera_NativeRadiusCenter; // stored x_cf, including padding
       size_t Chimera_NVar;
       double Chimera_SourceTime, Chimera_BounceTime; // seconds
       std::vector<std::string> Chimera_SpeciesNames;
       std::vector<double> Chimera_RadiusEdge, Chimera_ThetaEdge, Chimera_PhiEdge;
       std::vector<double> Chimera_RadiusVolumeCenter, Chimera_ThetaVolumeCenter, Chimera_PhiCenter;
       std::vector<double> Chimera_ProgenitorRadiusCenter, Chimera_ProgenitorRadiusEdge, Chimera_ProgenitorState;
// =======================================================================================

// functions shared with Map_Chimera.cpp and Convert_Chimera.cpp
double Chimera_ConvertSpecificEnergy( double EintNative, double BindingPerBaryon, double Ye );

// local and source-loading function prototypes
void Chimera_Require( bool Condition, const std::string& Message );
static std::vector<hsize_t> Chimera_GetDatasetShape( hid_t dataset );
static std::vector<double> Chimera_ReadDataset( hid_t FileID, const char* name );
static void Chimera_CheckAxis( const std::vector<double>& a );
static std::string Chimera_CanonicalSpeciesName( std::string s );
static const std::vector<std::string>& Chimera_GetElementNames();
static std::string Chimera_GetIsotopeName( double a, double z );
static bool Chimera_IsSpeciesName( const std::string& label );
static std::string Chimera_GetNativePrefix( const std::string& BaseName );
static void Chimera_CompleteMassFractions( double* x, size_t count );
static std::string Chimera_GetFileName( size_t grid, size_t block );
static void Chimera_ReadProgenitor( const std::string& FileName, const std::string& SelectedSpecies );
static std::vector<double> Chimera_ReadTile( size_t grid, size_t p, size_t t, size_t r, size_t npRead, size_t ntRead,
                                             size_t nrRead );
void Chimera_FreeSource();
void Chimera_LoadProgenitor( const char *FileName, const char *SelectedSpecies );
void Chimera_LoadPrepared( const char *FileNameIn );
void Chimera_LoadNative( const char *BaseNameIn, const char *ProgenitorFileIn, const size_t FilesPerGrid,
                         const char *SelectedSpeciesIn );

//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_Require
// Description :  Reject invalid source input using GAMER error handling
// Parameter   :  Condition : true for valid data; Message : diagnostic text
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Chimera_Require( bool Condition, const std::string& Message )
{
   if ( Condition ) return;
#  ifdef CHIMERA_IMPORT_STANDALONE
   throw std::runtime_error( "CHIMERA import: " + Message );
#  else
   Aux_Error( ERROR_INFO, "CHIMERA import: %s\n", Message.c_str() );
#  endif
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_GetDatasetShape
// Description :  Read HDF5 dataset dimensions in C axis order
// Parameter   :  dataset : open HDF5 dataset identifier
// Return      :  Dataset dimensions (empty for an HDF5 scalar)
//-------------------------------------------------------------------------------------------------------
static std::vector<hsize_t> Chimera_GetDatasetShape( hid_t dataset )
{
   const hid_t space = H5Dget_space(dataset);
   Chimera_Require( space >= 0, "HDF5 operation failed" );
   const int n = H5Sget_simple_extent_ndims(space);
   const H5S_class_t type = H5Sget_simple_extent_type(space);
   if ( n < 0 || (type != H5S_SIMPLE && type != H5S_SCALAR) )
   {
      H5Sclose( space );
      Chimera_Require(false, "expected a scalar or array dataset with a valid dataspace");
   }
   std::vector<hsize_t> dims(n);
   Chimera_Require(H5Sget_simple_extent_dims(space, dims.data(), NULL) >= 0, "read shape");
   H5Sclose( space );
   return dims;
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_ReadDataset
// Description :  Read finite numeric metadata from a scalar or array dataset
// Parameter   :  FileID : open file; name : HDF5 dataset path
// Return      :  Flattened double-precision values
//-------------------------------------------------------------------------------------------------------
static std::vector<double> Chimera_ReadDataset( hid_t FileID, const char* name )
{
   const hid_t d = H5Dopen2(FileID, name, H5P_DEFAULT);
   Chimera_Require( d >= 0, "HDF5 operation failed" );
   auto dims = Chimera_GetDatasetShape(d);
   // An HDF5 scalar has no dimensions and contains one value.
   size_t n = 1;
   for ( auto x : dims )
   {
      Chimera_Require(x > 0 && n <= size_t(-1)/x, "array size overflow");
      n *= x;
   }
   std::vector<double> a(n);
   Chimera_Require(H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, a.data()) >= 0, name);
   for ( double x : a) Chimera_Require(std::isfinite(x), std::string("nonfinite ") + name );
   H5Dclose( d );
   return a;
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_CheckAxis
// Description :  Validate a strictly increasing interpolation axis
// Parameter   :  a : source coordinates
// Return      :  None
//-------------------------------------------------------------------------------------------------------
static void Chimera_CheckAxis( const std::vector<double>& a )
{
   Chimera_Require(a.size() >= 2, "axis needs at least two points");
   for ( size_t i = 1; i<a.size(); ++i) Chimera_Require(a[i] > a[i-1], "axis must increase" );
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_CanonicalSpeciesName
// Description :  Normalize case/whitespace and translate p/d/t isotope aliases
// Parameter   :  s : isotope label
// Return      :  Canonical isotope label
//-------------------------------------------------------------------------------------------------------
static std::string Chimera_CanonicalSpeciesName( std::string s )
{
   const size_t first = s.find_first_not_of(" \t\r\n"), last = s.find_last_not_of(" \t\r\n");
   s = first == std::string::npos ? "" : s.substr(first, last-first+1);
   for ( char& c:s) if ( c >= 'A' && c <= 'Z') c += ('a'-'A' );
   if ( s == "p" ) return "h1";
   if ( s == "d" ) return "h2";
   if ( s == "t" ) return "h3";
   return s;
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_GetElementNames
// Description :  Map nuclear charge to an element symbol
// Parameter   :  None
// Return      :  Element symbols indexed by Z
//-------------------------------------------------------------------------------------------------------
static const std::vector<std::string>& Chimera_GetElementNames()
{
   static const std::vector<std::string> result = []
   {
      std::istringstream in("n h he li be b c n o f ne na mg al si p s cl ar k ca sc ti v cr mn fe co ni cu zn ga ge as se br kr rb sr y zr nb mo tc ru rh pd ag cd in sn sb te i xe cs ba la ce pr nd pm sm eu gd tb dy ho er tm yb lu hf ta w re os ir pt au hg tl pb bi po at rn fr ra ac th pa u");
      std::vector<std::string> a;
      std::string s;
      while (in>>s) a.push_back(s);
      return a;
   }();
   return result;
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_GetIsotopeName
// Description :  Identify a native isotope from its mass number and charge
// Parameter   :  a : integer mass number; z : integer charge
// Return      :  Canonical isotope label
//-------------------------------------------------------------------------------------------------------
static std::string Chimera_GetIsotopeName( double a, double z )
{
   Chimera_Require(std::isfinite(a) && std::isfinite(z) && a >= 1 && z >= 0 && z<a+1 &&
   a == std::floor(a) && z == std::floor(z) && z<Chimera_GetElementNames().size(), "invalid isotope A/Z");
   return a == 1 && z == 0 ? "n" : Chimera_GetElementNames()[size_t(z)]+std::to_string(int(a));
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_IsSpeciesName
// Description :  Distinguish isotope labels from progenitor primitive labels
// Parameter   :  label : progenitor column label
// Return      :  true for an isotope label
//-------------------------------------------------------------------------------------------------------
static bool Chimera_IsSpeciesName( const std::string& label )
{
   if ( label == "n" ) return true;
   const size_t digit = label.find_first_of("0123456789");
   if ( digit == std::string::npos ) return false;
   Chimera_Require(digit>0 && label.find_first_not_of("0123456789", digit) == std::string::npos,
   "invalid progenitor isotope label");
   const auto& e = Chimera_GetElementNames();
   Chimera_Require(std::find(e.begin()+1, e.end(), label.substr(0, digit)) != e.end(), "unknown progenitor isotope");
   return true;
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_GetNativePrefix
// Description :  Select the file prefix before the grid number
// Parameter   :  BaseName : native basename or prefix
// Return      :  Prefix ending in _grid_ or _
//-------------------------------------------------------------------------------------------------------
static std::string Chimera_GetNativePrefix( const std::string& BaseName )
{
   const std::string suffix = "_grid_";
   Chimera_Require(!BaseName.empty(), "empty native basename");
   if ( BaseName.size() >= suffix.size() && BaseName.compare(BaseName.size()-suffix.size(), suffix.size(), suffix) == 0 )
      return BaseName;

// Check the first slab once and use the same naming convention for both grids.
   const std::string GridPrefix = BaseName + suffix;
   if ( std::ifstream(GridPrefix + "1_01.h5") )  return GridPrefix;
   return BaseName + "_";
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_CompleteMassFractions
// Description :  Validate fractions, retain missing mass in aux and normalize
// Parameter   :  x : fraction array ending in aux; count : array length
// Return      :  Updated fraction array
//-------------------------------------------------------------------------------------------------------
static void Chimera_CompleteMassFractions( double* x, size_t count )
{
   double sum = 0.;
   for ( size_t i = 0;i<count;++i )
   {
      Chimera_Require(std::isfinite(x[i]) && x[i] >= -1.e-12 && x[i] <= 1.+1.e-6, "invalid input mass fraction");
      x[i] = std::max(0., x[i]);
      sum += x[i];
   }
   Chimera_Require(sum <= 1.+1.e-3, "input mass fractions exceed unity");
   x[count-1] += std::max(1.-sum, 0.);
   sum = std::max(1., sum);
   for ( size_t i = 0;i<count;++i ) x[i] /= sum;
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_GetFileName
// Description :  Construct one numbered Yin/Yang source filename
// Parameter   :  grid/block : zero-based patch and file indices
// Return      :  HDF5 filename
//-------------------------------------------------------------------------------------------------------
static std::string Chimera_GetFileName( size_t grid, size_t block )
{
   std::ostringstream State;
   State << Chimera_FilePrefix << grid+1 << '_' << std::setw(2) << std::setfill('0') << block+1 << ".h5";
   return State.str();
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_ReadProgenitor
// Description :  Read complete progenitor records and construct midpoint radii
// Parameter   :  FileName : profile path; SelectedSpecies : isotope selection
// Return      :  Stored cgs primitives and selected mass fractions
//-------------------------------------------------------------------------------------------------------
static void Chimera_ReadProgenitor( const std::string& FileName, const std::string& SelectedSpecies )
{
   std::ifstream in(FileName);
   Chimera_Require(bool(in), "cannot open progenitor "+FileName);
   std::string line;
   std::getline(in, line);
   // comment
   std::getline(in, line);
   // number of variables = ...
   size_t equals = line.find('=');
   Chimera_Require(equals != std::string::npos, "missing progenitor variable count");
   std::istringstream count(line.substr(equals+1));
   int n = 0;
   count>>n;
   Chimera_Require(n>0 && n <= 4096, "invalid progenitor variable count");
   const char* names[8] = {"dens", "temp", "pres", "eint", "velx", "vely", "velz", "ye"};
   int column[8] = {-1, -1, -1, -1, -1, -1, -1, -1};
   std::vector<std::string> labels;
   for ( int i = 0;i<n;++i )
   {
      Chimera_Require(bool(std::getline(in, line)), "truncated progenitor labels");
      std::istringstream labelLine(line);
      std::string label;
      labelLine>>label;
      for ( char& c:label) if ( c >= 'A' && c <= 'Z') c += ('a'-'A' );
      if ( label == "p" ) label = "h1";
      else if ( label == "d" ) label = "h2";
      else if ( label == "t" ) label = "h3";
      std::string extra;
      Chimera_Require(!label.empty() && !(labelLine>>extra), "invalid progenitor field label");
      Chimera_Require(std::find(labels.begin(), labels.end(), label) == labels.end(), "duplicate progenitor field label");
      labels.push_back(label);
      for ( int v = 0;v<8;++v) if ( label == names[v] ) column[v] = i;
   }
   for ( int v:{0, 1, 2, 3, 4, 7}) Chimera_Require(column[v] >= 0, std::string("missing progenitor ")+names[v] );
   std::vector<std::string> available = Chimera_NativeSpeciesNames;
   for ( const auto& label:labels) if ( Chimera_IsSpeciesName(label)) available.push_back(label );
   std::sort(available.begin(), available.end());
   available.erase(std::unique(available.begin(), available.end()), available.end());
   if ( SelectedSpecies == "all" ) Chimera_SpeciesNames = available;
   else
   {
      std::istringstream choices(SelectedSpecies);
      std::string label;
      while (std::getline(choices, label, ','))
      {
         label = Chimera_CanonicalSpeciesName(label);
         Chimera_Require(std::find(available.begin(), available.end(), label) != available.end(), "unknown selected isotope: "+label);
         Chimera_SpeciesNames.push_back(label);
      }
      std::sort(Chimera_SpeciesNames.begin(), Chimera_SpeciesNames.end());
      Chimera_SpeciesNames.erase(std::unique(Chimera_SpeciesNames.begin(), Chimera_SpeciesNames.end()), Chimera_SpeciesNames.end());
   }
   Chimera_Require(!Chimera_SpeciesNames.empty(), "select at least one isotope with Chimera_Species");
   Chimera_SpeciesNames.push_back("aux");
   Chimera_NVar = CHIM_SPECIES_BEGIN+Chimera_SpeciesNames.size();
   for ( const auto& label:Chimera_NativeSpeciesNames )
   {
      auto it = std::find(Chimera_SpeciesNames.begin(), Chimera_SpeciesNames.end(), label);
      Chimera_SpeciesMap.push_back(it == Chimera_SpeciesNames.end() ? -1 : int(it-Chimera_SpeciesNames.begin()));
   }
   while (std::getline(in, line))
   {
      const size_t first = line.find_first_not_of(" \t\r");
      if ( first == std::string::npos || line[first] == '#' ) continue;
      for ( char& c:line) if ( c == 'D' || c == 'd' ) c = 'e';
      std::istringstream row(line);
      double edge;
      Chimera_Require(bool(row>>edge), "invalid progenitor radius");
      std::vector<double> values(n);
      for ( double& value:values )
      {
         Chimera_Require(bool(row>>value), "truncated progenitor row");
         Chimera_Require(std::isfinite(value), "nonfinite progenitor value");
      }
      std::string extra;
      Chimera_Require(!(row>>extra) || extra[0] == '#', "extra progenitor input columns");
      Chimera_Require(std::isfinite(edge) && edge>0, "invalid progenitor radius");
      Chimera_Require(Chimera_ProgenitorRadiusEdge.empty() || edge>Chimera_ProgenitorRadiusEdge.back(), "progenitor radii must increase strictly");
      for ( int v:{0, 1, 2}) Chimera_Require(values[column[v]]>0., "nonpositive progenitor density/temperature/pressure" );
      Chimera_Require(values[column[7]] >= 0. && values[column[7]] <= 1., "progenitor Ye outside [0,1]");
      // Commit only after the entire record passes validation. Never
      // infer the surface from a radius left by an unsuccessful read.
      std::vector<double> State(Chimera_NVar, 0.);
      for ( int v = 0;v<8;++v ) State[v] = column[v]<0 ? 0. : values[column[v]];
#if !defined CHIMERA_IMPORT_STANDALONE && ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
      // Sum over every progenitor isotope, before selecting retained species.
      for (size_t c=0;c<labels.size();++c) if (Chimera_IsSpeciesName(labels[c]))
      {
         const std::string Name=Chimera_CanonicalSpeciesName(labels[c]);
         const size_t Digit=Name.find_first_of("0123456789");
         const double A=Name=="n" ? 1. : (Digit==std::string::npos ? 0. : std::stod(Name.substr(Digit)));
         Chimera_Require(A>0., "cannot determine progenitor isotope mass number");
         State[CHIM_SUMY] += values[c]/A;
      }
      // NSE rows in the supplied progenitor have zero explicit abundances,
      // but carry the mean mass number needed by the plasma EOS.
      auto Abar=std::find(labels.begin(),labels.end(),"abar");
      if (Abar!=labels.end() && values[Abar-labels.begin()]>0.)
         State[CHIM_SUMY]=1./values[Abar-labels.begin()];
      Chimera_Require(State[CHIM_SUMY]>0., "missing progenitor SumY composition");
#endif
      // The supplied progenitor is spherical: velx is radial velocity.
      State[CHIM_VELY] = State[CHIM_VELZ] = 0.;
      for ( size_t i = 0;i+1<Chimera_SpeciesNames.size();++i )
      {
         auto it = std::find(labels.begin(), labels.end(), Chimera_SpeciesNames[i]);
         if ( it != labels.end()) State[CHIM_SPECIES_BEGIN+i] = values[it-labels.begin( )];
      }
      Chimera_CompleteMassFractions(State.data()+CHIM_SPECIES_BEGIN, Chimera_SpeciesNames.size());
      Chimera_ProgenitorRadiusEdge.push_back(edge);
      Chimera_ProgenitorState.insert(Chimera_ProgenitorState.end(), State.begin(), State.end());
   }
   Chimera_Require(in.eof() && !in.bad(), "error reading progenitor file");
   Chimera_CheckAxis(Chimera_ProgenitorRadiusEdge);
   for ( size_t i = 0;i<Chimera_ProgenitorRadiusEdge.size();++i )
      Chimera_ProgenitorRadiusCenter.push_back(0.5*(Chimera_ProgenitorRadiusEdge[i]+(i == 0 ? 0. : Chimera_ProgenitorRadiusEdge[i-1])));
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_ReadTile
// Description :  Read native hydro/abundance tiles and translate the energy reference
// Parameter   :  grid/p/t/r : source indices; npRead/ntRead/nrRead : tile extents
// Return      :  Cgs primitives with physical spherical velocity
//-------------------------------------------------------------------------------------------------------
static std::vector<double> Chimera_ReadTile( size_t grid, size_t p, size_t t, size_t r, size_t npRead, size_t ntRead,
                                             size_t nrRead )
{
   const char* fields[8] = {"rho_c", "t_c", "press", "e_int", "u_c", "v_c", "w_c", "ye_c"};
   std::vector<double> result(npRead*ntRead*nrRead*Chimera_NVar, 0.);
   for ( size_t done = 0;done<npRead; )
   {
      size_t globalPhi = p+done, block = globalPhi/Chimera_NPhiPerFile, localPhi = globalPhi%Chimera_NPhiPerFile;
      size_t take = std::min(npRead-done, Chimera_NPhiPerFile-localPhi);
      const hid_t f = H5Fopen(Chimera_GetFileName(grid, block).c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
      Chimera_Require( f >= 0, "HDF5 operation failed" );
      hsize_t offset[3] = {localPhi, t, r+Chimera_RadialOffset}, size[3] = {take, ntRead, nrRead};
      const hid_t memory = H5Screate_simple(3, size, NULL);
      Chimera_Require( memory >= 0, "HDF5 operation failed" );
      std::vector<double> values(take*ntRead*nrRead);
      for ( size_t v = 0;v<8;++v )
      {
         const std::string name = std::string("/fluid/")+fields[v];
         const hid_t dataset = H5Dopen2(f, name.c_str(), H5P_DEFAULT);
         Chimera_Require( dataset >= 0, "HDF5 operation failed" );
         Chimera_Require(Chimera_GetDatasetShape(dataset) == std::vector<hsize_t>({Chimera_NPhiPerFile, Chimera_NTheta, Chimera_NR}), name+": unexpected native shape");
         const hid_t space = H5Dget_space(dataset);
         Chimera_Require( space >= 0, "HDF5 operation failed" );
         Chimera_Require(H5Sselect_hyperslab(space, H5S_SELECT_SET, offset, NULL, size, NULL) >= 0, "select native hyperslab");
         Chimera_Require(H5Dread(dataset, H5T_NATIVE_DOUBLE, memory, space, H5P_DEFAULT, values.data()) >= 0, "read native hyperslab");
         for ( size_t i = 0;i<values.size();++i) result[(done*ntRead*nrRead+i )*Chimera_NVar+v] = values[i];
         H5Sclose( space );
         H5Dclose( dataset );
      }
      // Read abundance tiles with isotope as the fastest C/HDF5 axis.
      const size_t nn = Chimera_MassNumber.size()+1, cells = values.size();
      std::vector<double> abundances(cells*nn), ar(cells), br(cells);
      {
         const hid_t dataset = H5Dopen2(f, "/abundance/xn_c", H5P_DEFAULT);
         Chimera_Require( dataset >= 0, "HDF5 operation failed" );
         Chimera_Require(Chimera_GetDatasetShape(dataset) == std::vector<hsize_t>({Chimera_NPhiPerFile, Chimera_NTheta, Chimera_NR, nn}), "unexpected native abundance shape");
         hsize_t off[4] = {localPhi, t, r+Chimera_RadialOffset, 0}, cnt[4] = {take, ntRead, nrRead, nn};
         const hid_t space = H5Dget_space(dataset);
         Chimera_Require( space >= 0, "HDF5 operation failed" );
         const hid_t mem = H5Screate_simple(4, cnt, NULL);
         Chimera_Require( mem >= 0, "HDF5 operation failed" );
         Chimera_Require(H5Sselect_hyperslab(space, H5S_SELECT_SET, off, NULL, cnt, NULL) >= 0, "select abundances");
         Chimera_Require(H5Dread(dataset, H5T_NATIVE_DOUBLE, mem, space, H5P_DEFAULT, abundances.data()) >= 0, "read abundances");
         H5Sclose( mem );
         H5Sclose( space );
         H5Dclose( dataset );
      }
      for ( int v = 0;v<2;++v )
      {
         const hid_t dataset = H5Dopen2(f, v == 0 ? "/abundance/a_nuc_rep_c" : "/abundance/be_nuc_rep_c", H5P_DEFAULT);
         Chimera_Require( dataset >= 0, "HDF5 operation failed" );
         Chimera_Require(Chimera_GetDatasetShape(dataset) == std::vector<hsize_t>({Chimera_NPhiPerFile, Chimera_NTheta, Chimera_NR}), "unexpected representative nucleus shape");
         const hid_t space = H5Dget_space(dataset);
         Chimera_Require( space >= 0, "HDF5 operation failed" );
         Chimera_Require(H5Sselect_hyperslab(space, H5S_SELECT_SET, offset, NULL, size, NULL) >= 0, "select representative nucleus");
         Chimera_Require(H5Dread(dataset, H5T_NATIVE_DOUBLE, memory, space, H5P_DEFAULT, v == 0 ? ar.data() : br.data()) >= 0, "read representative nucleus");
         H5Sclose( space );
         H5Dclose( dataset );
      }
      for ( size_t i = 0;i<cells;++i )
      {
         double* State = result.data()+(done*ntRead*nrRead+i)*Chimera_NVar;
         const double* x = abundances.data()+i*nn;
         double total = 0., b = 0., SumY = 0.;
         for ( size_t j = 0;j<nn;++j )
         {
            Chimera_Require(std::isfinite(x[j]) && x[j] >= -1.e-12, "invalid native mass fraction");
            total += x[j];
            if ( j+1<nn )
            {
               b += x[j]*Chimera_BindingEnergy[j]/Chimera_MassNumber[j];
               SumY += x[j]/Chimera_MassNumber[j];
               if ( Chimera_SpeciesMap[j] >= 0 ) State[CHIM_SPECIES_BEGIN+Chimera_SpeciesMap[j]] = x[j];
            }
         }
         Chimera_Require(total <= 1.+1.e-3, "native mass fractions exceed unity");
         Chimera_Require(std::isfinite(ar[i]) && std::isfinite(br[i]) && (x[nn-1] <= 0. || ar[i]>0.), "invalid representative nucleus");
         if ( ar[i]>0. ) b += x[nn-1]*br[i]/ar[i];
#if !defined CHIMERA_IMPORT_STANDALONE && ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
         if (ar[i]>0.) SumY += x[nn-1]/ar[i];
         State[CHIM_SUMY] = SumY;
#endif
         State[CHIM_EINT_SPEC] = Chimera_ConvertSpecificEnergy( State[CHIM_EINT_SPEC], b, State[CHIM_YE] );
         State[Chimera_NVar-1] = x[nn-1];
         Chimera_CompleteMassFractions(State+CHIM_SPECIES_BEGIN, Chimera_SpeciesNames.size());
         for ( size_t v = 0;v<Chimera_NVar;++v) Chimera_Require(std::isfinite(State[v]), "nonfinite native state" );
         if ( !(State[CHIM_DENS] > 0.0 && State[CHIM_TEMP] > 0.0 && State[CHIM_PRES] > 0.0 &&
                State[CHIM_YE] >= 0.0 && State[CHIM_YE] <= 1.0) )
         {
            // The tile is stored in [phi, theta, radius] order, with radius fastest.
            const size_t Phi   = localPhi + i/(ntRead*nrRead);
            const size_t Theta = t + (i/nrRead)%ntRead;
            const size_t Rad   = r + Chimera_RadialOffset + i%nrRead;
            std::ostringstream Message;
            Message << std::setprecision(17) << "invalid native thermodynamic state in "
                    << Chimera_GetFileName(grid, block)
                    << " at [phi, theta, radius]=[" << Phi << ", " << Theta << ", " << Rad << "] (zero-based)"
                    << ": rho_c=" << State[CHIM_DENS] << ", t_c=" << State[CHIM_TEMP]
                    << ", press=" << State[CHIM_PRES] << ", ye_c=" << State[CHIM_YE];
            Chimera_Require( false, Message.str() );
         }
      }
      done += take;
      H5Sclose( memory );
      H5Fclose( f );
   }
   return result;
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_FreeSource
// Description :  Close persistent HDF5 identifiers and release all source buffers
// Parameter   :  None
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Chimera_FreeSource()
{
   Chimera_FreeMappingData();
   Chimera_SourceReadCount = 0;
   if ( Chimera_PreparedStateID >= 0 ) H5Dclose( Chimera_PreparedStateID );
   if ( Chimera_PreparedFileID >= 0 ) H5Fclose( Chimera_PreparedFileID );
   Chimera_PreparedStateID = Chimera_PreparedFileID = -1;
   Chimera_UseNative = false;
   Chimera_RadialOffset = 0;
   std::vector<double>().swap( Chimera_NativeRadiusCenter );
   std::string().swap( Chimera_FilePrefix );
   std::vector<double>().swap( Chimera_RadiusEdge );
   std::vector<double>().swap( Chimera_ThetaEdge );
   std::vector<double>().swap( Chimera_PhiEdge );
   std::vector<double>().swap( Chimera_RadiusVolumeCenter );
   std::vector<double>().swap( Chimera_ThetaVolumeCenter );
   std::vector<double>().swap( Chimera_PhiCenter );
   std::vector<double>().swap( Chimera_ProgenitorRadiusCenter );
   std::vector<double>().swap( Chimera_ProgenitorRadiusEdge );
   std::vector<double>().swap( Chimera_ProgenitorState );
   std::vector<double>().swap( Chimera_MassNumber );
   std::vector<double>().swap( Chimera_ChargeNumber );
   std::vector<double>().swap( Chimera_MassExcess );
   std::vector<double>().swap( Chimera_BindingEnergy );
   std::vector<std::string>().swap( Chimera_NativeSpeciesNames );
   std::vector<std::string>().swap( Chimera_SpeciesNames );
   std::vector<int>().swap( Chimera_SpeciesMap );
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_LoadProgenitor
// Description :  Load a spherical progenitor without CHIMERA snapshot data
//-------------------------------------------------------------------------------------------------------
void Chimera_LoadProgenitor( const char *FileName, const char *SelectedSpecies )
{
   Chimera_FreeSource();
   Chimera_SourceTime = Chimera_BounceTime = 0.0;
   Chimera_ReadProgenitor( FileName, SelectedSpecies );
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_LoadPrepared
// Description :  Load prepared metadata and retain its dataset for one-time preload
// Parameter   :  FileNameIn : prepared file
// Return      :  Initialized source storage
//-------------------------------------------------------------------------------------------------------
void Chimera_LoadPrepared( const char *FileNameIn )
{
   Chimera_FreeSource();
#if !defined CHIMERA_IMPORT_STANDALONE && ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
   Chimera_Require(false, "Helmholtz requires native CHIMERA input or a progenitor alone: prepared format v1 lacks SumY");
#endif
   const std::string FileName = FileNameIn;
   Chimera_PreparedFileID = H5Fopen( FileName.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT );
   Chimera_Require( Chimera_PreparedFileID >= 0, "cannot open prepared file" );
   Chimera_PreparedStateID = H5Dopen2( Chimera_PreparedFileID, "state", H5P_DEFAULT );
   Chimera_Require( Chimera_PreparedStateID >= 0, "cannot open prepared state" );
   Chimera_Require(Chimera_ReadDataset(Chimera_PreparedFileID, "version") == std::vector<double>{1.}, "unsupported import format");
   auto times = Chimera_ReadDataset(Chimera_PreparedFileID, "times");
   Chimera_Require(times.size() == 2, "invalid times");
   Chimera_SourceTime = times[0];
   Chimera_BounceTime = times[1];
   Chimera_RadiusVolumeCenter = Chimera_ReadDataset(Chimera_PreparedFileID, "r_volume");
   Chimera_ThetaVolumeCenter = Chimera_ReadDataset(Chimera_PreparedFileID, "theta_volume");
   Chimera_PhiCenter = Chimera_ReadDataset(Chimera_PreparedFileID, "phi_center");
   Chimera_RadiusEdge = Chimera_ReadDataset(Chimera_PreparedFileID, "r_edge");
   Chimera_ThetaEdge = Chimera_ReadDataset(Chimera_PreparedFileID, "theta_edge");
   Chimera_PhiEdge = Chimera_ReadDataset(Chimera_PreparedFileID, "phi_edge");
   Chimera_ProgenitorRadiusCenter = Chimera_ReadDataset(Chimera_PreparedFileID, "progenitor/center");
   Chimera_ProgenitorRadiusEdge = Chimera_ReadDataset(Chimera_PreparedFileID, "progenitor/edge");
   for ( const auto* a : {&Chimera_RadiusVolumeCenter, &Chimera_ThetaVolumeCenter, &Chimera_PhiCenter, &Chimera_RadiusEdge, &Chimera_ThetaEdge, &Chimera_PhiEdge, &Chimera_ProgenitorRadiusCenter, &Chimera_ProgenitorRadiusEdge}) Chimera_CheckAxis(*a );
   Chimera_Require(Chimera_RadiusEdge.size() == Chimera_RadiusVolumeCenter.size()+1 && Chimera_ThetaEdge.size() == Chimera_ThetaVolumeCenter.size()+1 && Chimera_PhiEdge.size() == Chimera_PhiCenter.size()+1, "edge/center size mismatch");
   const hid_t sd = H5Dopen2(Chimera_PreparedFileID, "species", H5P_DEFAULT);
   Chimera_Require( sd >= 0, "HDF5 operation failed" );
   auto ss = Chimera_GetDatasetShape(sd);
   Chimera_Require(ss.size() == 1, "species must be 1D");
   const hid_t type = H5Dget_type(sd);
   Chimera_Require( type >= 0, "HDF5 operation failed" );
   Chimera_Require(H5Tget_class(type) == H5T_STRING && H5Tis_variable_str(type) == 0, "need fixed-length species labels");
   size_t width = H5Tget_size(type);
   Chimera_Require(width>0 && width <= 128, "invalid label width");
   std::vector<char> labels(ss[0]*width);
   Chimera_Require(H5Dread(sd, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, labels.data()) >= 0, "read species");
   for ( size_t i = 0;i<ss[0];++i )
   {
      const char* p = labels.data()+i*width;
      size_t len = 0;
      while (len<width && p[len]) ++len;
      Chimera_SpeciesNames.emplace_back(p, len);
   }
   Chimera_Require(!Chimera_SpeciesNames.empty() && Chimera_SpeciesNames.back() == "aux", "missing auxiliary species");
   Chimera_NVar = CHIM_SPECIES_BEGIN+Chimera_SpeciesNames.size();
   Chimera_Require(Chimera_GetDatasetShape(Chimera_PreparedStateID) == std::vector<hsize_t>({2, Chimera_PhiCenter.size(), Chimera_ThetaVolumeCenter.size(), Chimera_RadiusVolumeCenter.size(), Chimera_NVar}), "invalid state shape");
   Chimera_ProgenitorState = Chimera_ReadDataset(Chimera_PreparedFileID, "progenitor/state");
   Chimera_Require(Chimera_ProgenitorRadiusCenter.size() == Chimera_ProgenitorRadiusEdge.size() && Chimera_ProgenitorState.size() == Chimera_ProgenitorRadiusCenter.size()*Chimera_NVar, "invalid progenitor shape");
   H5Tclose( type );
   H5Dclose( sd );
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_LoadNative
// Description :  Load native snapshot metadata and the radial progenitor profile
// Parameter   :  BaseNameIn/ProgenitorFileIn : source paths; FilesPerGrid : file count; SelectedSpeciesIn : isotope labels
// Return      :  Initialized source storage
//-------------------------------------------------------------------------------------------------------
void Chimera_LoadNative( const char *BaseNameIn, const char *ProgenitorFileIn, const size_t FilesPerGrid,
                         const char *SelectedSpeciesIn )
{
   Chimera_FreeSource();
   const std::string BaseName = BaseNameIn, ProgenitorFile = ProgenitorFileIn;
   const std::string SelectedSpecies = SelectedSpeciesIn;
   Chimera_FilePrefix = Chimera_GetNativePrefix( BaseName );
   Chimera_UseNative = true;
   Chimera_Require(FilesPerGrid>0, "number of native files must be positive");
   const std::string FirstFile = Chimera_GetFileName(0, 0);
   const hid_t f = H5Fopen(FirstFile.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
   Chimera_Require( f >= 0, "cannot open native CHIMERA file " + FirstFile );
   auto dims = Chimera_ReadDataset(f, "/mesh/array_dimensions");
   Chimera_Require(dims.size() == 3, "array_dimensions must contain nr,ntheta,nphi");
   for ( double d:dims) Chimera_Require(d >= 2 && d == std::floor(d), "invalid native dimension" );
   Chimera_NR = dims[0];
   Chimera_NTheta = dims[1];
   Chimera_NPhi = dims[2];
   Chimera_Require(Chimera_NPhi%FilesPerGrid == 0, "phi dimension must be divisible by files per grid");
   Chimera_NPhiPerFile = Chimera_NPhi/FilesPerGrid;
   const bool HasRadialBounds = H5Lexists(f,"/mesh/radial_index_bound",H5P_DEFAULT)>0;
   const std::vector<double> RadialBounds = HasRadialBounds
       ? Chimera_ReadDataset(f,"/mesh/radial_index_bound")
       : std::vector<double>{1.,double(Chimera_NR)};
   Chimera_Require(RadialBounds.size()==2 && RadialBounds[0]>=1. &&
                    RadialBounds[1]<=double(Chimera_NR) && RadialBounds[1]>RadialBounds[0] &&
                    RadialBounds[0]==std::floor(RadialBounds[0]) &&
                    RadialBounds[1]==std::floor(RadialBounds[1]), "invalid physical radial_index_bound");
   Chimera_RadialOffset = size_t(RadialBounds[0])-1;
   const size_t PhysicalEnd = size_t(RadialBounds[1]); // exclusive, zero-based
   const bool HasRadiusCenter = H5Lexists(f,"/mesh/x_cf",H5P_DEFAULT)>0;
   if ( HasRadiusCenter )
   {
      Chimera_NativeRadiusCenter = Chimera_ReadDataset(f,"/mesh/x_cf");
      Chimera_Require(Chimera_NativeRadiusCenter.size()==Chimera_NR,"native x_cf shape mismatch");
      const std::vector<double> PhysicalCenter(Chimera_NativeRadiusCenter.begin()+Chimera_RadialOffset,
                                                Chimera_NativeRadiusCenter.begin()+PhysicalEnd);
      Chimera_CheckAxis(PhysicalCenter);
   }
   Chimera_RadiusEdge = Chimera_ReadDataset(f, "/mesh/x_ef");
   Chimera_ThetaEdge = Chimera_ReadDataset(f, "/mesh/y_ef");
   Chimera_PhiEdge = Chimera_ReadDataset(f, "/mesh/z_ef");
   Chimera_Require(Chimera_RadiusEdge.size() == Chimera_NR+1 && Chimera_ThetaEdge.size() == Chimera_NTheta+1 && Chimera_PhiEdge.size() == Chimera_NPhi+1, "native mesh shape mismatch");
   Chimera_CheckAxis(Chimera_RadiusEdge);
   Chimera_CheckAxis(Chimera_ThetaEdge);
   Chimera_CheckAxis(Chimera_PhiEdge);
   auto times = Chimera_ReadDataset(f, "/mesh/time"), bounce = Chimera_ReadDataset(f, "/mesh/t_bounce");
   Chimera_Require(times.size() == 1 && bounce.size() == 1, "invalid native time metadata");
   Chimera_SourceTime = times[0];
   Chimera_BounceTime = bounce[0];
   Chimera_MassNumber = Chimera_ReadDataset(f, "/abundance/a_nuc");
   Chimera_ChargeNumber = Chimera_ReadDataset(f, "/abundance/z_nuc");
   Chimera_MassExcess = Chimera_ReadDataset(f, "/abundance/m_ex_nuc");
   Chimera_Require(Chimera_MassNumber.size() == Chimera_ChargeNumber.size() && Chimera_MassNumber.size() == Chimera_MassExcess.size() && !Chimera_MassNumber.empty(), "invalid native nuclear metadata");
   for ( size_t i = 0;i<Chimera_MassNumber.size();++i )
   {
      const std::string label = Chimera_GetIsotopeName(Chimera_MassNumber[i], Chimera_ChargeNumber[i]);
      Chimera_Require(std::find(Chimera_NativeSpeciesNames.begin(), Chimera_NativeSpeciesNames.end(), label) == Chimera_NativeSpeciesNames.end(), "duplicate native isotope");
      Chimera_NativeSpeciesNames.push_back(label);
      Chimera_BindingEnergy.push_back(Chimera_ChargeNumber[i]*7.2889705+(Chimera_MassNumber[i]-Chimera_ChargeNumber[i])*8.0713171-Chimera_MassExcess[i]);
   }
   // Check every slab's mesh and time before using their implicit phi order.
   for ( size_t grid = 0;grid<2;++grid) for (size_t block = 0;block<FilesPerGrid;++block )
   {
      const std::string FileName = Chimera_GetFileName(grid, block);
      const hid_t part = H5Fopen(FileName.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
      Chimera_Require( part >= 0, "cannot open native CHIMERA file " + FileName );
      Chimera_Require(Chimera_ReadDataset(part, "/mesh/array_dimensions") == dims &&
      Chimera_ReadDataset(part, "/mesh/x_ef") == Chimera_RadiusEdge && Chimera_ReadDataset(part, "/mesh/y_ef") == Chimera_ThetaEdge &&
      Chimera_ReadDataset(part, "/mesh/z_ef") == Chimera_PhiEdge, "native slabs have different meshes");
      Chimera_Require((H5Lexists(part,"/mesh/radial_index_bound",H5P_DEFAULT)>0)==HasRadialBounds,
                       "native slabs disagree on radial bounds metadata");
      if ( HasRadialBounds )
         Chimera_Require(Chimera_ReadDataset(part,"/mesh/radial_index_bound")==RadialBounds,
                          "native slabs have different physical radial bounds");
      Chimera_Require((H5Lexists(part,"/mesh/x_cf",H5P_DEFAULT)>0)==HasRadiusCenter,
                       "native slabs disagree on radial centers metadata");
      if ( HasRadiusCenter )
         Chimera_Require(Chimera_ReadDataset(part,"/mesh/x_cf")==Chimera_NativeRadiusCenter,
                          "native slabs have different x_cf coordinates");
      Chimera_Require(Chimera_ReadDataset(part, "/mesh/time") == times && Chimera_ReadDataset(part, "/mesh/t_bounce") == bounce,
      "native slabs have different snapshot times");
      Chimera_Require(Chimera_ReadDataset(part, "/abundance/a_nuc") == Chimera_MassNumber && Chimera_ReadDataset(part, "/abundance/z_nuc") == Chimera_ChargeNumber &&
      Chimera_ReadDataset(part, "/abundance/m_ex_nuc") == Chimera_MassExcess, "native slabs have different nuclear metadata");
      H5Fclose( part );
   }
   Chimera_ReadProgenitor(ProgenitorFile, SelectedSpecies);
   H5Fclose( f );
   // Dataset-shape checks retain Chimera_NR (stored size). Mapping axes exclude
   // nonphysical padding; native hyperslabs add the physical lower-bound offset.
   Chimera_RadiusEdge = std::vector<double>(Chimera_RadiusEdge.begin()+Chimera_RadialOffset,
                                            Chimera_RadiusEdge.begin()+PhysicalEnd+1);
   for ( size_t i = 0;i+1<Chimera_RadiusEdge.size();++i) Chimera_RadiusVolumeCenter.push_back((Chimera_RadiusEdge[i]*Chimera_RadiusEdge[i]*Chimera_RadiusEdge[i]+Chimera_RadiusEdge[i+1]*Chimera_RadiusEdge[i+1]*Chimera_RadiusEdge[i+1])/6. );
   for ( size_t i = 0;i+1<Chimera_ThetaEdge.size();++i) Chimera_ThetaVolumeCenter.push_back(1.-0.5*(std::cos(Chimera_ThetaEdge[i])+std::cos(Chimera_ThetaEdge[i+1])) );
   for ( size_t i = 0;i+1<Chimera_PhiEdge.size();++i) Chimera_PhiCenter.push_back(0.5*(Chimera_PhiEdge[i]+Chimera_PhiEdge[i+1]) );
   Chimera_CheckAxis(Chimera_RadiusVolumeCenter);
   Chimera_CheckAxis(Chimera_ThetaVolumeCenter);
   Chimera_CheckAxis(Chimera_PhiCenter);
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_ReadStateTile
// Description :  Read one source tile through the selected native or prepared-file route
// Parameter   :  GridID/PhiIdx/ThetaIdx/RadiusIdx : zero-based source-cell indices
//                NPhiRead/NThetaRead/NRRead       : tile extents
// Return      :  Flattened cgs primitive states; native velocities remain spherical
//-------------------------------------------------------------------------------------------------------
std::vector<double> Chimera_ReadStateTile( const size_t GridID, const size_t PhiIdx, const size_t ThetaIdx,
                                          const size_t RadiusIdx, const size_t NPhiRead,
                                          const size_t NThetaRead, const size_t NRRead )
{
   Chimera_Require(GridID<2 && NPhiRead>0 && NThetaRead>0 && NRRead>0 &&
                    PhiIdx<Chimera_PhiCenter.size() && NPhiRead<=Chimera_PhiCenter.size()-PhiIdx &&
                    ThetaIdx<Chimera_ThetaVolumeCenter.size() && NThetaRead<=Chimera_ThetaVolumeCenter.size()-ThetaIdx &&
                    RadiusIdx<Chimera_RadiusVolumeCenter.size() && NRRead<=Chimera_RadiusVolumeCenter.size()-RadiusIdx,
                    "source read extends outside retained physical mapping axes");
   ++Chimera_SourceReadCount;
   if ( Chimera_UseNative )
      return Chimera_ReadTile( GridID, PhiIdx, ThetaIdx, RadiusIdx, NPhiRead, NThetaRead, NRRead );

   std::vector<double> StateTile( NPhiRead*NThetaRead*NRRead*Chimera_NVar );
   const hsize_t Offset[5] = { GridID, PhiIdx, ThetaIdx, RadiusIdx, 0 };
   const hsize_t Count [5] = { 1, NPhiRead, NThetaRead, NRRead, Chimera_NVar };
   const hid_t DataSpace = H5Dget_space( Chimera_PreparedStateID );
   Chimera_Require( DataSpace >= 0, "cannot open prepared dataspace" );
   const hid_t MemSpace = H5Screate_simple( 5, Count, NULL );
   Chimera_Require( MemSpace >= 0, "cannot create tile memory space" );
   Chimera_Require( H5Sselect_hyperslab(DataSpace,H5S_SELECT_SET,Offset,NULL,Count,NULL) >= 0, "select tile" );
   Chimera_Require( H5Dread(Chimera_PreparedStateID,H5T_NATIVE_DOUBLE,MemSpace,DataSpace,H5P_DEFAULT,StateTile.data()) >= 0,
                    "read tile" );
   H5Sclose( MemSpace );
   H5Sclose( DataSpace );
   return StateTile;
}

#endif // standalone reader or HYDRO + HDF5
