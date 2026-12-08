#include "GAMER.h"

// Reading flow: open -> header -> species selection -> complete rows -> shell centres.
// Each row keeps the existing full-network Ye adjustment before species reduction.
// Interpolation is done later in MapInitialState.cpp, using these stored arrays.

#if ( MODEL == HYDRO && defined SUPPORT_HDF5 )
#include "Chimera_State.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>

// store radial progenitor coordinates and primitive states in cgs units
std::vector<double> Chimera_ProgenitorRadiusCenter, Chimera_ProgenitorRadiusEdge, Chimera_ProgenitorState;

// trim isotope labels, convert letters to lowercase and expand p/d/t aliases
static std::string Chimera_CanonicalSpeciesName( std::string s )
{
   const size_t first = s.find_first_not_of(" \t\r\n"), last = s.find_last_not_of(" \t\r\n");
   if ( first == std::string::npos )
   {
      s = "";
   }
   else
   {
      s = s.substr(first, last-first+1);
   }
   for ( char& c:s)
   {
      if ( c >= 'A' && c <= 'Z')
      {
         c += ('a'-'A' );
      }
   }
   if ( s == "p" )
   {
      return "h1";
   }
   if ( s == "d" )
   {
      return "h2";
   }
   if ( s == "t" )
   {
      return "h3";
   }
   return s;
}

// identify neutron or element-plus-mass isotope labels among progenitor columns
// return false for primitive field labels and reject malformed isotope names
static bool Chimera_IsSpeciesName( const std::string& label )
{
   if ( label == "n" )
   {
      return true;
   }
   const size_t digit = label.find_first_of("0123456789");
   if ( digit == std::string::npos )
   {
      return false;
   }
   Chimera_Require(digit>0 && label.find_first_not_of("0123456789", digit) == std::string::npos,
   "invalid progenitor isotope label");
   const auto& e = Chimera_GetElementNames();
   Chimera_Require(std::find(e.begin()+1, e.end(), label.substr(0, digit)) != e.end(), "unknown progenitor isotope");
   return true;
}

// store source-column indices and nuclear mass and charge numbers for the full isotope list
struct ChimeraProgenitorSpecies_t
{
   size_t Column;
   double MassNumber, ChargeNumber;
};

// identify all progenitor isotopes and resolve their mass and charge numbers
static std::vector<ChimeraProgenitorSpecies_t> Chimera_GetProgenitorSpecies(
                                                   const std::vector<std::string>& Labels )
{
   std::vector<ChimeraProgenitorSpecies_t> Species;
   const auto& Elements = Chimera_GetElementNames();
   for ( size_t c=0; c<Labels.size(); ++c )
   {
      if ( !Chimera_IsSpeciesName(Labels[c]) )
      {
         continue;
      }
      const size_t Digit = Labels[c].find_first_of("0123456789");
      double A, Z;
      if ( Labels[c] == "n" )
      {
         A = 1.0;
         Z = 0.0;
      }
      else
      {
         A = std::stod(Labels[c].substr(Digit));
         const auto Element = std::find(Elements.begin()+1, Elements.end(), Labels[c].substr(0,Digit));
         Z = double(Element-Elements.begin());
      }
      Chimera_Require(std::isfinite(A) && A>=1. && Z<=A, "invalid progenitor isotope mass/charge");
      Species.push_back({c,A,Z});
   }
   return Species;
}

// adjust the full progenitor composition to its supplied electron fraction using the flash-x prescription
// return false for rows without explicit abundances so their supplied abar remains the eos composition
static bool Chimera_RenormalizeProgenitorYe( std::vector<double>& Values,
                const std::vector<ChimeraProgenitorSpecies_t>& Species, const double Ye )
{
   // match smallx in the supplied flash-x setup while validating the original abundances
   const double SmallX = 1.e-17;
   double InputSum = 0.;
   for ( const auto& S : Species )
   {
      const double X = Values[S.Column];
      Chimera_Require(X>=-1.e-12 && X<=1.+1.e-6, "invalid progenitor mass fraction");
      InputSum += std::max(0.,X);
   }
   Chimera_Require(InputSum<=1.+1.e-3, "progenitor mass fractions exceed unity");
   if ( InputSum==0. )
   {
      return false;
   }

   double NY=0., ZY=0., ZNY=0., ZZY=0.;
   for ( const auto& S : Species )
   {
      double& X = Values[S.Column];
      X = std::max(SmallX,std::min(1.,X));
      const double Z = S.ChargeNumber/S.MassNumber;
      const double N = (S.MassNumber-S.ChargeNumber)/S.MassNumber;
      NY += X*N;
      ZY += X*Z;
      ZNY += X*Z*N;
      ZZY += X*Z*Z;
   }
   const double Determinant = NY*ZZY-ZY*ZNY;
   if ( NY>0. && Determinant>0. )
   {
      // solve the mass and charge constraints for neutron and proton weighting factors
      const double Beta = (Ye*NY-ZNY)/Determinant;
      const double Alpha = (1.-Beta*ZY)/NY;
      for ( const auto& S : Species )
      {
         double& X = Values[S.Column];
         X *= (Alpha*(S.MassNumber-S.ChargeNumber)+Beta*S.ChargeNumber)/S.MassNumber;
         X = std::max(SmallX,std::min(1.,X));
      }
   }
   else
   {
      // a single charge-to-mass ratio can only represent its existing electron fraction
      Chimera_Require(std::abs(ZY/(NY+ZY)-Ye)<=1.e-10,
                       "progenitor composition cannot reproduce supplied Ye");
   }

   double Total=0., Charge=0.;
   for ( const auto& S : Species )
   {
      Total += Values[S.Column];
   }
   Chimera_Require(std::isfinite(Total) && Total>0., "invalid Ye-adjusted progenitor composition");
   for ( const auto& S : Species )
   {
      Values[S.Column] /= Total;
      Charge += Values[S.Column]*S.ChargeNumber/S.MassNumber;
   }
   Chimera_Require(std::isfinite(Charge) && std::abs(Charge-Ye)<=1.e-10,
                    "Ye-adjusted progenitor composition does not match supplied Ye");
   return true;
}

// Read the variable count and labels, and find the primitive field columns.
static int Chimera_ReadProgenitorHeader( std::ifstream &in, std::vector<std::string> &labels, int column[] )
{
   std::string line;
   std::getline(in, line);
   // skip the model comment
   std::getline(in, line);
   // parse the variable count from the second header line
   size_t equals = line.find('=');
   Chimera_Require(equals != std::string::npos, "missing progenitor variable count");
   std::istringstream count(line.substr(equals+1));
   int n = 0;
   count>>n;
   Chimera_Require(n>0 && n <= 4096, "invalid progenitor variable count");
   const char* names[8] = {"dens", "temp", "pres", "eint", "velx", "vely", "velz", "ye"};
   for ( int v=0; v<8; v++ )
   {
      column[v] = -1;
   }
   for ( int i = 0;i<n;++i )
   {
      Chimera_Require(bool(std::getline(in, line)), "truncated progenitor labels");
      std::istringstream labelLine(line);
      std::string label;
      labelLine>>label;
      for ( char& c:label)
      {
         if ( c >= 'A' && c <= 'Z')
         {
            c += ('a'-'A' );
         }
      }
      if ( label == "p" )
      {
         label = "h1";
      }
      else if ( label == "d" )
      {
         label = "h2";
      }
      else if ( label == "t" )
      {
         label = "h3";
      }
      std::string extra;
      Chimera_Require(!label.empty() && !(labelLine>>extra), "invalid progenitor field label");
      Chimera_Require(std::find(labels.begin(), labels.end(), label) == labels.end(), "duplicate progenitor field label");
      labels.push_back(label);
      for ( int v = 0;v<8;++v)
      {
         if ( label == names[v] )
         {
            column[v] = i;
         }
      }
   }
   for ( int v:{0, 1, 2, 3, 4, 7})
   {
      Chimera_Require(column[v] >= 0, std::string("missing progenitor ")+names[v] );
   }
   return n;
}

// Decide which isotopes to retain once, before processing the radial rows.
static void Chimera_SelectProgenitorSpecies( const std::vector<std::string> &labels,
   const std::string &SelectedSpecies, const std::vector<std::string> &NativeSpeciesNames )
{
   std::vector<std::string> available = NativeSpeciesNames;
   for ( const auto& label:labels)
   {
      if ( Chimera_IsSpeciesName(label))
      {
         available.push_back(label );
      }
   }
   std::sort(available.begin(), available.end());
   available.erase(std::unique(available.begin(), available.end()), available.end());
   if ( SelectedSpecies == "all" )
   {
      Chimera_SpeciesNames = available;
   }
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
}

// Read one complete record. Skip comments/blank lines; return false only at clean EOF.
static bool Chimera_ReadProgenitorRow( std::ifstream &in, const int n, const int column[],
                                       double &edge, std::vector<double> &values )
{
   std::string line;
   while ( std::getline(in, line) )
   {
      const size_t first = line.find_first_not_of(" \t\r");
      if ( first == std::string::npos || line[first] == '#' )
      {
         continue;
      }
      for ( char& c:line)
      {
         if ( c == 'D' || c == 'd' )
         {
            c = 'e';
         }
      }
      std::istringstream row(line);
      Chimera_Require(bool(row>>edge), "invalid progenitor radius");
      values.resize(n);
      for ( double& value:values )
      {
         Chimera_Require(bool(row>>value), "truncated progenitor row");
         Chimera_Require(std::isfinite(value), "nonfinite progenitor value");
      }
      std::string extra;
      Chimera_Require(!(row>>extra) || extra[0] == '#', "extra progenitor input columns");
      Chimera_Require(std::isfinite(edge) && edge>0, "invalid progenitor radius");
      Chimera_Require(Chimera_ProgenitorRadiusEdge.empty() || edge>Chimera_ProgenitorRadiusEdge.back(), "progenitor radii must increase strictly");
      for ( int v:{0, 1, 2})
      {
         Chimera_Require(values[column[v]]>0., "nonpositive progenitor density/temperature/pressure" );
      }
      Chimera_Require(values[column[7]] >= 0. && values[column[7]] <= 1., "progenitor Ye outside [0,1]");
      return true;
   }
   Chimera_Require(in.eof() && !in.bad(), "error reading progenitor file");
   return false;
}

// Apply the existing full-network Ye adjustment, then retain the common state fields.
// Values is modified before reducing species, so SumY still includes the full composition.
static std::vector<double> Chimera_SetProgenitorState( std::vector<double> &values,
   const std::vector<std::string> &labels, const int column[],
   const std::vector<ChimeraProgenitorSpecies_t> &ProgenitorSpecies )
{
   // reconcile the full source composition before selecting the retained species
   const bool HasComposition = Chimera_RenormalizeProgenitorYe(values,ProgenitorSpecies,values[column[7]]);
   // store only complete validated rows so the last radius is the stellar surface
   std::vector<double> State(Chimera_NVar, 0.);
   for ( int v = 0;v<8;++v )
   {
      // Optional missing fields retain their zero initialization.
      if ( column[v] >= 0 )
      {
         State[v] = values[column[v]];
      }
   }
#if ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
   // use the adjusted full network so omitted species still contribute to the eos abundance
   for ( const auto& S : ProgenitorSpecies )
   {
      State[CHIM_SUMY] += values[S.Column]/S.MassNumber;
   }
   // rows without explicit isotopes retain the mean mass number provided by the progenitor
   const auto Abar = std::find(labels.begin(),labels.end(),"abar");
   if ( !HasComposition && Abar!=labels.end() && values[Abar-labels.begin()]>0. )
   {
      State[CHIM_SUMY] = 1./values[Abar-labels.begin()];
   }
   Chimera_Require(State[CHIM_SUMY]>0., "missing progenitor SumY composition");
#else
   (void)HasComposition;
#endif
   // the supplied progenitor is spherical: velx is radial velocity.
   State[CHIM_VELY] = State[CHIM_VELZ] = 0.;
   for ( size_t i = 0;i+1<Chimera_SpeciesNames.size();++i )
   {
      auto it = std::find(labels.begin(), labels.end(), Chimera_SpeciesNames[i]);
      if ( it != labels.end())
      {
         State[CHIM_SPECIES_BEGIN+i] = values[it-labels.begin( )];
      }
   }
   Chimera_CompleteMassFractions(State.data()+CHIM_SPECIES_BEGIN, Chimera_SpeciesNames.size());
   return State;
}

// Read the profile once. The mapper later interpolates these arrays without reopening the file.
void Chimera_ReadProgenitor( const std::string& FileName, const std::string& SelectedSpecies,
                             const std::vector<std::string>& NativeSpeciesNames )
{
   // 1. Open the file and read its header.
   std::ifstream in(FileName);
   Chimera_Require(bool(in), "cannot open progenitor "+FileName);
   std::vector<std::string> labels;
   int column[8];
   const int n = Chimera_ReadProgenitorHeader( in, labels, column );

   // 2. Resolve the full composition and select the stored isotopes.
   const auto ProgenitorSpecies = Chimera_GetProgenitorSpecies(labels);
   Chimera_SelectProgenitorSpecies( labels, SelectedSpecies, NativeSpeciesNames );

   // 3. Store complete, validated rows in increasing radius order.
   double edge;
   std::vector<double> values;
   while ( Chimera_ReadProgenitorRow(in, n, column, edge, values) )
   {
      const std::vector<double> State = Chimera_SetProgenitorState( values, labels, column, ProgenitorSpecies );
      Chimera_ProgenitorRadiusEdge.push_back(edge);
      Chimera_ProgenitorState.insert(Chimera_ProgenitorState.end(), State.begin(), State.end());
   }
   in.close();

   // 4. Build shell centres for scalar interpolation; radial velocity uses outer edges.
   Chimera_CheckAxis(Chimera_ProgenitorRadiusEdge);
   for ( size_t i=0; i<Chimera_ProgenitorRadiusEdge.size(); i++ )
   {
      double LeftEdge = 0.0;
      if ( i > 0 )
      {
         LeftEdge = Chimera_ProgenitorRadiusEdge[i-1];
      }
      Chimera_ProgenitorRadiusCenter.push_back(0.5*(LeftEdge+Chimera_ProgenitorRadiusEdge[i]));
   }
}

// reset existing source storage and load a progenitor without a chimera snapshot
// set source and bounce times to zero for this radial-only initialization
void Chimera_LoadProgenitor( const char *FileName, const char *SelectedSpecies )
{
   Chimera_FreeSource();
   Chimera_SourceTime = Chimera_BounceTime = 0.0;
   Chimera_ReadProgenitor( FileName, SelectedSpecies, {} );
}

#endif
