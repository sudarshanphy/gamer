#include "GAMER.h"
#include "TestProb.h"

#if ( MODEL == HYDRO && defined SUPPORT_HDF5 )
#include "Chimera_State.h"
#include <cmath>
#include <chrono>
#include <string>
#include <vector>

enum ChimeraEnergyMode_t
{
   CHIM_ENERGY_PRES = 1,
   CHIM_ENERGY_IMPORT,
   CHIM_ENERGY_TEMP
};


// problem-specific parameters. source primitives and joining radii remain in cgs;
// setgridic() converts the sampled state to gamer code units.
static char Chimera_File[MAX_STRING];                         // prepared hdf5 file, or "none"
static char Chimera_BaseName[MAX_STRING];                     // native basename, or "none"
static char Chimera_Progenitor[MAX_STRING];                   // radial progenitor file
static char Chimera_Species[MAX_STRING];                      // selected isotope labels
static double Chimera_JoinStart = -1.0;                              // calculated inner joining radius [cm]
static double Chimera_JoinEnd = -1.0;                                // calculated outer joining radius [cm]
static double Chimera_CoreRadius;                             // uniform core radius [cm]
static double Chimera_CoreDensity;                            // uniform core density [g/cm^3]
static double Chimera_CorePressure;                           // uniform core pressure [dyn/cm^2]
static size_t Chimera_ArgonSlot;
static double Chimera_CutoutMass = 0.0;                       // excised mass in gamer code units
static FieldIdx_t Idx_Cutout = Idx_Undefined;
static int Chimera_EnergyMode;                                // 1: pressure, 2: imported energy, 3: temperature
static bool Chimera_UseTempGuess;                             // seed non-core helmholtz initialization from mapped t
static bool Chimera_Profile;                                 // optional per-level sample/eos thread timings
struct ChimeraTiming_t { size_t Samples = 0; double Mapping = 0., EOSSeconds = 0.; };
static std::vector<ChimeraTiming_t> Chimera_Timing;
static int Chimera_TimingThreads = 1;
static size_t Chimera_ReadsAtMappingStart = 0;
static std::chrono::steady_clock::time_point Chimera_MappingStart;
static int Chimera_FilesPerGrid;                              // numbered files in each native patch
static bool Chimera_ExtendInner;                              // extend the first native cell inward
static bool Chimera_WindExterior;                             // allow the supplied r^-2 exterior
static std::vector<FieldIdx_t> Chimera_SpeciesIdx;            // conserved rho*x field indices
static FieldIdx_t Chimera_YeIdx = Idx_Undefined;              // conserved rho*ye field index
#if ( EOS == EOS_USER )
static FieldIdx_t Chimera_SumYIdx = Idx_Undefined;            // conserved rho*sumy field index
void EoS_Init_Helmholtz();
void EoS_End_Helmholtz();
#endif

#if ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
real Helmholtz_DensPres2EintWithGuess( real Dens, real Pres, const real Passive[], double TempGuess );
#endif

// reject incompatible compile options and runtime settings for the import problem
static void Validate()
{
   if ( MPI_Rank == 0 )
      Aux_Message( stdout, "   Validating test problem %d ...\n", TESTPROB_ID );

#  if ( MODEL != HYDRO || !defined SUPPORT_HDF5 )
   Aux_Error( ERROR_INFO, "ChimeraImport requires HYDRO and HDF5 !!\n" );
#  else
#  if defined MHD || defined SRHD || defined COMOVING || defined PARTICLE
   Aux_Error( ERROR_INFO, "ChimeraImport supports non-comoving, nonrelativistic hydro without MHD/particles !!\n" );
#  endif
#  if ( EOS != EOS_USER && !( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
   Aux_Error( ERROR_INFO, "ChimeraImport requires Helmholtz EOS !!\n" );
#  endif

   if ( OPT__INIT != INIT_BY_FUNCTION && OPT__INIT != INIT_BY_RESTART )
      Aux_Error( ERROR_INFO, "Use OPT__INIT=1 to import or 2 for a GAMER restart !!\n" );

   if ( SrcTerms.User )
      Aux_Error( ERROR_INFO, "Disable user source terms for the initial mapping test !!\n" );
   if ( OPT__RESET_FLUID )
      Aux_Error( ERROR_INFO, "Disable OPT__RESET_FLUID for this EOS !!\n" );

   static_assert( NCOMP_TOTAL+NDERIVE+2 < 8*sizeof(long), "Too many fields for GAMER field masks" );
#  endif // hydro + hdf5

   if ( MPI_Rank == 0 )
      Aux_Message( stdout, "   Validating test problem %d ... done\n", TESTPROB_ID );
}


// register input names, defaults and valid ranges or write parameter values to snapshot metadata
// join radii are written as derived metadata and are not read as runtime controls
static void LoadInputTestProb( const LoadParaMode_t load_mode, ReadPara_t *ReadPara, HDF5_Output_t *HDF5_InputTest )
{
   if ( load_mode == LOAD_READPARA && ReadPara == NULL )
      Aux_Error( ERROR_INFO, "ReadPara == NULL for LOAD_READPARA !!\n" );

   if ( load_mode == LOAD_HDF5_OUTPUT && HDF5_InputTest == NULL )
      Aux_Error( ERROR_INFO, "HDF5_InputTest == NULL for LOAD_HDF5_OUTPUT !!\n" );

   LOAD_PARA( load_mode, "Chimera_File",         Chimera_File,         "none", Useless_str, Useless_str );
   LOAD_PARA( load_mode, "Chimera_BaseName",     Chimera_BaseName,     "none", Useless_str, Useless_str );
   LOAD_PARA( load_mode, "Chimera_Progenitor",   Chimera_Progenitor,   "none", Useless_str, Useless_str );
   LOAD_PARA( load_mode, "Chimera_Species",      Chimera_Species,      "all",  Useless_str, Useless_str );
   LOAD_PARA( load_mode, "Chimera_FilesPerGrid", &Chimera_FilesPerGrid, 18,     1,           NoMax_int );
   LOAD_PARA( load_mode, "Chimera_CoreRadius",   &Chimera_CoreRadius,   0.0,    0.0,         NoMax_double );
   LOAD_PARA( load_mode, "Chimera_CoreDensity",  &Chimera_CoreDensity,  1.0e8,  0.0,         NoMax_double );
   LOAD_PARA( load_mode, "Chimera_CorePressure", &Chimera_CorePressure, 1.0e26, 0.0,         NoMax_double );
   LOAD_PARA( load_mode, "Chimera_EnergyMode",   &Chimera_EnergyMode,   1,      1,           3 );
   LOAD_PARA( load_mode, "Chimera_UseTempGuess", &Chimera_UseTempGuess, true,   Useless_bool, Useless_bool );
   LOAD_PARA( load_mode, "Chimera_Profile",      &Chimera_Profile,      false,  Useless_bool, Useless_bool );
   LOAD_PARA( load_mode, "Chimera_ExtendInner",  &Chimera_ExtendInner,  false,  Useless_bool, Useless_bool );
   LOAD_PARA( load_mode, "Chimera_WindExterior", &Chimera_WindExterior, false,  Useless_bool, Useless_bool );
   // derived radii are output metadata, not runtime input parameters.
   if ( load_mode == LOAD_HDF5_OUTPUT )
   {
      LOAD_PARA( load_mode, "Chimera_JoinStart", &Chimera_JoinStart, -1.0, NoMin_double, NoMax_double );
      LOAD_PARA( load_mode, "Chimera_JoinEnd",   &Chimera_JoinEnd,   -1.0, NoMin_double, NoMax_double );
   }

}


// read input parameters, choose the source reader and configure the native bridge
// validate core and passive fields, preload source states and cache the fixed bridge reference
static void SetParameter()
{
   if ( MPI_Rank == 0 )    Aux_Message( stdout, "   Setting runtime parameters ...\n" );

   ReadPara_t ReadPara;
   LoadInputTestProb( LOAD_READPARA, &ReadPara, NULL );
   ReadPara.Read( "Input__TestProb" );

#  if ( EOS != EOS_USER && !( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
   if ( Chimera_EnergyMode == CHIM_ENERGY_TEMP )
      Aux_Error( ERROR_INFO, "Chimera_EnergyMode=3 requires Helmholtz EOS !!\n" );
#  endif

   const bool UseNative = std::string(Chimera_BaseName) != "none" && Chimera_BaseName[0] != '\0';
   const bool UsePrepared = std::string(Chimera_File) != "none" && Chimera_File[0] != '\0';
   const bool HasProgenitor = std::string(Chimera_Progenitor) != "none" && Chimera_Progenitor[0] != '\0';
   const bool ProgenitorOnly = !UseNative && !UsePrepared;

   if ( UseNative && UsePrepared )
      Aux_Error( ERROR_INFO, "Chimera_BaseName and Chimera_File are mutually exclusive !!\n" );
   if ( !UsePrepared && !HasProgenitor )
      Aux_Error( ERROR_INFO, "Set Chimera_Progenitor for a radial profile or native CHIMERA input !!\n" );

   if ( UseNative )
      Chimera_LoadNative( Chimera_BaseName, Chimera_Progenitor,
                          Chimera_FilesPerGrid, Chimera_Species );
   else if ( UsePrepared )
      Chimera_LoadPrepared( Chimera_File );
   else
      Chimera_LoadProgenitor( Chimera_Progenitor, Chimera_Species );

   // native chimera always follows the supplied flash-x d9.6 3d prescription.
   Chimera_JoinStart = Chimera_JoinEnd = -1.0;
   if ( UseNative )
      Chimera_ConfigureFlashXMapping(Chimera_JoinStart,Chimera_JoinEnd);

   if ( !std::isfinite(Chimera_CoreRadius) || Chimera_CoreRadius < 0.0 )
      Aux_Error( ERROR_INFO, "Chimera_CoreRadius must be finite and nonnegative !!\n" );

   if ( Chimera_CoreRadius > 0.0 )
   {
      if ( !std::isfinite(Chimera_CoreDensity) || Chimera_CoreDensity <= 0.0 ||
           !std::isfinite(Chimera_CorePressure) || Chimera_CorePressure <= 0.0 )
         Aux_Error( ERROR_INFO, "The uniform core requires finite positive density and pressure !!\n" );

      Chimera_ArgonSlot = 0;
      while ( Chimera_ArgonSlot < Chimera_SpeciesNames.size() && Chimera_SpeciesNames[Chimera_ArgonSlot] != "ar40" )
         ++Chimera_ArgonSlot;
      if ( Chimera_ArgonSlot == Chimera_SpeciesNames.size() )
         Aux_Error( ERROR_INFO, "The Cutout core requires ar40 in Chimera_Species !!\n" );
   }

   const int NPassiveExpected = Chimera_SpeciesNames.size() + 1  // cutout
#                                    if ( EOS == EOS_USER )
                                + 2  // ye and sumy
#                                    endif
                                ;
   if ( NCOMP_PASSIVE_USER != NPassiveExpected )
      Aux_Error( ERROR_INFO, "ChimeraImport requires --passive=%d (compiled %d) !!\n",
                 NPassiveExpected, NCOMP_PASSIVE_USER );

   if ( !ProgenitorOnly )
   {
      if ( Chimera_JoinStart < 0.0 )    Chimera_JoinStart = Chimera_RadiusEdge.back();
      if ( Chimera_JoinEnd   < 0.0 )    Chimera_JoinEnd   = Chimera_JoinStart;

      if ( Chimera_JoinStart <= 0.0 || Chimera_JoinStart > Chimera_RadiusEdge.back() ||
           Chimera_JoinEnd < Chimera_JoinStart || Chimera_JoinEnd > Chimera_ProgenitorRadiusEdge.back() )
         Aux_Error( ERROR_INFO, "Invalid CHIMERA/progenitor join radii (cgs) !!\n" );
   }

   if ( OPT__INIT == INIT_BY_FUNCTION )
   {
      const size_t Bytes = Chimera_SourceSizeBytes();
      if ( MPI_Rank == 0 )
         Aux_Message(stdout,"   CHIMERA resident source: %.6f GiB per MPI rank (plus temporary slabs)\n",
                     double(Bytes)/(1024.*1024.*1024.));
      const auto Start = std::chrono::steady_clock::now();
      Chimera_PreloadSource(0.0);
      const double Seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-Start).count();
      Aux_Message(stdout,"   CHIMERA rank %d preload: %.3f s, %zu source slabs\n",
                  MPI_Rank,Seconds,Chimera_GetSourceReadCount());
   }

   if ( OPT__INIT == INIT_BY_FUNCTION ) Chimera_PrepareFlashXBridge();

   if ( MPI_Rank == 0 )
      Aux_Message(stdout,"   CHIMERA mapped-temperature initial guess outside core: %s\n",
                  Chimera_UseTempGuess ? "enabled for Helmholtz" : "disabled");

   if ( OPT__INIT == INIT_BY_FUNCTION && !Chimera_SourceIsResident() )
      Aux_Error( ERROR_INFO, "CHIMERA source must be resident before initialization !!\n" );

#  ifdef OPENMP
   Chimera_TimingThreads = OMP_NTHREAD;
#  endif
   if ( Chimera_Profile ) Chimera_Timing.resize(NLEVEL*Chimera_TimingThreads);
   Chimera_ReadsAtMappingStart = Chimera_GetSourceReadCount();
   Chimera_MappingStart = std::chrono::steady_clock::now();
   if ( MPI_Rank == 0 )
      Aux_Message(stdout,"   CHIMERA source mode: resident/read-only; initialization OpenMP: %s\n",
                  OPT__INIT_GRID_WITH_OMP ? "enabled (if compiled)" : "disabled");

   if ( MPI_Rank == 0 )
   {
      if ( ProgenitorOnly ) Aux_Message( stdout, "   Mapping radial progenitor across the full box\n" );
#     if ( EOS == EOS_USER )
      Aux_Message( stdout, "   Using Helmholtz as EOS_USER\n" );
#     endif
      Aux_Message( stdout, "=============================================================================\n" );
      Aux_Message( stdout, "  test problem ID       = %d\n", TESTPROB_ID );
      Aux_Message( stdout, "  prepared file         = %s\n", Chimera_File );
      Aux_Message( stdout, "  native basename       = %s\n", Chimera_BaseName );
      Aux_Message( stdout, "  progenitor file       = %s\n", Chimera_Progenitor );
      Aux_Message( stdout, "  files per grid        = %d\n", Chimera_FilesPerGrid );
      Aux_Message( stdout, "  join radii [cm]       = %13.7e, %13.7e\n", Chimera_JoinStart, Chimera_JoinEnd );
      if ( Chimera_CoreRadius > 0.0 )
         Aux_Message( stdout, "  core radius, density, pressure (cgs) = %g, %g, %g\n",
                      Chimera_CoreRadius, Chimera_CoreDensity, Chimera_CorePressure );
      Aux_Message( stdout, "  energy mode           = %d (1: pressure, 2: imported energy, 3: temperature)\n", Chimera_EnergyMode );
      Aux_Message( stdout, "  species fields        = %zu (including auxiliary material)\n", Chimera_SpeciesNames.size() );
      Aux_Message( stdout, "  source/bounce time [s]= %13.7e, %13.7e\n", Chimera_SourceTime, Chimera_BounceTime );
      Aux_Message( stdout, "  input velocity        = physical spherical; output velocity = Cartesian\n" );
      Aux_Message( stdout, "  physical time [s]     = source time + Time*UNIT_T\n" );
      Aux_Message( stdout, "=============================================================================\n" );
      Aux_Message( stdout, "   Setting runtime parameters ... done\n" );
   }
}


// register species densities, electron fraction, nuclear abundance when needed and the cutout mask
// enable normalization for species only and exclude the cutout mask from fractional interpolation
static void AddNewField()
{
   for ( const auto& SpeciesName : Chimera_SpeciesNames )
   {
      const std::string FieldName = "X_" + SpeciesName;
      Chimera_SpeciesIdx.push_back( AddField( FieldName.c_str(), FIXUP_FLUX_YES, FIXUP_REST_YES,
                                             FLOOR_YES, NORMALIZE_YES, INTERP_FRAC_YES ) );
   }

#  if ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ )
   Chimera_YeIdx = YE; // gamer registers built-in ye after the user fields.
#  else
   Chimera_YeIdx = AddField( "Ye", FIXUP_FLUX_YES, FIXUP_REST_YES,
                            FLOOR_YES, NORMALIZE_NO, INTERP_FRAC_YES );
#  endif
#  if ( EOS == EOS_USER )
   Chimera_SumYIdx = AddField( "SumY", FIXUP_FLUX_YES, FIXUP_REST_YES,
                              FLOOR_YES, NORMALIZE_NO, INTERP_FRAC_YES );
#  endif
   Idx_Cutout = AddField( "Cutout", FIXUP_FLUX_NO, FIXUP_REST_NO,
                                  FLOOR_NO, NORMALIZE_NO, INTERP_FRAC_NO );
}


// flag cells whose cutout classification differs from a face neighbor
// check same-level and available coarser neighbors when the refinement threshold is enabled
static bool Flag_CutoutBoundary( const int i, const int j, const int k, const int lv, const int PID,
                              const double *Threshold )
{
   if ( Threshold[0] <= 0.0 ) return false;

   const int Sg = amr->FluSg[lv];
   const bool InCutout = amr->patch[Sg][lv][PID]->fluid[Idx_Cutout][k][j][i] > 0.5;
   const int Cell[3] = { i, j, k };

   for ( int Face=0; Face<6; Face++ )
   {
      const int Axis = Face/2;
      const int Step = Face%2 == 0 ? -1 : 1;
      int Neighbor[3] = { i, j, k };
      Neighbor[Axis] += Step;
      int NeighborPID = PID;
      int NeighborLv = lv;

      if ( Neighbor[Axis] < 0 || Neighbor[Axis] >= PS1 )
      {
         const auto *Patch = amr->patch[0][lv][PID];
         NeighborPID = Patch->sibling[Face];
         Neighbor[Axis] = Step < 0 ? PS1-1 : 0;

         // a missing same-level sibling can be covered by a coarser patch.
         if ( NeighborPID == -1 && lv > 0 && Patch->father >= 0 )
         {
            NeighborLv = lv-1;
            NeighborPID = amr->patch[0][NeighborLv][Patch->father]->sibling[Face];
            for ( int d=0; d<3; d++ )
               if ( d != Axis )
                  Neighbor[d] = ( TABLE_02(PID%8, "xyz"[d], 0, PS1) + Cell[d] )/2;
         }
         if ( NeighborPID < 0 ) continue;
      }

      const auto *NeighborPatch = amr->patch[amr->FluSg[NeighborLv]][NeighborLv][NeighborPID];
      const bool NeighborInCutout = NeighborPatch->fluid[Idx_Cutout][Neighbor[2]][Neighbor[1]][Neighbor[0]] > 0.5;
      if ( InCutout != NeighborInCutout ) return true;
   }
   return false;
}


// replace patches inside the core with uniform stationary argon material or sample the source model
// use density and temperature for csm eos calls, and the selected energy mode inside the star
static void SetGridIC( real fluid[], const double x, const double y, const double z, const double Time, const int lv,
                       double AuxArray[] )
{

   std::chrono::steady_clock::time_point SampleStart;
   if ( Chimera_Profile ) SampleStart = std::chrono::steady_clock::now();

  // cell and patch widths in code units
  const double CellWidth  = amr->dh[lv];
  const double PatchWidth = PS1*CellWidth;
  
  // center of the patch containing (x, y, z), in code units
  const double PatchCenterX = ( std::floor(x/PatchWidth) + 0.5 )*PatchWidth;
  const double PatchCenterY = ( std::floor(y/PatchWidth) + 0.5 )*PatchWidth;
  const double PatchCenterZ = ( std::floor(z/PatchWidth) + 0.5 )*PatchWidth;
  
  // distance components from the box center, in cm
  const double DistanceX = (PatchCenterX - amr->BoxCenter[0])*UNIT_L;
  const double DistanceY = (PatchCenterY - amr->BoxCenter[1])*UNIT_L;
  const double DistanceZ = (PatchCenterZ - amr->BoxCenter[2])*UNIT_L;
  
  // squared distance from the box center, in cm²
  const double PatchRadiusSquared =
     DistanceX*DistanceX + DistanceY*DistanceY + DistanceZ*DistanceZ;
  
  // is this patch's center inside the core?
  const bool InCore = Chimera_CoreRadius > 0.0 &&
           PatchRadiusSquared <= Chimera_CoreRadius*Chimera_CoreRadius;

  // const double dx = (x-amr->boxcenter[0])*unit_l;
  // const double dy = (y-amr->boxcenter[1])*unit_l;
  // const double dz = (z-amr->boxcenter[2])*unit_l;
  //
  // const double radius2 = dx*dx + dy*dy + dz*dz;
  // const bool incore = chimera_coreradius > 0.0 &&
  // radius2 <= chimera_coreradius*chimera_coreradius;


   // classify csm by the cell radius beyond the last complete progenitor outer edge
   const double CellX_cm = (x-amr->BoxCenter[0])*UNIT_L;
   const double CellY_cm = (y-amr->BoxCenter[1])*UNIT_L;
   const double CellZ_cm = (z-amr->BoxCenter[2])*UNIT_L;
   const double CellRadius_cm = std::sqrt(CellX_cm*CellX_cm + CellY_cm*CellY_cm + CellZ_cm*CellZ_cm);
   const bool InCSM = !InCore && Chimera_WindExterior &&
                      CellRadius_cm > Chimera_ProgenitorRadiusEdge.back();

   std::vector<double> State;
   if ( InCore )
   {
      State.assign( CHIM_SPECIES_BEGIN + Chimera_SpeciesIdx.size(), 0.0 );
      State[CHIM_DENS] = Chimera_CoreDensity;
      State[CHIM_PRES] = Chimera_CorePressure;
      State[CHIM_SPECIES_BEGIN+Chimera_ArgonSlot] = 1.0;
      State[CHIM_YE] = 18.0/40.0;
#     if ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
      State[CHIM_SUMY] = 1.0/40.0;
#     endif
   }
   else
      State = Chimera_Sample( CellX_cm, CellY_cm, CellZ_cm, Chimera_JoinStart, Chimera_JoinEnd,
                              Chimera_ExtendInner, Chimera_WindExterior );

   for ( int v=0; v<NCOMP_TOTAL; v++ )    fluid[v] = 0.0;

   const real Dens = State[CHIM_DENS] / UNIT_D;
   fluid[DENS] = Dens;
   fluid[Idx_Cutout] = InCore ? 1.0 : -1.0;
   for ( int d=0; d<3; d++ )    fluid[MOMX+d] = Dens*State[CHIM_VELX+d]/UNIT_V;
   for ( size_t v=0; v<Chimera_SpeciesIdx.size(); v++ )
      fluid[Chimera_SpeciesIdx[v]] = Dens*State[CHIM_SPECIES_BEGIN+v];
   fluid[Chimera_YeIdx] = Dens*State[CHIM_YE];
#     if ( EOS == EOS_USER )
   fluid[Chimera_SumYIdx] = Dens*State[CHIM_SUMY];
#     elif ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ )
   fluid[SUMY] = Dens*State[CHIM_SUMY];
#     endif


   std::chrono::steady_clock::time_point EOSStart;
   if ( Chimera_Profile ) EOSStart = std::chrono::steady_clock::now();

   real Eint = 0.0; // internal energy density in code units
   // csm always uses profiled density and temperature; the core and stellar regions keep their energy modes
   if ( InCore || (!InCSM && Chimera_EnergyMode == CHIM_ENERGY_PRES) )
   {
#     if ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
      if ( !InCore && Chimera_UseTempGuess )
         Eint = Helmholtz_DensPres2EintWithGuess(Dens,State[CHIM_PRES]/UNIT_P,
                                                fluid+NCOMP_FLUID,State[CHIM_TEMP]);
      else
#     endif
         Eint = EoS_DensPres2Eint_CPUPtr( Dens, State[CHIM_PRES]/UNIT_P, fluid+NCOMP_FLUID,
                                         EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table );
   }
   else if ( !InCSM && Chimera_EnergyMode == CHIM_ENERGY_IMPORT )
      Eint = State[CHIM_DENS]*State[CHIM_EINT_SPEC]/UNIT_P; // rho_cgs * specific energy
   else
   {
      // derive pressure from density and temperature instead of using the copied pressure or energy
      if ( EoS_DensTemp2Pres_CPUPtr == NULL )
         Aux_Error( ERROR_INFO, "CSM or temperature import requires a density-temperature EOS conversion !!\n" );
      const real Pres = EoS_DensTemp2Pres_CPUPtr(Dens, State[CHIM_TEMP], fluid+NCOMP_FLUID,
                                                 EoS_AuxArray_Flt,EoS_AuxArray_Int,h_EoS_Table);
#     if ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
      if ( Chimera_UseTempGuess )
         Eint = Helmholtz_DensPres2EintWithGuess(Dens,Pres,fluid+NCOMP_FLUID,State[CHIM_TEMP]);
      else
#     endif
         Eint = EoS_DensPres2Eint_CPUPtr(Dens,Pres,fluid+NCOMP_FLUID,
                                        EoS_AuxArray_Flt,EoS_AuxArray_Int,h_EoS_Table);
   }

   if ( !std::isfinite(Eint) || Eint <= 0.0 )
      Aux_Error( ERROR_INFO, "Invalid imported internal energy at (%g,%g,%g): %g !!\n", x, y, z, (double)Eint );

   fluid[ENGY] = Hydro_ConEint2Etot( Dens, fluid[MOMX], fluid[MOMY], fluid[MOMZ], Eint, 0.0 );
   if ( Chimera_Profile )
   {
      int TID = 0;
#     ifdef OPENMP
      TID = omp_get_thread_num();
#     endif
      auto &Timing = Chimera_Timing[lv*Chimera_TimingThreads+TID];
      ++Timing.Samples;
      Timing.Mapping += std::chrono::duration<double>(EOSStart-SampleStart).count();
      Timing.EOSSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-EOSStart).count();
   }
}


// report initialization timing and source-read counts, then release resident mapping states
// keep reader metadata and radial progenitor storage until final cleanup
static void Init_User_AfterPoisson()
{
   if ( OPT__INIT == INIT_BY_FUNCTION )
   {
      const double Seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-Chimera_MappingStart).count();
      Aux_Message(stdout,"   CHIMERA rank %d remaining initialization: %.3f s (includes EOS setup, grid and gravity; excludes preload and output)\n",MPI_Rank,Seconds);
      Aux_Message(stdout,"   CHIMERA rank %d source reads during mapping: %zu\n",MPI_Rank,
                  Chimera_GetSourceReadCount()-Chimera_ReadsAtMappingStart);
      if ( Chimera_Profile )
      for ( int lv=0; lv<NLEVEL; ++lv )
      {
         ChimeraTiming_t Total;
         for ( int t=0; t<Chimera_TimingThreads; ++t )
         {
            const auto &Timing = Chimera_Timing[lv*Chimera_TimingThreads+t];
            Total.Samples += Timing.Samples; Total.Mapping += Timing.Mapping; Total.EOSSeconds += Timing.EOSSeconds;
         }
         if ( Total.Samples )
            Aux_Message(stdout,"   CHIMERA rank %d level %d: %zu samples; mapping %.3f, EOS %.3f summed thread-seconds\n",
                        MPI_Rank,lv,Total.Samples,Total.Mapping,Total.EOSSeconds);
      }
   }
   Chimera_FreeMappingData();
   std::vector<ChimeraTiming_t>().swap(Chimera_Timing);
}


// release the source model and clear the registered species field indices
static void End_ChimeraImport()
{
   Chimera_FreeSource();
   Chimera_SpeciesIdx.clear();
}


// write source time, bounce time and excised cutout mass into hdf5 metadata
static void Output_HDF5_UserPara( HDF5_Output_t *HDF5_UserPara )
{
   HDF5_UserPara->Add( "Chimera_SourceTime_s", &Chimera_SourceTime );
   HDF5_UserPara->Add( "Chimera_BounceTime_s", &Chimera_BounceTime );
   HDF5_UserPara->Add( "Chimera_CutoutMass", &Chimera_CutoutMass );
}

// integrate original source density over cutout cells on leaf patches for fresh initialization
// sum over mpi ranks to obtain the central excised mass in gamer code units
static void Init_CutoutMass()
{
   if ( OPT__INIT != INIT_BY_FUNCTION ) return;  // calculate the source mass only for fresh initialization

   double LocalCutoutMass = 0.0;  // mass contributed by this mpi rank

   for ( int Level=0; Level<NLEVEL; ++Level )  // visit every amr level
   {
      const int FluidBuffer = amr->FluSg[Level];  // select the current fluid-data buffer
      const double CellWidth = amr->dh[Level];   // cell width at this level, in code units
      const double CellVolume = CellWidth*CellWidth*CellWidth;

#     ifdef OPENMP
#     pragma omp parallel for reduction(+:LocalCutoutMass) schedule(static) // sum thread-private masses within this rank
#     endif
      for ( int PatchID=0; PatchID<amr->NPatchComma[Level][1]; ++PatchID )  // real local patches; excludes mpi buffer patches
      {
				 const auto *GeometryPatch = amr->patch[0][Level][PatchID];            // geometry and amr tree
         const auto *FluidPatch = amr->patch[FluidBuffer][Level][PatchID];     // current fluid state
         
         if ( GeometryPatch->son != -1 ) continue;  // skip patches with children

         for ( int k=0; k<PS1; ++k )  // ps1 is the number of cells along each patch dimension
         for ( int j=0; j<PS1; ++j )
         for ( int i=0; i<PS1; ++i )
         {
            if ( FluidPatch->fluid[Idx_Cutout][k][j][i] < 0.0 ) continue;  // skip cells outside the saved cutout mask

            const double x = GeometryPatch->EdgeL[0] + (i+0.5)*CellWidth;  // cell-center x; edgel is the patch's lower edge
            const double y = GeometryPatch->EdgeL[1] + (j+0.5)*CellWidth;  // cell-center y, in code units
            const double z = GeometryPatch->EdgeL[2] + (k+0.5)*CellWidth;  // cell-center z, in code units

            const double x_cm = (x-amr->BoxCenter[0])*UNIT_L;  // position relative to box center, converted to cm
            const double y_cm = (y-amr->BoxCenter[1])*UNIT_L;
            const double z_cm = (z-amr->BoxCenter[2])*UNIT_L;

            const std::vector<double> OriginalState =
               Chimera_Sample( x_cm, y_cm, z_cm,  // read original chimera material instead of grid fluff
                               Chimera_JoinStart, Chimera_JoinEnd,
                               Chimera_ExtendInner, Chimera_WindExterior );

            const double DensityCGS = OriginalState[CHIM_DENS];  // original density in g/cm^3

            if ( !std::isfinite(DensityCGS) || DensityCGS <= 0.0 )
               Aux_Error( ERROR_INFO, "Invalid cutout source density: %g !!\n", DensityCGS );  // stop on invalid source data

            const double DensityCode = DensityCGS/UNIT_D;  // convert density to gamer code units
            LocalCutoutMass += DensityCode*CellVolume;     // add this cell's original mass
         }
      }
   }

   MPI_Allreduce( &LocalCutoutMass, &Chimera_CutoutMass,
                  1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD );  // sum all ranks; return the global mass to every rank

   if ( MPI_Rank == 0 )  // print once, from rank zero
      Aux_Message( stdout, "   Initial cutout mass = %13.7e g\n",
                   Chimera_CutoutMass*UNIT_M );  // convert code mass to grams
}


#ifdef GRAVITY  // these gravity variables exist only when gamer is compiled with gravity

// set the external point-mass center, gravitational mass factor and zero softening
// copy the updated gravity parameters to gpu constant memory in gpu builds
static void UpdateCutoutGravityParameters( const double Time, const int Level )
{
   // gamer's callback requires time and level, although this function does not use them.

   ExtAcc_AuxArray[0] = amr->BoxCenter[0];  // store source x coordinate; boxcenter[0] means box-center x
   ExtAcc_AuxArray[1] = amr->BoxCenter[1];  // store source y coordinate; boxcenter[1] means box-center y
   ExtAcc_AuxArray[2] = amr->BoxCenter[2];  // store source z coordinate; boxcenter[2] means box-center z
   ExtAcc_AuxArray[3] = NEWTON_G*Chimera_CutoutMass;  // store g times the current central mass, in code units
   ExtAcc_AuxArray[4] = 0.0;  // [4]: softening length; zero selects an unsoftened point mass

#  ifdef GPU
   CUAPI_SetConstMemory_ExtAccPot();  // copy updated gravity parameters from cpu to gpu
#  endif
}

// declare existing gamer functions so this file can call them.
void SetCPUExtAcc_PointMass( ExtAcc_t &FunctionPointer );

#  ifdef GPU
void SetGPUExtAcc_PointMass( ExtAcc_t &FunctionPointer );
#  endif


// select the built-in gamer cpu and optional gpu point-mass acceleration routines
static void InitializeCutoutAcceleration()
{
   SetCPUExtAcc_PointMass( CPUExtAcc_Ptr );  // set gamer's cpu acceleration pointer to its built-in point-mass routine

#  ifdef GPU
   SetGPUExtAcc_PointMass( GPUExtAcc_Ptr );  // set gamer's gpu acceleration pointer to the corresponding gpu routine
#  endif
}

#endif


// validate and configure the problem, then register initialization, output and gravity callbacks
void Init_TestProb_Hydro_ChimeraImport()
{
   if ( MPI_Rank == 0 )    Aux_Message( stdout, "%s ...\n", __FUNCTION__ );

   Validate();

#  if ( MODEL == HYDRO && defined SUPPORT_HDF5 )
   SetParameter();

#  if ( EOS == EOS_USER )
   EoS_Init_Ptr                   = EoS_Init_Helmholtz;
   EoS_End_Ptr                    = EoS_End_Helmholtz;
#  endif
   Init_Field_User_Ptr            = AddNewField;
   Init_Function_User_Ptr         = SetGridIC;
	 Init_User_Ptr                  = Init_CutoutMass; // mass in the cutout
   Flag_User_Ptr                  = Flag_CutoutBoundary;
   Init_User_AfterPoisson_Ptr     = Init_User_AfterPoisson;
   End_User_Ptr                   = End_ChimeraImport;
   Output_HDF5_InputTest_Ptr       = LoadInputTestProb;
   Output_HDF5_UserPara_Ptr        = Output_HDF5_UserPara;
#  ifdef GRAVITY
   Init_ExtAcc_Ptr = InitializeCutoutAcceleration;  // select the point-mass functions during gravity initialization
   Poi_UserWorkBeforePoisson_Ptr = UpdateCutoutGravityParameters;  // supply the center and latest gm before each gravity calculation
#  endif

#  endif

   if ( MPI_Rank == 0 )    Aux_Message( stdout, "%s ... done\n", __FUNCTION__ );
}


#else

// report unsupported compilation when hydro or hdf5 support is absent
void Init_TestProb_Hydro_ChimeraImport()
{
   Aux_Error( ERROR_INFO, "ChimeraImport requires HYDRO and HDF5 !!\n" );
}

#endif // hydro + hdf5
