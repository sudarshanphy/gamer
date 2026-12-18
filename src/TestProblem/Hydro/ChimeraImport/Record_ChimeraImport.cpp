#include "GAMER.h"

#if ( MODEL == HYDRO && defined SUPPORT_HDF5 )
#include "Chimera_State.h"

// Record the central mass after initialization and after each base-level step.
// The reset has already summed the mass transfer across ranks.
void Record_ChimeraImport_CutoutMass( const double CutoutMass, const double CooledMass )
{
   if ( MPI_Rank != 0 )
   {
      return;
   }

   static const double StartingMass = CutoutMass;
   static double PreviousMass = StartingMass;
   static double PreviousCooledMass = CooledMass;
   static bool FirstRecord = true;

   char FileName[2*MAX_STRING];
   snprintf( FileName, sizeof(FileName), "%s/Record__CutoutMass", OUTPUT_DIR );
   FILE *File = fopen( FileName, "a" );
   if ( File == NULL )
   {
      Aux_Error( ERROR_INFO, "Cannot open %s !!\n", FileName );
   }

   // Start each run with a header and a row for its starting mass.
   int HeaderStatus = 0;
   if ( FirstRecord )
   {
      HeaderStatus = fprintf( File, "# Step Time_s NetAccretedStep_g NetAccretedSinceStart_g CentralCutoutMass_g "
                                    "CooledStep_g CooledSinceStart_g PNSGravitatingMass_g\n" );
   }

   const double StepAccreted = (CutoutMass-PreviousMass)*UNIT_M;
   const double TotalAccreted = (CutoutMass-StartingMass)*UNIT_M;
   const double StepCooled = (CooledMass-PreviousCooledMass)*UNIT_M;
   const double TotalCooled = CooledMass*UNIT_M;
   const double PNSGravitatingMass = (CutoutMass-CooledMass)*UNIT_M;
   const int RowStatus = fprintf( File, "%ld %.16e %.16e %.16e %.16e %.16e %.16e %.16e\n",
                                  Step, Time[0]*UNIT_T, StepAccreted, TotalAccreted, CutoutMass*UNIT_M,
                                  StepCooled, TotalCooled, PNSGravitatingMass );
   const int CloseStatus = fclose( File );
   if ( HeaderStatus < 0 || RowStatus < 0 || CloseStatus != 0 )
   {
      Aux_Error( ERROR_INFO, "Cannot write %s !!\n", FileName );
   }

   FirstRecord = false;
   PreviousMass = CutoutMass;
   PreviousCooledMass = CooledMass;
}

#endif // HYDRO with HDF5
