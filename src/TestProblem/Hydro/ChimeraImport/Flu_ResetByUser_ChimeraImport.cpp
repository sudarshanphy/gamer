#include "GAMER.h"
#include <cmath>

#if ( MODEL == HYDRO && defined SUPPORT_HDF5 )

namespace
{
   double CutoutRadiusCm = 0.0;
   double *CentralMass = nullptr;  // Owned by the ChimeraImport initializer.
   real Refill[NCOMP_TOTAL] = {};
}

// Call once after the fields and EOS are initialized.
// Radius, density, and pressure are in cgs. Central mass is in code units.
void PrepareChimeraCutoutReset( const double RadiusCm, const double DensityCGS,
                               const double PressureCGS, double &CutoutMass )
{
   CutoutRadiusCm = RadiusCm;
   CentralMass = &CutoutMass;
   if ( CutoutRadiusCm <= 0.0 )
   {
      return;
   }

   for ( int v=0; v<NCOMP_TOTAL; ++v )
   {
      Refill[v] = 0.0;
   }

   const real Density = FMAX( (real)(DensityCGS/UNIT_D), (real)MIN_DENS );
   const real Pressure = PressureCGS/UNIT_P;
   Refill[DENS] = Density;
   Refill[GetFieldIndex("Cutout", CHECK_ON)] = 1.0;
   Refill[GetFieldIndex("X_ar40", CHECK_ON)] = Density;

#  if ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ )
   Refill[YE]   = Density*(18.0/40.0);
   Refill[SUMY] = Density*( 1.0/40.0);
#  else
   Refill[GetFieldIndex("Ye",   CHECK_ON)] = Density*(18.0/40.0);
   Refill[GetFieldIndex("SumY", CHECK_ON)] = Density*( 1.0/40.0);
#  endif

   for ( int v=NCOMP_FLUID; v<NCOMP_TOTAL; ++v )
   {
      if ( PassiveFloorMask & BIDX(v) )
      {
         Refill[v] = FMAX( Refill[v], TINY_NUMBER );
      }
   }
   if ( OPT__NORMALIZE_PASSIVE )
   {
      Hydro_NormalizePassive( Density, Refill+NCOMP_FLUID, PassiveNorm_NVar, PassiveNorm_VarIdx );
   }

   // Momentum is zero, so total energy is the internal energy density.
   const real Eint = EoS_DensPres2Eint_CPUPtr( Density, Pressure, Refill+NCOMP_FLUID,
                                             EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table );
   if ( !std::isfinite(Eint) || Eint <= 0.0 )
   {
      Aux_Error( ERROR_INFO, "Invalid cutout refill internal energy: %g !!\n", (double)Eint );
   }
   Refill[ENGY] = FMAX( Eint, (real)MIN_EINT );

#  ifdef DUAL_ENERGY
   Refill[DUAL] = Hydro_Con2Dual( Density, 0.0, 0.0, 0.0, Refill[ENGY], Refill+NCOMP_FLUID, 0.0,
                                  EoS_DensEint2Pres_CPUPtr, EoS_CREint2CRPres_CPUPtr, EoS_AuxArray_Flt,
                                  EoS_AuxArray_Int, h_EoS_Table, PassiveFloorMask );
#  endif
}

// Return +1 for inside, -1 for outside, or 0 for a mixed patch.
static int GetCutoutLabel( const real Mask[PS1][PS1][PS1] )
{
   const real First = Mask[0][0][0];

   if ( First != 1.0 && First != -1.0 )
   {
      return 0;
   }

   for ( int k=0; k<PS1; ++k )
   {
      for ( int j=0; j<PS1; ++j )
      {
         for ( int i=0; i<PS1; ++i )
         {
            if ( Mask[k][j][i] != First )
            {
               return 0;
            }
         }
      }
   }

   return int(First);
}

// Reset real cutout patches in the freshly evolved fluid buffer.
void ResetCutout( const int lv, const int FluSg, const int MagSg,
                  const double TimeNew, const double dt )
{
   if ( CentralMass == nullptr )
   {
      Aux_Error( ERROR_INFO, "Call PrepareChimeraCutoutReset before evolving the cutout !!\n" );
   }
   if ( CutoutRadiusCm <= 0.0 || dt <= 0.0 )
   {
      return;
   }

   const FieldIdx_t CutoutIdx = GetFieldIndex( "Cutout", CHECK_ON );
   const double dh = amr->dh[lv];
   const double CellVolume = CUBE(dh);
   double LocalDensityDifference = 0.0;

#  ifdef OPENMP
#  pragma omp parallel for reduction(+:LocalDensityDifference) schedule(static)
#  endif
   for ( int PID=0; PID<amr->NPatchComma[lv][1]; ++PID )
   {
      const bool IsLeaf = ( amr->patch[0][lv][PID]->son == -1 );
      auto &Fluid = amr->patch[FluSg][lv][PID]->fluid;
      const int Label = GetCutoutLabel( Fluid[CutoutIdx] );

      // A mixed patch must stay covered by its children.
      if ( Label == 0 && IsLeaf )
      {
         Aux_Error( ERROR_INFO, "Mixed Cutout label on leaf patch: lv=%d PID=%d !!\n", lv, PID );
      }

      // Skip outside patches and mixed parents.
      if ( Label != 1 )
      {
         continue;
      }

      for ( int k=0; k<PS1; ++k )
      {
         for ( int j=0; j<PS1; ++j )
         {
            for ( int i=0; i<PS1; ++i )
            {
               // Count each volume only at its finest active level.
               if ( IsLeaf )
               {
                  LocalDensityDifference += double(Fluid[DENS][k][j][i]) - double(Refill[DENS]);
               }

               for ( int v=0; v<NCOMP_TOTAL; ++v )
               {
                  Fluid[v][k][j][i] = Refill[v];
               }
            }
         }
      }
   }

   // Only leaf cells contribute mass. All ranks participate in the reduction.
   const double LocalMass = LocalDensityDifference*CellVolume;
   double GlobalMass = 0.0;
   MPI_Allreduce( &LocalMass, &GlobalMass, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD );
   *CentralMass += GlobalMass;
}

#endif // HYDRO with HDF5
