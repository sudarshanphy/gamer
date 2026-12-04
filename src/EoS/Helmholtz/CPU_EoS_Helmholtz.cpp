#include "CUFLU.h"
#if ( MODEL == HYDRO && ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) ) )
#include <fstream>
#include <cmath>
#include <string>
#include <cstdlib>
#ifdef GPU
#error Helmholtz currently supports CPU only
#endif
#if defined SRHD || defined BAROTROPIC_EOS
#error Helmholtz requires Newtonian, nonbarotropic hydro
#endif
#ifndef FLOAT8
#error Helmholtz requires double precision
#endif

// FLASH-X Helmholtz kernel: photon + ion + electron/positron + Coulomb energy.
// Follows the user EOS template: auxiliary arrays, conversion callbacks, initialization.
// All solver state is local; immutable tables enter through GAMER's Table argument.
extern "C" void gamer_helm(double,double,double,double,const double*,const double*,const double*,double*);
static const int Helm_ND=541, Helm_NT=201, Helm_NTable=Helm_ND*Helm_NT*27;

static bool Helm_Evaluate( const double Dens, const double Temp, const real Passive[],
                          const double A[], const int I[], const real *const Table[], double Out[] )
{
   if ( !Passive || !Table[0] || !(Dens>0.) ) return false;
   const double Ye=Passive[I[0]]/Dens, SumY=Passive[I[1]]/Dens;
   const double Rho=Dens*A[0], Rhoe=Rho*Ye;
   if ( !std::isfinite(SumY) || !(SumY>0. && SumY<=1.000001) || !(Ye>0. && Ye<=1.) ||
        !(Temp>=10. && Temp<=1.e11) || !(Rhoe>=1.e-18 && Rhoe<=1.e9) ) return false;
   gamer_helm(Rho,Temp,Ye,SumY,Table[0],Table[0]+Helm_NTable,Table[0]+Helm_NTable+Helm_NT*5,Out);
   return std::isfinite(Out[0]) && std::isfinite(Out[1]) && Out[0]>0.;
}

// Safeguarded Newton iteration in log(T), bracketed over the actual table domain.
// Target is CGS pressure (Var=0) or CGS specific internal energy (Var=1).
static double Helm_Invert( double Dens, double Target, int Var, const real Passive[],
                           const double A[], const int I[], const real *const Table[], double Out[],
                           const double TempGuess = NAN )
{
   double Lo=log(10.), Hi=log(1.e11), L[6], H[6];
   if ( !std::isfinite(Target) || !Helm_Evaluate(Dens,10.,Passive,A,I,Table,L) ||
        !Helm_Evaluate(Dens,1.e11,Passive,A,I,Table,H) || Target<L[Var] || Target>H[Var] ) return NAN;
   if(Target==L[Var]) { for(int v=0;v<6;v++) Out[v]=L[v]; return 10.; }
   if(Target==H[Var]) { for(int v=0;v<6;v++) Out[v]=H[v]; return 1.e11; }
   // The imported temperature is a starting guess, not an imposed solution.
   // Invalid guesses retain the previous geometric-midpoint initialization.
   const bool UseGuess = std::isfinite(TempGuess) && TempGuess>=10. && TempGuess<=1.e11;
   double X=UseGuess ? log(TempGuess) : 0.5*(Lo+Hi);
   for (int i=0; i<100; ++i)
   {
      const double T=fmin(1.e11,fmax(10.,exp(X)));
      if (!Helm_Evaluate(Dens,T,Passive,A,I,Table,Out))
      {
         if ( i==0 && UseGuess ) { X=0.5*(Lo+Hi); continue; }
         return NAN;
      }
      const double F=Out[Var]-Target;
      if (fabs(F)<=1.e-10*fmax(fabs(Target),1.)) return T;
      if (F>0.) Hi=X; else Lo=X;
      const double Next=X-F/(T*Out[Var+4]);
      X=(std::isfinite(Next) && Next>Lo && Next<Hi) ? Next : 0.5*(Lo+Hi);
   }
   return NAN;
}

#define HELM_ARGS const real Dens, const real Input, const real Passive[], const double A[], const int I[], const real *const Table[EOS_NTABLE_MAX]
static real EoS_DensEint2Pres_Helmholtz(HELM_ARGS)
{
   double O[6]; return std::isfinite(Helm_Invert(Dens,Input*A[1]/(Dens*A[0]),1,Passive,A,I,Table,O)) ? O[0]/A[1] : NAN;
}
static real EoS_DensPres2Eint_Helmholtz(HELM_ARGS)
{
   double O[6]; return std::isfinite(Helm_Invert(Dens,Input*A[1],0,Passive,A,I,Table,O)) ? Dens*A[0]*O[1]/A[1] : NAN;
}
// Explicit initialization helper: all guess state is local to this call, so
// simultaneous cells/threads cannot overwrite one another's temperature guess.
// Dens and Pres are in GAMER units; TempGuess is in kelvin.
real Helmholtz_DensPres2EintWithGuess( const real Dens, const real Pres,
                                     const real Passive[], const double TempGuess )
{
   double Out[6];
   const double Temp = Helm_Invert(Dens,Pres*EoS_AuxArray_Flt[1],0,Passive,
                                  EoS_AuxArray_Flt,EoS_AuxArray_Int,h_EoS_Table,Out,TempGuess);
   return std::isfinite(Temp) ? Dens*EoS_AuxArray_Flt[0]*Out[1]/EoS_AuxArray_Flt[1] : NAN;
}

static real EoS_DensPres2CSqr_Helmholtz(HELM_ARGS)
{
   double O[6]; return std::isfinite(Helm_Invert(Dens,Input*A[1],0,Passive,A,I,Table,O)) ? O[3]*O[0]/(Dens*A[1]) : NAN;
}
static real EoS_DensEint2Temp_Helmholtz(HELM_ARGS)
{
   double O[6]; return Helm_Invert(Dens,Input*A[1]/(Dens*A[0]),1,Passive,A,I,Table,O);
}
static real EoS_DensTemp2Pres_Helmholtz(HELM_ARGS)
{
   double O[6]; return Helm_Evaluate(Dens,Input,Passive,A,I,Table,O) ? O[0]/A[1] : NAN;
}
// Entropy proxy used by GAMER's dual-energy formulation is gamma-law specific.
// This EOS returns NAN for that optional conversion, and does not support dual energy.
static real EoS_DensEint2Entr_Helmholtz(HELM_ARGS) { return NAN; }
#undef HELM_ARGS

void EoS_SetAuxArray_Helmholtz(double A[], int I[])
{
   if (!OPT__UNIT) Aux_Error(ERROR_INFO,"Helmholtz requires OPT__UNIT !!\n");
   A[0]=UNIT_D; A[1]=UNIT_P;
#if ( EOS == EOS_USER )
   I[0]=GetFieldIndex( "Ye",   CHECK_ON ) - NCOMP_FLUID;
   I[1]=GetFieldIndex( "SumY", CHECK_ON ) - NCOMP_FLUID;
#else
   I[0]=YE-NCOMP_FLUID;
   I[1]=SUMY-NCOMP_FLUID;
#endif
}
void EoS_SetCPUFunc_Helmholtz()
{
   EoS_DensEint2Pres_CPUPtr=EoS_DensEint2Pres_Helmholtz;
   EoS_DensPres2Eint_CPUPtr=EoS_DensPres2Eint_Helmholtz;
   EoS_DensPres2CSqr_CPUPtr=EoS_DensPres2CSqr_Helmholtz;
   EoS_DensEint2Temp_CPUPtr=EoS_DensEint2Temp_Helmholtz;
   EoS_DensTemp2Pres_CPUPtr=EoS_DensTemp2Pres_Helmholtz;
   EoS_DensEint2Entr_CPUPtr=EoS_DensEint2Entr_Helmholtz;
   EoS_General_CPUPtr=NULL;
}
void EoS_End_Helmholtz() { delete [] h_EoS_Table[0]; h_EoS_Table[0]=NULL; }
void EoS_Init_Helmholtz()
{
#ifdef DUAL_ENERGY
   Aux_Error(ERROR_INFO,"Helmholtz does not support DUAL_ENERGY !!\n");
#endif
   EoS_SetAuxArray_Helmholtz(EoS_AuxArray_Flt,EoS_AuxArray_Int);
   EoS_SetCPUFunc_Helmholtz();
   // Extended FLASH table, rho*Ye = 10^-18..10^9 and T = 10^1..10^11 K.
   std::ifstream In("helm_table_extHelm.dat");
   if (!In) Aux_Error(ERROR_INFO,"Cannot open helm_table_extHelm.dat !!\n");
   h_EoS_Table[0]=new real[Helm_NTable+5*(Helm_NT+Helm_ND)]();
   real *Data=h_EoS_Table[0];
   const int Start[4]={0,9,13,17}, Count[4]={9,4,4,4};
   for(int b=0;b<4;b++) for(int j=0;j<Helm_NT;j++) for(int i=0;i<Helm_ND;i++)
      for(int k=0;k<Count[b];k++)
      {
         double V=0.;
         std::string Token;
         if (!(In>>Token)) Aux_Error(ERROR_INFO,"Truncated Helmholtz table !!\n");
         // Fortran formatted output can omit E before a three-digit exponent.
         for(char &C:Token) if(C=='D' || C=='d') C='E';
         if(Token.find_first_of("Ee")==std::string::npos)
         {
            const size_t Exp=Token.find_last_of("+-");
            if(Exp!=std::string::npos && Exp>0) Token.insert(Exp,"E");
         }
         char *End;
         V=std::strtod(Token.c_str(),&End);
         if(End!=Token.c_str()+Token.size() || End==Token.c_str()) V=NAN;
         if (!std::isfinite(V)) Aux_Error(ERROR_INFO,"Invalid/truncated Helmholtz table !!\n");
         Data[(Start[b]+k)*Helm_ND*Helm_NT+j*Helm_ND+i]=V;
      }
   for(int q=0;q<2;q++)
   {
      const int N=q ? Helm_ND : Helm_NT;
      real *Grid=Data+Helm_NTable+(q ? Helm_NT*5 : 0);
      for(int i=0;i<N;i++) Grid[i]=pow(10.,(q ? -18. : 1.)+i*0.05);
      for(int i=0;i<N-1;i++)
      {
         double Delta=Grid[i+1]-Grid[i];
         Grid[N+i]=Delta; Grid[2*N+i]=Delta*Delta;
         Grid[3*N+i]=1./Delta; Grid[4*N+i]=1./(Delta*Delta);
      }
   }
}
#endif
