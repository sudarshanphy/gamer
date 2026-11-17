// GAMER placement: src/TestProblem/Hydro/ChimeraImport/Convert_Chimera.cpp

#ifndef CHIMERA_IMPORT_STANDALONE
#include "GAMER.h"
#endif

#if defined CHIMERA_IMPORT_STANDALONE || ( MODEL == HYDRO && defined SUPPORT_HDF5 )
#include <cmath>

//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_ConvertSpecificEnergy
// Description :  Translate native CHIMERA specific energy to the supplied Flash-X reader's reference
// Note        :  This does not establish compatibility with a particular GAMER nuclear EOS table.
// Parameter   :  EintNative        : native e_int [erg/g]
//                BindingPerBaryon : positive composition-weighted binding [MeV/baryon]
//                Ye               : electron fraction
// Return      :  Converted specific energy [erg/g]
//-------------------------------------------------------------------------------------------------------
double Chimera_ConvertSpecificEnergy( const double EintNative, const double BindingPerBaryon, const double Ye )
{
   const double MeVPerBaryon2CGS = 1.602176634e-6*6.02214076e23;
   const double RestMassYe = (1.674927471e-24-1.67262192369e-24-9.1093837015e-28)*
                            2.99792458e10*2.99792458e10*6.02214076e23;
   return EintNative + ( (BindingPerBaryon-8.9)*MeVPerBaryon2CGS + RestMassYe*Ye );
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_Spherical2Cartesian
// Description :  Convert physical local spherical velocity into global Cartesian velocity
// Note        :  Yang uses (x',y',z')=(-x,z,y), whose rotation is its own inverse.
// Parameter   :  Theta/Phi          : local patch angles [radian]
//                VelR/VelTheta/VelPhi : physical spherical velocity components [cm/s]
//                IsYang             : true for the Yang patch
//                VelCartesian       : output global Cartesian velocity [cm/s]
// Return      :  VelCartesian[]
//-------------------------------------------------------------------------------------------------------
void Chimera_Spherical2Cartesian( const double Theta, const double Phi, const double VelR,
                                  const double VelTheta, const double VelPhi, const bool IsYang,
                                  double VelCartesian[] )
{
   const double SinTheta = std::sin(Theta), CosTheta = std::cos(Theta);
   const double SinPhi = std::sin(Phi), CosPhi = std::cos(Phi);
   const double VelX = VelR*SinTheta*CosPhi + VelTheta*CosTheta*CosPhi - VelPhi*SinPhi;
   const double VelY = VelR*SinTheta*SinPhi + VelTheta*CosTheta*SinPhi + VelPhi*CosPhi;
   const double VelZ = VelR*CosTheta - VelTheta*SinTheta;
   if ( IsYang )
   {
      VelCartesian[0] = -VelX;
      VelCartesian[1] = VelZ;
      VelCartesian[2] = VelY;
   }
   else
   {
      VelCartesian[0] = VelX;
      VelCartesian[1] = VelY;
      VelCartesian[2] = VelZ;
   }
}


//-------------------------------------------------------------------------------------------------------
// Function    :  Chimera_Radial2Cartesian
// Description :  Convert a spherically symmetric progenitor's radial velocity to Cartesian components
// Parameter   :  VelR          : radial velocity [cm/s]
//                RadialUnit    : global radial unit vector
//                VelCartesian  : output Cartesian velocity [cm/s]
// Return      :  VelCartesian[]
//-------------------------------------------------------------------------------------------------------
void Chimera_Radial2Cartesian( const double VelR, const double RadialUnit[], double VelCartesian[] )
{
   for ( int d=0; d<3; d++ )    VelCartesian[d] = VelR*RadialUnit[d];
}

#endif // standalone conversions or HYDRO + HDF5
