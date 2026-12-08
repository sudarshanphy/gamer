#include "GAMER.h"

// Numerical conversions only: source energy reference and velocity rotations.
// These functions do not read files, select regions or change the mapped density.

#if ( MODEL == HYDRO && defined SUPPORT_HDF5 )
#include "Chimera_State.h"
#include <cmath>

// return specific internal energy in erg per gram using the supplied flash-x energy reference
// include nuclear binding relative to 8.9 mev per baryon and the electron-fraction rest-mass correction
double Chimera_ConvertSpecificEnergy( const double EintNative, const double BindingPerBaryon, const double Ye )
{
   // convert binding energy from mev per baryon to erg per gram
   const double MeVPerBaryon2CGS = 1.602176634e-6*6.02214076e23;
   // calculate the neutron-proton-electron rest-mass correction per gram
   const double RestMassYe = (1.674927471e-24-1.67262192369e-24-9.1093837015e-28)*
                            2.99792458e10*2.99792458e10*6.02214076e23;
   // shift the binding reference by 8.9 mev per baryon and add the electron-fraction correction
   return EintNative + ( (BindingPerBaryon-8.9)*MeVPerBaryon2CGS + RestMassYe*Ye );
}

// rotate physical radial, polar and azimuthal velocities into global cartesian components
// apply the yang-to-global rotation when the source belongs to the yang patch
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

// multiply a radial speed by the global radial unit vector to obtain cartesian velocity
void Chimera_Radial2Cartesian( const double VelR, const double RadialUnit[], double VelCartesian[] )
{
   for ( int d=0; d<3; d++ )
   {
      VelCartesian[d] = VelR*RadialUnit[d];
   }
}

#endif // hydro + hdf5
