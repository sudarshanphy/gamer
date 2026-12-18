#ifndef CHIMERA_STATE_H
#define CHIMERA_STATE_H

#include <cstddef>
#include <string>
#include <vector>

// flat source-state layout shared by the reader, mapper and initializer.
enum
{
   CHIM_DENS = 0,
   CHIM_TEMP,
   CHIM_PRES,
   CHIM_EINT_SPEC,
   CHIM_VELX,
   CHIM_VELY,
   CHIM_VELZ,
   CHIM_YE,
#if ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
   CHIM_SUMY,
#endif
   CHIM_SPECIES_BEGIN
};

// share source metadata between readers, mapping and gamer initialization
extern size_t Chimera_NVar, Chimera_RadialOffset;
extern double Chimera_SourceTime, Chimera_BounceTime;
extern std::vector<std::string> Chimera_SpeciesNames;
extern std::vector<double> Chimera_NativeRadiusCenter;
extern std::vector<double> Chimera_RadiusEdge, Chimera_ThetaEdge, Chimera_PhiEdge;
extern std::vector<double> Chimera_RadiusVolumeCenter, Chimera_ThetaVolumeCenter, Chimera_PhiCenter;
extern std::vector<double> Chimera_ProgenitorRadiusCenter, Chimera_ProgenitorRadiusEdge, Chimera_ProgenitorState;

// validate source data and share isotope and composition helpers between readers
void Chimera_Require( bool Condition, const std::string& Message );
void Chimera_CheckAxis( const std::vector<double>& a );
const std::vector<std::string>& Chimera_GetElementNames();
void Chimera_CompleteMassFractions( double* x, size_t count );

// load native or prepared snapshots and radial progenitor profiles
void Chimera_LoadNative( const char *BaseNameIn, const char *ProgenitorFileIn,
                         size_t FilesPerGrid, const char *SelectedSpeciesIn );
void Chimera_LoadPrepared( const char *FileNameIn );
void Chimera_LoadProgenitor( const char *FileName, const char *SelectedSpecies );
void Chimera_ReadProgenitor( const std::string& FileName, const std::string& SelectedSpecies,
                             const std::vector<std::string>& NativeSpeciesNames );
std::vector<double> Chimera_ReadStateTile( size_t GridID, size_t PhiIdx, size_t ThetaIdx, size_t RadiusIdx,
                                          size_t NPhiRead, size_t NThetaRead, size_t NRRead );
void Chimera_FreeSource();

// convert imported specific energy and spherical velocity components
double Chimera_ConvertSpecificEnergy( double EintNative, double BindingPerBaryon, double Ye );
void Chimera_Spherical2Cartesian( double Theta, double Phi, double VelR, double VelTheta,
                                  double VelPhi, bool IsYang, double VelCartesian[] );
void Chimera_Radial2Cartesian( double VelR, const double RadialUnit[], double VelCartesian[] );

// Map a GAMER cell position, using patch-centre core selection and cell-radius exterior selection.
std::vector<double> MapInitialState( double x, double y, double z, int lv,
   double CoreRadius, double CoreDensity, double CorePressure, size_t ArgonSlot,
   double JoinStart, double JoinEnd, bool ExtendInner, bool WindExterior,
   bool &InCore, bool &InCSM );

// manage immutable source storage before and after threaded sampling
size_t Chimera_SourceSizeBytes();
size_t Chimera_PreloadSource( double MaxGiB );
bool Chimera_SourceIsResident();
void Chimera_FreeMappingData();
size_t Chimera_GetSourceReadCount();
// calculate the flash-x bridge endpoints and cache its fixed yin reference state
void Chimera_ConfigureFlashXMapping( double &JoinStart_cm, double &JoinEnd_cm );
void Chimera_PrepareFlashXBridge();

// reset cutout region during evolution
void ResetCutout( int lv, int FluSg, int MagSg, double TimeNew, double dt );

void PrepareChimeraCutoutReset( double RadiusCm, double DensityCGS,
                              double PressureCGS, double &CutoutMass );

// write the mass history from the ChimeraImport user recorder
void Record_ChimeraImport_CutoutMass( double CutoutMass, double CooledMass );

#endif // chimera_state_h
