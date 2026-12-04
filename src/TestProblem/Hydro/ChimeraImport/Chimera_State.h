#ifndef CHIMERA_STATE_H
#define CHIMERA_STATE_H

// Flat source-state layout shared by the reader, mapper and initializer.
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
#if !defined CHIMERA_IMPORT_STANDALONE && ( EOS == EOS_USER || ( defined EOS_HELMHOLTZ && EOS == EOS_HELMHOLTZ ) )
   CHIM_SUMY,
#endif
   CHIM_SPECIES_BEGIN
};

// Source storage is populated serially, then read without mutation by mapping threads.
#include <cstddef>
size_t Chimera_SourceSizeBytes();
size_t Chimera_PreloadSource( double MaxGiB );
bool Chimera_SourceIsResident();
void Chimera_FreeMappingData();
size_t Chimera_GetSourceReadCount();
// D9.6 3D Flash-X source cutoff and field-specific bridge. Configure before preload;
// prepare the immutable reference state after preload and before mapping threads.
void Chimera_ConfigureFlashXMapping( double &JoinStart_cm, double &JoinEnd_cm );
void Chimera_PrepareFlashXBridge();

#endif // CHIMERA_STATE_H
