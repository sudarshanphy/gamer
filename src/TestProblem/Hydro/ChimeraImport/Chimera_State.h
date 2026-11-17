// GAMER placement: src/TestProblem/Hydro/ChimeraImport/Chimera_State.h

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

#endif // CHIMERA_STATE_H
