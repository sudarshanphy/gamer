# ChimeraImport notes

I use this problem to initialize GAMER from the CHIMERA snapshot in the inner
region, join it to the radial progenitor, and extend the surface into the CSM.
The native mapping follows the Flash-X D9.6 prescription. The uniform inner
core replaces the imported material inside the cutout.

## Build locally on Ubuntu

Install the compilers and development libraries for the CPU build with MPI.

```sh
sudo apt install build-essential gfortran python3 openmpi-bin libopenmpi-dev \
    libhdf5-dev libfftw3-dev libfftw3-mpi-dev
```

The build script uses `configs/local_gnu.config`. On x86-64 Ubuntu with
system libraries, use these settings in that file.

```text
MPI_PATH /usr
FFTW3_PATH /usr
HDF5_PATH /usr/lib/x86_64-linux-gnu/hdf5/serial
CXX g++
CXX_MPI mpicxx
CXXFLAG -O3
OPENMPFLAG -fopenmp
```

From the GAMER repository root, run the build script from `src` and compile.

```sh
cd src
mkdir -p Object
sh ../example/test_problem/Hydro/ChimeraImport/generate_make.sh --machine=local_gnu
make -j4
```

The script selects CPU MPI/OpenMP, the Helmholtz user EOS, gravity, HDF5, and
14 passive fields. A successful build copies the executable to `bin/gamer`.

## Files and their functionality

| File | Contents |
| --- | --- |
| [ReadChimera.cpp](ReadChimera.cpp) | CHIMERA HDF5 reading, nuclear metadata, native abundance reduction, source-file handling, and the prepared-file reader. |
| [ReadProgenitor.cpp](ReadProgenitor.cpp) | Progenitor text reading, isotope identification, mass/Ye adjustment, SumY, and radial coordinates. |
| [MapInitialState.cpp](MapInitialState.cpp) | Core/CHIMERA/transition/progenitor/CSM selection, interpolation, and resident source storage. |
| [Convert_Chimera.cpp](Convert_Chimera.cpp) | Velocity rotations and the imported specific-energy reference. |
| [Init_TestProb_Hydro_ChimeraImport.cpp](Init_TestProb_Hydro_ChimeraImport.cpp) | Input parameters, conserved-field assignment, EOS calls, cutout mass, and GAMER callbacks. |
| [Record_ChimeraImport.cpp](Record_ChimeraImport.cpp) | Text history of net accretion, PNS cooling, and the gravitating PNS mass. |
| [Chimera_State.h](Chimera_State.h) | Shared imported-state layout and function declarations. |

To follow the code, start at `MapInitialState()`: it shows the core and the
CHIMERA/transition/progenitor/CSM branches in order. Then follow `SetGridIC()`
for unit conversion and EOS calls. The two reader files only load source data;
`Convert_Chimera.cpp` only contains the numerical conversions. Control blocks
use braces even for one statement, and longer loops are written out rather
than chained on one line.

## Input and initialization

Set the main runtime options in `Input__TestProb`.

```text
Chimera_BaseName       IC/chimera/chimera_02560_grid
Chimera_Progenitor     IC/d96xn160.txt
Chimera_FilesPerGrid   18
Chimera_Species        ni56,ni60,fe56,co56,h1,he4,c12,o16,si28,ar40
Chimera_CSMExterior    1
Chimera_EnergyMode     1
Chimera_PNSCool        0
Chimera_PNSCoolTime    3.0
```

`SetParameter()` reads these settings, loads the snapshot and progenitor,
calculates the bridge radii, and preloads the reduced CHIMERA data. The fixed
bridge reference is cached before grid initialization. Mapping then uses
resident data without further HDF5 reads.

`AddNewField()` registers the species and composition fields. `SetGridIC()`
samples the source for each cell, applies the core replacement where needed,
and fills GAMER's conserved variables. The source storage is released after
initialization and the initial Poisson solve.

The cell initialization is kept in four steps:

```text
MapInitialState()       choose the region and return cgs primitives
SetConservedFields()    fill density, momentum, composition and the cutout flag
GetInternalEnergy()    apply the core/stellar/CSM energy policy
Hydro_ConEint2Etot()    add kinetic energy
```

`MapInitialState()` lives in `MapInitialState.cpp`. It uses the patch centre
for the core test, so the whole patch keeps the same cutout flag. Outside the
core, the same function selects CHIMERA, the transition, the progenitor or CSM
with explicit `if/else` branches. The core assignments, transition weights and
CSM scaling are written in those branches so they can be followed in one place.
Every `if`, `else`, and loop in the edited C++ files uses braces, including
single-statement bodies. The main region branches have closing comments.
The existing cutout signs are preserved: `+1` in the core and `-1` outside.
`Flag_CutoutBoundary()` tests for opposite signs across the six cell faces,
using zero as the separator. It requests refinement on either side of that
interface. The comments identify the current fluid buffer, the patch's sibling
and parent links, and the fine-to-coarse index conversion. This refinement
criterion does not itself impose the diode BC.

The progenitor reader follows the file order: open, read the header, choose
species, read complete rows, and build shell-centre radii. The full-network Ye
adjustment still happens before species reduction and SumY calculation.
Interpolation is a separate mapping step, not part of reading each row.

Both source profiles stay in RAM while the initial grid and cutout mass are
being constructed. `Init_User_AfterPoisson()` then releases the CHIMERA and
progenitor buffers and closes their source files. The Helmholtz table is
separate: it remains in memory until EOS shutdown because hydro continues to
use it during evolution.

Set `Chimera_PNSCool=1` to enable exponential cooling on a fresh import with
`OPT__EXT_ACC=1`. `Chimera_PNSCoolTime` is the cooling timescale in seconds.
At the end of each base-level step, `ApplyPNSCooling()` uses the PNS mass at
the start of the step to set the cooling rate. The next step's point-mass
gravity uses the current cutout mass minus the accumulated cooling loss.

With `OPT__RECORD_USER=1` in `Input__Parameter`, rank zero appends a row to
`Record__CutoutMass` in the output directory after initialization and after
each base-level step. The file records step, time in seconds, per-step and
cumulative net accretion, and the cutout mass before cooling. `CooledStep_g`
and `CooledSinceStart_g` give the cooling losses, and `PNSGravitatingMass_g`
gives the mass used for gravity. All mass columns are in grams.

`Chimera_BaseName` selects native input. The optional `Chimera_File` setting
selects a prepared HDF5 file instead; the current prepared format lacks SumY
and is not supported with Helmholtz. With neither snapshot setting, the
progenitor alone is mapped across the box.

## CHIMERA, bridge, progenitor, and CSM boundaries

| Region boundary | Current choice | Where it is set |
| --- | --- | --- |
| End of CHIMERA / start of bridge | `Chimera_NativeRadiusCenter[StoredNR-21]` | `Chimera_ConfigureFlashXMapping()` in `MapInitialState.cpp`. |
| End of bridge / start of the outer progenitor | `Chimera_ProgenitorRadiusCenter[425]`, progenitor row 426 | `Chimera_FlashXProgenitor` and `Chimera_ConfigureFlashXMapping()`. |
| End of the star / start of CSM | Last valid progenitor outer edge | `Chimera_ReadProgenitor()` records the surface; the mapper and `SetGridIC()` use `Chimera_ProgenitorRadiusEdge.back()`. |

`StoredNR` is the original stored CHIMERA radial count, including padding.
The bridge uses the fixed Yin reference at theta `14` and phi `59`, with
radial position `StoredNR-21-Chimera_RadialOffset`. The constants are near the
top of `MapInitialState.cpp`. Extra source neighbors may be retained to
interpolate at the cutoff, even though CHIMERA sampling stops there.

Inside the bridge, density, temperature, pressure, and specific internal
energy are interpolated between that fixed reference cell and the selected
progenitor row. Radial velocity uses the progenitor row's outer edge as its
endpoint. Transverse velocity is zero. Species, Ye, and SumY come from the
progenitor at the requested radius.

The bridge is spherical; the CHIMERA region inside it keeps its angular
structure. `MapInitialState()` selects the regions: CHIMERA through the inner
join radius, the native bridge through the outer join radius, and progenitor
beyond it. The last progenitor row is a separate boundary from the bridge
endpoint.

`Chimera_JoinStart` and `Chimera_JoinEnd` are calculated quantities saved in
output metadata. They are not runtime inputs. For prepared input, the
initializer currently uses a sharp join at the CHIMERA outer edge.

## Species reading and GAMER fields

I retain these ten isotopes:

```text
h1, he4, c12, o16, si28, ar40, co56, fe56, ni56, ni60
```

The reader sorts the selected names and adds `aux`. The field order is:

```text
X_ar40, X_c12, X_co56, X_fe56, X_h1, X_he4,
X_ni56, X_ni60, X_o16, X_si28, X_aux, Ye, SumY, Cutout
```

This needs `--passive=14` with the current `EOS_USER` setup.

### Progenitor

`Chimera_ReadProgenitor()` reads the field labels from the text header and
matches species by name. Aliases `p`, `d`, and `t` become `h1`, `h2`, and `h3`.
It reads the complete composition before reducing it to the selected fields.

For rows with explicit abundances, `Chimera_RenormalizeProgenitorYe()` applies
the Flash-X adjustment so the full composition satisfies

```text
sum(X_i)           = 1
sum(X_i * Z_i/A_i) = supplied Ye
SumY              = sum(X_i/A_i)
```

The supplied Ye is kept. SumY is calculated from the adjusted full composition.
`SmallX=1e-17` matches the Flash-X setup. The current d96 file has 897 rows
with explicit abundances and 325 inner rows without them. For those inner
rows, Ye is read from the file and SumY is taken from `1/abar`; no explicit
isotope mixture is constructed.

After this adjustment, the selected isotope fractions are copied into the
stored progenitor state. Unselected mass goes into `aux`. An isotope absent
from one source contributes zero from that source; a selected name must be
available in the snapshot or progenitor.

### Native CHIMERA

`Chimera_LoadNative()` reads `/abundance/a_nuc` and `/abundance/z_nuc` to
identify the native isotopes, then builds `Chimera_SpeciesMap` for the retained
list. `Chimera_ReadTile()` reads `/abundance/xn_c`, copies the selected species,
and collects the representative nucleus and omitted mass into `aux`.
Native SumY includes the full network and the representative nucleus. The
progenitor Ye adjustment does not modify native CHIMERA abundances.

### Storage in GAMER

`AddNewField()` registers each `X_...` field and saves the returned GAMER
field index in `Chimera_SpeciesIdx`. It also registers Ye, SumY, and Cutout.
`SetGridIC()` assigns the conserved quantities using those saved indices:

```cpp
fluid[Chimera_SpeciesIdx[v]] = Dens * State[CHIM_SPECIES_BEGIN + v];
fluid[Chimera_YeIdx]         = Dens * State[CHIM_YE];
fluid[Chimera_SumYIdx]       = Dens * State[CHIM_SUMY];
```

The `X_...` fluid fields contain species densities `rho*X_i`. Ye and SumY
are also density-weighted in the fluid array. The EOS divides them by density
to recover the composition quantities.

`aux` represents omitted material without assigning it a particular nuclear
mass or charge. Ye and SumY therefore remain independent of the reduced
species list. `Cutout` is a separate core mask. Only the species fields,
including `aux`, are registered for species normalization.

The imported `State` and GAMER's `fluid` array have different layouts.
`SetGridIC()` explicitly maps between them and converts units; it does not
copy the arrays directly.

## CSM and EOS

Set `Chimera_CSMExterior=1` to enable the CSM. For a cell beyond the last valid
progenitor outer edge, `MapInitialState()` copies the complete surface state
and applies the following scaling.

```text
rho(r) = rho_surface * (R_surface/r)^2
T(r)   = T_surface   * (R_surface/r)^2
P(r)   = P_surface   * (R_surface/r)^2
vx = vy = vz = 0
```

Species fractions, Ye, SumY, and mapped specific internal energy retain their
surface values. This follows the CSM branch in Flash-X
`CCSN_Long_Time/Simulation_initBlock.F90`. Flash-X uses velocities of `1e-100`;
GAMER uses zero.

For CSM, `SetGridIC()` always uses density and temperature for the EOS,
regardless of `Chimera_EnergyMode`. It calls `EoS_DensTemp2Pres_CPUPtr()` to
obtain pressure, then calculates internal energy from the EOS. The final
CSM energy therefore comes from density and temperature, not the copied
specific energy or the mapped pressure profile.

CSM classification uses the cell radius and the progenitor outer edge.
A cell exactly at the surface still uses stellar initialization. With CSM
disabled, sampling beyond the surface raises an error.

Inside the star, `Chimera_EnergyMode` selects:

| Value | EOS initialization |
| --- | --- |
| `1` | Density and mapped pressure. |
| `2` | Imported specific internal energy, converted to energy density. |
| `3` | Density and mapped temperature; requires Helmholtz. |

The uniform core always uses density and pressure. It is stationary, has pure
`ar40`, Ye `18/40`, and SumY `1/40`. Core membership is based on patch-center
radius, while CSM membership uses cell-center radius.

The local Helmholtz implementation is in `src/EoS/Helmholtz/` and is selected
through `EOS_USER`. `EoS_DensTemp2Pres_Helmholtz()` implements the required
conversion, registered by `EoS_SetCPUFunc_Helmholtz()`. It reads
`helm_table_extHelm.dat` from the run directory. The supported ranges are
`10 <= T <= 1e11` K and `1e-18 <= rho*Ye <= 1e9` g/cm^3.
`Chimera_UseTempGuess` controls use of the mapped temperature as the starting
guess for Helmholtz pressure inversion.

The EOS helpers keep pressure inversion separate from temperature input.
`GetInternalEnergyFromPressure()` passes density and pressure in code units,
conservative composition fields, and an optional temperature guess in Kelvin.
The guess only starts the Helmholtz iteration; the solver still matches the
specified pressure. The core has no mapped temperature guess. For CSM and
stellar temperature mode, `GetInternalEnergyFromTemperature()` first evaluates
pressure from `(rho,T)` and then recovers internal energy. The selected stellar
energy mode does not override the CSM temperature policy.

## Units and energy

Source states and mapping radii stay in cgs. `SetGridIC()` converts them to
GAMER units using the factors initialized in `src/Init/Init_Unit.cpp`.

| Factor | Quantity | Relation |
| --- | --- | --- |
| `UNIT_L` | Length, cm | Input scale. |
| `UNIT_M` | Mass, g | Input scale. |
| `UNIT_T` | Time, s | Input scale. |
| `UNIT_V` | Velocity, cm/s | `UNIT_L/UNIT_T`. |
| `UNIT_D` | Density, g/cm^3 | `UNIT_M/UNIT_L^3`. |
| `UNIT_E` | Energy, erg | `UNIT_M*UNIT_V^2`. |
| `UNIT_P` | Pressure or energy density, erg/cm^3 | `UNIT_D*UNIT_V^2`. |

Temperature passed to Helmholtz is in kelvin. In imported-energy mode,
`rho_cgs * specific_energy / UNIT_P` gives internal energy density in code
units. `Hydro_ConEint2Etot()` then adds kinetic energy before assigning
`fluid[ENGY]`. The CHIMERA energy-reference correction is handled separately
by `Chimera_ConvertSpecificEnergy()`.

## Functions in each file

### ReadChimera.cpp

| Function | Purpose |
| --- | --- |
| `Chimera_GetSourceReadCount()` | Number of source-tile reads since the last reset. |
| `Chimera_Require()` | Report invalid input through GAMER's error handler. |
| `Chimera_GetDatasetShape()` | Read HDF5 dataset dimensions. |
| `Chimera_ReadDataset()` | Read numeric metadata and check dimensions and finite values. |
| `Chimera_CheckAxis()` | Check that source coordinates increase strictly. |
| `Chimera_GetElementNames()` | Element symbols used to identify isotopes. |
| `Chimera_GetIsotopeName()` | Form an isotope name from its mass and charge. |
| `Chimera_GetNativePrefix()` | Resolve the snapshot prefix. |
| `Chimera_CompleteMassFractions()` | Add missing mass to aux and normalize fractions. |
| `Chimera_GetFileName()` | Form a numbered Yin/Yang filename. |
| `Chimera_ReadTile()` | Read native hydro and abundance slabs, reduce species, and convert energy. |
| `Chimera_FreeSource()` | Close files and release source and mapping storage. |
| `Chimera_LoadPrepared()` | Load prepared-file metadata and keep the state dataset open for preload. |
| `Chimera_LoadNative()` | Load native metadata, the progenitor, and species correspondence. |
| `Chimera_ReadStateTile()` | Read a retained-state tile from the selected input format. |

### ReadProgenitor.cpp

| Function | Purpose |
| --- | --- |
| `Chimera_CanonicalSpeciesName()` | Clean isotope names and expand p/d/t aliases. |
| `Chimera_IsSpeciesName()` | Distinguish isotope labels from other columns. |
| `Chimera_GetProgenitorSpecies()` | Resolve the full isotope list and its mass and charge numbers. |
| `Chimera_RenormalizeProgenitorYe()` | Adjust the full composition to the supplied Ye and normalize its mass. |
| `Chimera_ReadProgenitorHeader()` | Read variable labels and locate primitive columns. |
| `Chimera_SelectProgenitorSpecies()` | Choose the retained isotope list. |
| `Chimera_ReadProgenitorRow()` | Read one complete row and check its values and radius. |
| `Chimera_SetProgenitorState()` | Apply Ye adjustment, calculate SumY and retain the selected fields. |
| `Chimera_ReadProgenitor()` | Open the file, call the reading helpers, store rows and build shell centres. |
| `Chimera_LoadProgenitor()` | Load a radial-only model after clearing the previous source. |

### MapInitialState.cpp

| Function | Purpose |
| --- | --- |
| `Chimera_FindBracket()` | Find interpolation neighbors and weights. |
| `Chimera_ClampCos()` | Keep inverse-cosine arguments within their valid range. |
| `Chimera_GetCell()` | Access one resident CHIMERA cell. |
| `Chimera_NormalizeMassFractions()` | Normalize interpolated species and aux. |
| `Chimera_SampleChimera()` | Choose Yin/Yang ownership, interpolate the snapshot, and rotate velocity. |
| `Chimera_SampleProgenitor()` | Interpolate the radial profile inside the stellar surface. |
| `Chimera_ConfigureFlashXMapping()` | Set bridge endpoints and retain the required CHIMERA cells. |
| `Chimera_PrepareFlashXBridge()` | Cache the fixed Yin reference state. |
| `MapInitialState()` | Calculate the position, assign the core or select the source region, apply its interpolation/scaling, and check the resulting state. |
| `Chimera_SourceSizeBytes()` | Calculate reduced-source storage per MPI rank. |
| `Chimera_SourceIsResident()` | Check whether source sampling can use resident data. |
| `Chimera_PreloadSource()` | Read reduced slabs and broadcast them in MPI runs. |
| `Chimera_FreeMappingData()` | Release resident states and reset the bridge cache. |

### Convert_Chimera.cpp

| Function | Purpose |
| --- | --- |
| `Chimera_ConvertSpecificEnergy()` | Apply the Flash-X binding-energy and rest-mass reference correction. |
| `Chimera_Spherical2Cartesian()` | Rotate spherical velocity, including the Yang transformation. |
| `Chimera_Radial2Cartesian()` | Convert a radial speed into Cartesian components. |

### Init_TestProb_Hydro_ChimeraImport.cpp

| Function | Purpose |
| --- | --- |
| `Validate()` | Check supported build and runtime settings. |
| `LoadInputTestProb()` | Register input parameters and save parameter metadata. |
| `SetParameter()` | Load inputs, configure the bridge and core, and preload the source. |
| `AddNewField()` | Register species, Ye, SumY, and Cutout fields. |
| `Flag_CutoutBoundary()` | Mark cells around the cutout interface for refinement. |
| `SetConservedFields()` | Convert cgs primitives to code-unit fields, including the signed cutout flag. |
| `GetInternalEnergyFromPressure()` | Invert the EOS at fixed density, pressure and composition, optionally seeding Helmholtz with temperature. |
| `GetInternalEnergyFromTemperature()` | Use mapped density and temperature to obtain pressure and internal energy. |
| `GetInternalEnergy()` | Select the core, stellar energy mode or CSM temperature policy. |
| `SetGridIC()` | Call mapping, field assignment and energy conversion for one cell/subcell. |
| `Init_User_AfterPoisson()` | Report timings, then release all imported source buffers and close source files. |
| `End_ChimeraImport()` | Final source cleanup. |
| `Output_HDF5_UserPara()` | Save physical source times and excised mass. |
| `Init_CutoutMass()` | Integrate original source mass over cutout cells on leaf patches, calling `MapInitialState()` with core replacement disabled (`CoreRadius=0`). |
| `UpdateCutoutGravityParameters()` | Update the center, central mass factor, and softening for external gravity. |
| `InitializeCutoutAcceleration()` | Select GAMER's point-mass acceleration routines. |
| `Init_TestProb_Hydro_ChimeraImport()` | Register the problem's initialization, output, EOS, and gravity callbacks. |
