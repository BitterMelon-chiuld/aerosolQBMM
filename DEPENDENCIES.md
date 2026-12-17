# aerosolQBMM dependencies and build inventory

Inventory date: 2026-11-25. Release version: 1.0.1.

This file records the dependencies of the distributable `aerosolQBMM` tree. It is based
on the `Make/files` and `Make/options` files, a clean build from this archive, and the
dynamic dependency closure of the installed executables.

## 1. Reference build environment

| Component | Value |
| --- | --- |
| CFD framework | OpenFOAM v2412 (openfoam.com) |
| OpenFOAM build | `_b8cf4d35-20260127`, `patch=260127`, `OPENFOAM=2412` |
| OpenFOAM prefix | `$WM_PROJECT_DIR` |
| Platform | `linux64GccDPInt32Opt` |
| Compiler | GCC/G++ 13.3.0 (Ubuntu 24.04) |
| MPI | Open MPI 4.1.6, `WM_MPLIB=SYSTEMOPENMPI`, `FOAM_MPI=sys-openmpi` |
| C++ standard library | GNU libstdc++ |
| C library | glibc 2.39 |
| Build tool | GNU Make 4.3 plus OpenFOAM `wmake` |
| Install prefix | `$FOAM_MODULE_LIBBIN` and `$FOAM_MODULE_APPBIN` (default: `$FOAM_USER_LIBBIN` and `$FOAM_USER_APPBIN`) |

OpenFOAM v2412 is required. Do not mix v2406 and v2412 headers, libraries or build
artefacts.

## 2. Libraries built from this archive

| Library | Source directory | Purpose |
| --- | --- | --- |
| `libaerosolQBMMVandermonde.so` | `src/Vandermonde` | Vandermonde/moment inversion linear algebra |
| `libaerosolQBMMMomentSets.so` | `src/quadratureMethods/momentSets` | Univariate and multivariate moment sets |
| `libaerosolQBMMMomentInversion.so` | `src/quadratureMethods/momentInversion` | Gauss, Gauss--Lobatto, Gauss--Radau, hyperbolic, extended and multivariate inversion |
| `libaerosolQBMMQuadratureNode.so` | `src/quadratureMethods/quadratureNode` | Quadrature node and field-node data |
| `libaerosolQBMMFieldMomentInversion.so` | `src/quadratureMethods/fieldMomentInversion` | Cell-wise moment inversion and reconstruction |
| `libaerosolQBMMQuadratureApproximation.so` | `src/quadratureMethods/quadratureApproximations` | Quadrature representation of the distribution |
| `libaerosolQBMMMomentAdvection.so` | `src/quadratureMethods/momentAdvection` | Moment advection, including size-dependent slip transport |
| `libaerosolQBMMPDFTransportModel.so` | `src/quadratureMethods/PDFTransportModels` | PDF/moment transport interfaces |
| `libaerosolQBMMPopulationBalance.so` | `src/quadratureMethods/populationBalanceModels` | Population-balance kernels and submodels |
| `libaerosolQBMMPopulationBalanceAerosol.so` | `aerosolModels` | Aerosol population balance, nucleation, growth, deposition, wall and charging models |
| `libaerosolQBMMMomentGenerationModels.so` | `applications/utilities/generateMoments/momentGenerationModels` | Initial moment-field generation for tutorials |

`src/mappedList`, `src/mappedPtrList` and `src/quadratureMethods/moments` are header-only
components and do not produce separate shared libraries.

The electrostatic/ion-transport implementation is compiled directly into
`libaerosolQBMMPopulationBalanceAerosol.so`; no external
`libelectrostaticIonTransportModel.so` is required.

### Why the `aerosolQBMM` library prefix is mandatory

OpenFOAM v2412 itself installs OpenQBMM-derived libraries named `libvandermonde.so`,
`libmomentSets.so`, `libpopulationBalance.so` and so on. The project therefore uses
`libaerosolQBMM*.so` names throughout `Make/files` and `Make/options`. This prevents the
linker from silently resolving project symbols against the OpenFOAM-bundled libraries.

## 3. Executables and their role

| Executable | Role | Tutorial use |
| --- | --- | --- |
| `pbeAerosolFoam` | Zero-dimensional population-balance solver with a single-cell mesh | `uniformCoagulation` |
| `icoAerosolTransportFoam` | Incompressible carrier flow with aerosol moment transport | `aspirationProbe`, `bendDeposition` |
| `reactingAerosolTransportFoam` | Compressible flow with energy, vapour and aerosol transport | `laminarFlowTube` |
| `generateMoments` | Generates initial moment fields from a prescribed distribution | `bendDeposition` |
| `computeMoments` | Computes moments from reconstructed fields | Post-processing |
| `reconstructPointDistribution` | Reconstructs a point distribution from moments | `uniformCoagulation`, post-processing |
| `bendPipe` | Bends the straight tutorial mesh into a 90-degree bend | `bendDeposition` |

`generateMoments` and `momentGenerationModels` are built from this archive. Their
`Make/options` use `$(FOAM_MODULE_LIBBIN)` and contain no hard-coded user path.

## 4. Direct OpenFOAM dependencies

The following OpenFOAM modules are named in the `Make/options` files. `libOpenFOAM` and
`libPstream` are linked implicitly by the OpenFOAM build system.

| Group | Libraries |
| --- | --- |
| Core and parallel | `libOpenFOAM`, `libPstream` |
| Mesh, fields and numerics | `libfiniteVolume`, `libmeshTools`, `libfvOptions`, `libsampling`, `libfieldFunctionObjects` |
| Transport and thermodynamics | `libincompressibleTransportModels`, `libcompressibleTransportModels`, `libfluidThermophysicalModels`, `libspecie`, `libthermophysicalProperties`, `libthermoTools`, `libSLGThermo`, `libsaturationModel`, `libreactionThermophysicalModels` |
| Turbulence | `libturbulenceModels`, `libincompressibleTurbulenceModels`, `libcompressibleTurbulenceModels`, `libphaseCompressibleTurbulenceModels` |
| Multiphase | `libcompressibleTwoPhaseSystem` |
| Radiation | `libradiationModels` |

`libmixing` is deliberately not linked. OpenFOAM v2412's `libmixing` depends on the
generic OpenQBMM libraries (`libmomentSets.so`, `libmomentAdvection.so`, and related
names), which would load a second implementation alongside the prefixed
`libaerosolQBMM*.so` libraries. The environment-mixing interfaces used by this project are
compiled directly into `libaerosolQBMMPopulationBalance.so`.

The two transport solvers link `libfieldFunctionObjects` explicitly. They use
`surfaceFieldValue` and related function objects, and an explicit link keeps the library
loaded until the solver's object registry is destroyed. Relying on a run-time load alone
can unload `libreactingMultiphaseSystem` first and trigger a shutdown-time double-free.

The runtime closure also contains OpenFOAM's `libODE`, `libfileFormats`, `libsurfMesh`,
`libsolidThermo`, `libsolidSpecie`, `liboverset`, `liblagrangian`,
`libincompressibleMultiphaseSystems`, `libdecompositionMethods`, `libdynamicMesh`,
`libdynamicFvMesh`, `libblockMesh`, `libextrudeModel`, `libinterfaceProperties`,
`libchemistryModel`, `libcombustionModels`, `libtwoPhaseMixture`,
`libtwoPhaseProperties`, and `libgeometricVoF`. These are transitive dependencies of the
listed modules, not separate compile flags in `aerosolQBMM`.

System libraries in the runtime closure include `libstdc++`, `libm`, `libgcc_s`, `libc`,
`libz`, `libmpi`, `libopen-rte`, `libopen-pal`, `libhwloc`, `libevent_core`,
`libevent_pthreads`, `libudev`, and `libcap`.

No explicit Eigen, BLAS, LAPACK, FFTW, HDF5, NetCDF, pybind11 or Python link dependency
is used.

## 5. Python and post-processing

Python is not required to run the C++ solvers. It is used for the tutorial sweeps,
comparison scripts and article figures.

| Package/tool | Reference version | Use |
| --- | --- | --- |
| Python | 3.12.3 | Sweep and plotting scripts |
| NumPy | 1.26.4 | Numerical data handling |
| Matplotlib | 3.6.3 | Figures |
| SciPy | 1.11.4 | Interpolation and special functions in selected scripts |
| Pillow | 10.2.0 | Raster image handling |
| ParaView | 5.11.2 | Optional field visualisation |
| Gnuplot | 6.0 | Optional plotting |

The shipped tutorial scripts use NumPy, Matplotlib, SciPy and the Python standard library.
They do not require VTK or `classy_blocks`. The provided `blockMeshDict` files are the
reproducible mesh-generation path.

## 6. Third-party software and reference data

AeroSolved is used only as an independent cross-solver reference for the aspiration, bend
and coagulation tutorials. It is not linked into `aerosolQBMM`. Reference tables are
included as data, and `tutorials/bendDeposition/bendPipe` contains a GPL-licensed utility
derived from AeroSolved.

OpenQBMM is represented by the vendored core under `src/` and `aerosolModels/`. A separate
OpenQBMM installation is not required. See `NOTICE.md` for provenance and licensing.

## 7. Packaging status

Resolved in this archive:

- the electrostatic/ion-transport source is part of the tree and no longer requires an
  external precompiled library;
- the machine-specific `-L/home/bokong/...` path has been removed from `generateMoments`;
- stale `libaerosolModels.so` and `libaerosolThermophysicalModels.so` artefacts are not
  part of the source archive;
- project libraries use unique names that do not collide with OpenFOAM v2412 libraries;
- the project does not link `libmixing.so`, eliminating the transitive load of OpenFOAM's
  generic OpenQBMM-derived libraries;
- both transport solvers link `libfieldFunctionObjects` explicitly, avoiding a
  shutdown-time object-registry failure;
- a clean-tree build reaches all libraries and executables with `Allwmake`;
- version, citation, changelog, provenance, submission-checklist and installation-check
  metadata are included;
- `scripts/package-release.sh` produces a source-only archive and SHA-256 checksum with a
  built-in check for compiled artefacts and machine-specific paths.

External release actions still required after the paper is accepted:

- make the public repository accessible and record the final release tag/commit;
- deposit the exact source archive on Zenodo and obtain its DOI;
- insert the repository URL, DOI and version into the manuscript and submission metadata;
- re-download the archived archive on a clean machine and repeat the build check.

## 8. Verification commands

```sh
source /path/to/OpenFOAM-v2412/etc/bashrc
cd /path/to/aerosolQBMM
./Allwclean
./Allwmake
scripts/check-install.sh
```

A manual runtime-closure check is:

```sh
ldd "$(command -v icoAerosolTransportFoam)"
readelf -d "$FOAM_USER_LIBBIN/libaerosolQBMMPopulationBalanceAerosol.so" | grep NEEDED
ldd "$FOAM_USER_LIBBIN/libaerosolQBMMPopulationBalanceAerosol.so" \
    | grep -E 'lib(momentSets|momentInversion|quadratureApproximation|momentAdvection|PDFTransportModel|vandermonde)\.so'
```

The final `grep` should print nothing.

For a clean-build test without touching the user installation, override the install
directories before calling `Allwmake`:

```sh
export FOAM_USER_LIBBIN=/tmp/aqbmm-install/lib
export FOAM_USER_APPBIN=/tmp/aqbmm-install/bin
mkdir -p "$FOAM_USER_LIBBIN" "$FOAM_USER_APPBIN"
./Allwclean
./Allwmake
```
