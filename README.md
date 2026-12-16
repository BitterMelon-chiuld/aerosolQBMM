# aerosolQBMM

**Version 1.0.0 — Computer Physics Communications (CPiP) source archive**

`aerosolQBMM` is a quadrature-based moment framework for coupled aerosol dynamics and
transport in OpenFOAM. It couples incompressible or compressible carrier flow, energy and
vapor transport with size-distribution moments closed by Gaussian quadrature. The
implemented model components include homogeneous nucleation (classical Becker--Döring,
self-consistent correction and equilibrium-cluster reference), condensational growth,
Brownian coagulation, size-dependent slip (algebraic and drift-velocity closures),
Schiller--Naumann drag correction, thermophoresis, Stokes--Einstein Brownian diffusion,
flux-consistent wall deposition and cell-wise mass-consistent vapor--moment coupling.

The framework is described in the accompanying manuscript *aerosolQBMM: A quadrature-based
moment framework for coupled aerosol dynamics and transport in OpenFOAM*.

## Scope and status

This archive contains the complete source code needed to rebuild the libraries, solvers,
utilities and five verification/validation tutorials without a pre-existing user
installation of OpenQBMM. It contains no compiled libraries, object files or
machine-specific paths. All submodels not exercised by the accompanying manuscript have
been omitted so that every shipped aerosol submodel corresponds to the documented
formulation.

## Requirements

- OpenFOAM v2412 from openfoam.com (`WM_PROJECT_VERSION=2412`)
- A C++17 compiler supported by that OpenFOAM release (reference: GCC/G++ 13.3.0)
- MPI for parallel tutorials (reference: Open MPI 4.1.6)
- Python 3 with `numpy`, `scipy` and `matplotlib` for sweep, verification and plotting scripts

See `DEPENDENCIES.md` for the exact OpenFOAM modules and reference build environment.

OpenFOAM v2412 ships OpenQBMM-derived libraries with generic names such as
`libmomentSets.so` and `libpopulationBalance.so`. To prevent accidental runtime symbol
collisions, `aerosolQBMM` installs uniquely prefixed libraries named `libaerosolQBMM*.so`
and links exclusively against that prefix. It also avoids linking OpenFOAM's `libmixing.so`
and explicitly links `libfieldFunctionObjects` in both transport solvers to ensure clean
MPI teardown with exit status zero.

## Build and install

```sh
source /path/to/OpenFOAM-v2412/etc/bashrc
./Allwclean
./Allwmake -j 16
scripts/check-install.sh
```

Libraries install into `$FOAM_USER_LIBBIN` and executables into `$FOAM_USER_APPBIN`
(or into custom `FOAM_MODULE_LIBBIN` / `FOAM_MODULE_APPBIN` prefixes for isolated builds):

```sh
export FOAM_MODULE_LIBBIN=/tmp/aqbmm-install/lib
export FOAM_MODULE_APPBIN=/tmp/aqbmm-install/bin
export PATH="$FOAM_MODULE_APPBIN:$PATH"
export LD_LIBRARY_PATH="$FOAM_MODULE_LIBBIN:$LD_LIBRARY_PATH"
mkdir -p "$FOAM_MODULE_LIBBIN" "$FOAM_MODULE_APPBIN"
./Allwclean
./Allwmake -j 16
scripts/check-install.sh
```

## Installed libraries

| Library | Purpose |
| --- | --- |
| `libaerosolQBMMVandermonde.so` | Vandermonde / moment-inversion linear algebra |
| `libaerosolQBMMMomentSets.so` | Univariate and multivariate moment sets |
| `libaerosolQBMMMomentInversion.so` | Quadrature moment inversion |
| `libaerosolQBMMQuadratureNode.so` | Quadrature node and field-node data |
| `libaerosolQBMMFieldMomentInversion.so` | Cell-wise moment inversion and reconstruction |
| `libaerosolQBMMQuadratureApproximation.so` | Quadrature representation of the size distribution |
| `libaerosolQBMMMomentAdvection.so` | Base moment advection |
| `libaerosolQBMMPDFTransportModel.so` | PDF / moment transport interfaces |
| `libaerosolQBMMPopulationBalance.so` | Population-balance kernels and base submodels |
| `libaerosolQBMMPopulationBalanceAerosol.so` | Aerosol PBE, nucleation, growth and size-dependent transport |
| `libaerosolQBMMMomentGenerationModels.so` | Initial moment-field generation |

## Executables

- `pbeAerosolFoam` — zero-dimensional population-balance solver;
- `icoAerosolTransportFoam` — incompressible aerosol transport solver;
- `reactingAerosolTransportFoam` — compressible flow solver with energy, vapor and aerosol transport;
- `generateMoments` — initial moment-field generator;
- `computeMoments` — moment post-processing utility;
- `reconstructPointDistribution` — point-distribution reconstruction utility;
- `bendPipe` — mesh-bending utility used by the bend tutorial.

## Tutorials

Each tutorial is a self-contained OpenFOAM case with `Allrun`, `Allclean` and `README.md`.

| Tutorial | Physics | Command | Typical runtime |
| --- | --- | --- | --- |
| `tutorials/aspirationProbe` | Slip velocity, drag correction and aspiration efficiency | `cd tutorials/aspirationProbe && ./Allrun` | ~10 min (10 parallel 1-core jobs) |
| `tutorials/uniformCoagulation` | Zero-dimensional Brownian coagulation and analytical checks | `cd tutorials/uniformCoagulation && ./Allrun` | < 1 min |
| `tutorials/diffusionDeposition` | Conservative variable-diffusivity Stokes--Einstein diffusion | `cd tutorials/diffusionDeposition && ./Allrun` | ~2 s |
| `tutorials/bendDeposition` | Inertial and wall deposition in a 90-degree bend | `cd tutorials/bendDeposition && ./Allrun` | a few minutes |
| `tutorials/laminarFlowTube` | Coupled nucleation (SCC), growth, vapor transport and wall condensation | `cd tutorials/laminarFlowTube && ./Allrun` | longest case; 16 MPI ranks default |

## Verification and limitations

See `VALIDATION.md` for the full scope and limits of each benchmark. In summary, the
present implementation assumes a dilute aerosol with one-way momentum and energy coupling
(no latent-heat feedback) in laminar flow. Low- and intermediate-Stokes-number bend
predictions remain mesh-sensitive and are reported as indicative, and time-step
independence is not separately demonstrated.

## Repository layout

```text
src/                  OpenQBMM-derived quadrature and moment libraries
aerosolModels/        aerosol PBE, nucleation, growth and transport submodels
applications/         solvers and utilities
tutorials/            five self-contained verification and validation cases
scripts/              installation and source-release packaging checks
```

## Release packaging

```sh
scripts/package-release.sh
```

Generates `../dist/aerosolQBMM-v1.0.0-source.tar.gz` and `../dist/SHA256SUMS` after
verifying required files and rejecting compiled objects, generated meshes or run outputs.

## License, provenance and citation

Distributed under the GNU General Public License v3.0 (`GPL-3.0-only`); see `LICENSE`
and `NOTICE.md`. Citation metadata are provided in `CITATION.cff`.

Authors: Sirun Qiu, Yijian He, Lian-Ping Wang (corresponding author,
`wanglp@sustech.edu.cn`) and Bo Kong (corresponding author,
`bo.kong@gtiit.edu.cn`).
