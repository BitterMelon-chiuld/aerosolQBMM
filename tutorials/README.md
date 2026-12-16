# Tutorials

| Directory | Solver | What it exercises |
| --- | --- | --- |
| `aspirationProbe` | `icoAerosolTransportFoam` | Dilute aerosol slip, drag correction and aspiration efficiency |
| `uniformCoagulation` | `pbeAerosolFoam` | Zero-dimensional Brownian coagulation, moment convergence and analytical checks |
| `diffusionDeposition` | `icoAerosolTransportFoam` | Conservative Stokes--Einstein diffusion with spatially varying diffusivity |
| `bendDeposition` | `icoAerosolTransportFoam` | Inertial and wall deposition in a 90-degree bend |
| `laminarFlowTube` | `reactingAerosolTransportFoam` | Coupled vapor transport, nucleation (classical/SCC), growth and wall condensation |

Each directory is an independent OpenFOAM case with its own `README.md`, `Allrun` and
`Allclean`. Source the OpenFOAM v2412 environment and run a tutorial from its directory:

```sh
source /path/to/OpenFOAM-v2412/etc/bashrc
cd tutorials/uniformCoagulation
./Allrun
```

The complete verification boundaries are given in `../VALIDATION.md`.
