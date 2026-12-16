# Diffusion Verification (`diffusionDeposition`)

This tutorial reproduces the one-dimensional spatially varying Stokes--Einstein
diffusivity verification benchmark of Section 3.3 (Table 7) of the accompanying
manuscript.

## Setup
- Domain: $200\,\mu\text{m}$ slab discretized with $32 \times 4$ cells (refinable to $64$ and $128$ cells in `system/blockMeshDict`).
- Temperature field: linear profile $T(x) = 300 + 300(x/L)\,\text{K}$, giving a linearly varying Stokes--Einstein diffusivity $D(x) \propto T(x)$ with fixed `StokesEinsteinDiameter = 3e-11` m.
- Boundary conditions: $M_0(0) = 2.0 \times 10^6\ \text{m}^{-3}$, $M_0(L) = 1.0 \times 10^6\ \text{m}^{-3}$, impermeable lateral walls.
- Analytical steady-state solution:
  $$M_0(x) = 2.0 \times 10^6 - 1.0 \times 10^6 \frac{\ln(1 + x/L)}{\ln 2}.$$

## Run
```sh
./Allrun
```
`Allrun` generates the mesh, constructs the linear temperature field, advances `icoAerosolTransportFoam` to $t = 0.05\text{ s}$, and runs `verify.py` to report the mean and maximum absolute errors against the analytical solution (expected mean error $\approx 127.0\ \text{m}^{-3}$, normalized error $0.0127\%$).
