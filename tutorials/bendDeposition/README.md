# Deposition in a 90-degree circular bend

This tutorial computes particle deposition in a 90-degree circular bend and compares
the predicted efficiency with the measurements of Pui et al. (1987), the numerical
results of Pilou et al. (2011) and an AeroSolved sectional reference.

## Configuration

- Tube inner diameter: 10.0 mm (pipe radius 5.0 mm)
- Curvature ratio: 5.7
- Centreline bend radius: 28.5 mm
- Straight inlet section: 10.0 mm before the bend; 20.0 mm outlet downstream
- Production mesh: 28,800 hexahedral cells (30,476 points, 87,984 faces)
- Inlet velocity profile: uniform over the inlet section unless changed in `0/U`
- Particle phase: monodisperse, one quadrature node per run
- Slip closures: algebraic and drift-velocity transport
- Reference data: `referenceData/Pui.txt`, `referenceData/Pilou.txt`,
  `referenceData/ChengAndWang.txt`, `referenceData/AeroSolved_bentPipe.txt`

The Stokes number in `sweep.py` and `plot.py` follows the AeroSolved reference
convention, `St = rho_p d^2 U / (18 mu R)`, with `R = 5 mm` and
`mu = 1e-5 Pa s`. This is the convention used to place the literature data on
the same axis; it is not recomputed from the carrier `nu` in
`constant/transportProperties`.

The mesh is first generated as a straight pipe by `blockMesh` and then bent by the
`bendPipe` utility installed by the top-level `Allwmake`.

## Running

```sh
source /path/to/OpenFOAM-v2412/etc/bashrc
./Allrun
```

The initial moments are generated from `system/momentGenerationDict`. To sweep the
Stokes number, edit the particle diameter and velocity in that dictionary or use
`sweep.py`, which writes the collected efficiencies to a CSV file.

## Output

- `log.*`: mesh generation and solver logs;
- time directories: velocity, pressure and moment fields;
- `sweep.csv` when `sweep.py` is used;
- `bend_deposition_efficiency.pdf`/`.png` when `plot.py` is used.

The production mesh can be refined through the block counts in
`system/blockMeshDict`. The low-Stokes-number branch remains mesh-sensitive and is
reported as indicative rather than as a quantitative validation; the high-Stokes-number
branch is better behaved. See `../../VALIDATION.md` for the scope of the claim.

## Clean

```sh
./Allclean
```
