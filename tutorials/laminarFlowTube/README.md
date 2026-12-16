# Nucleation and growth in a laminar flow tube

This tutorial reproduces the dibutyl phthalate (DBP) laminar-flow-diffusion-chamber
configuration used for comparison with the measurements of Nguyen et al. (1987). It
exercises coupled vapour transport, self-consistent nucleation, condensational growth
and wall condensation.

## Configuration

- Tube inner diameter: 10 mm; length: 750 mm
- Heated section: first 100 mm at the saturator temperature
- Cooled section: remaining 650 mm at 294.55 K
- Production mesh: 1024 axial by 32 radial cells (32,768 cells)
- Solver: `reactingAerosolTransportFoam`
- Nucleation model: `sccBeckerDoring`
- Moments: six transported moments, three quadrature nodes
- Brownian diffusion, coagulation and wall deposition: disabled
- Default decomposition: 16 axial subdomains

The wall temperature and DBP mass fraction are imposed face by face in
`system/setFieldsDict`, because the mesh has one wall patch for the heated and cooled
sections.

## Running

```sh
source /path/to/OpenFOAM-v2412/etc/bashrc
./Allrun
```

The default run advances to 10 s and requires a machine with at least 16 MPI ranks.
For a smaller machine, reduce `numberOfSubdomains` and `simpleCoeffs.n` in
`system/decomposeParDict`. The run can also be executed serially by replacing
`runParallel $(getApplication)` with `runApplication $(getApplication)` in `Allrun`.

## Output

- `log.blockMesh`, `log.setFields`, `log.decomposePar`, `log.reactingAerosolTransportFoam`;
- reconstructed time directories after `reconstructPar`;
- probe histories in `postProcessing/probes`;
- flux diagnostics in `postProcessing/inletNumberFlux` and `postProcessing/outletNumberFlux`;
- `expData.csv`: digitised experimental outlet data used by the article figures.

Matched-model mesh convergence for the SCC prediction is not claimed by this tutorial.
The production mesh and the earlier refinement study use different nucleation
implementations, so the latter cannot be used as a convergence test for the SCC model.

## Clean

```sh
./Allclean
```
