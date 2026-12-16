# Changelog

## 1.0.0 — 2026-12-14

Initial open-source release prepared for submission as a Computer Programs in Physics
(CPiP) article to *Computer Physics Communications*.

- pruned unused/unverified experimental submodels (`electricChargingModels`,
  `selfChargingModels`, `depositionModels`, `aerosolWallModels`, and unused nucleation/growth
  variants) so that every shipped aerosol submodel corresponds directly to the manuscript;
- synchronized conservative variable-diffusivity Stokes--Einstein face-flux discretization
  and the `StokesEinsteinDiameter` option in `aerosolTransportUnivariateAdvection`;
- added explicit `fixedSize` guard in `aerosolPopulationBalance`;
- added the fifth self-contained tutorial `tutorials/diffusionDeposition` reproducing the
  1-D spatially varying diffusivity analytical verification benchmark;
- renamed project libraries with the `libaerosolQBMM*` prefix, removed unused `libmixing`,
  and linked `libfieldFunctionObjects` explicitly to avoid OpenFOAM v2412 OpenQBMM symbol
  collisions and ensure clean MPI exit status zero;
- added `scripts/check-install.sh`, `scripts/package-release.sh`, `CITATION.cff`,
  `.zenodo.json`, `DEPENDENCIES.md`, `NOTICE.md`, `VALIDATION.md` and `SUBMISSION_CHECKLIST.md`.
