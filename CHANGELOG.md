# Changelog

## 1.0.2 — 2026-12-18

Fresh release under a new Zenodo DOI after the repository and metadata migration.

- Updated the GitHub repository URL to `https://github.com/ShirunQiu/aerosolQBMM`.
- Kept the software authors as Sirun Qiu, Yijian He and Bo Kong.
- Rebuilt the source archive and citation metadata with the new Zenodo DOI.
- Corrected the Zenodo version DOI to `10.5281/zenodo.25338926` after the initial reservation became invalid.
- No source-code or numerical-result changes.

## 1.0.1 — 2026-12-18

Metadata-only release.

- Updated the repository URL after the GitHub account rename to `ShirunQiu`.
- Updated the software author metadata to Sirun Qiu, Yijian He and Bo Kong.
- Synchronized `CITATION.cff`, `.zenodo.json` and README with the Zenodo v1.0.1 DOI.
- Corrected the tutorial count in `SUBMISSION_CHECKLIST.md` from four to five.
- No source-code or numerical-result changes.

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
