# CPC software-article submission checklist

This checklist is for the `aerosolQBMM` software article submitted to *Computer
Physics Communications*. It records what is present in the source archive and what still
requires an external action. It does not replace the current CPC author guide or the
manuscript's Program Summary.

## Source and licence

- [x] Complete source tree for libraries, solvers, utilities and tutorials.
- [x] No compiled `.o`/`.so` files, generated meshes, run directories or machine-specific
  build paths in the release archive.
- [x] Build entry points: `Allwmake` and `Allwclean`.
- [x] Installation check: `scripts/check-install.sh`.
- [x] Source-only packaging and checksum generation: `scripts/package-release.sh`.
- [x] GPL-3.0-only distribution licence in `LICENSE`.
- [x] Provenance and third-party notices in `NOTICE.md`.
- [x] Citation metadata in `CITATION.cff`; Zenodo metadata in `.zenodo.json`.
- [x] Public repository URL assigned and checked.
- [x] Final release tag or commit hash assigned.
- [x] Exact source archive deposited on Zenodo and DOI obtained.

## Build and dependencies

- [x] Reference OpenFOAM version and build identifier recorded in `DEPENDENCIES.md`.
- [x] Compiler, MPI, platform, Python and optional visualisation dependencies listed.
- [x] Runtime-library closure separated from direct compile-time dependencies.
- [x] Unique `libaerosolQBMM*.so` names documented to prevent collision with OpenFOAM's
  bundled OpenQBMM-derived libraries.
- [x] Explicit `libfieldFunctionObjects` linkage documented for both transport solvers.
- [x] Clean out-of-tree build procedure documented.

## Tutorials and verification

- [x] Five self-contained OpenFOAM tutorials with input files, `Allrun` and `Allclean`.
- [x] Zero-dimensional coagulation check against an analytical constant-kernel solution.
- [x] Aspiration-probe comparison with the Belyaev--Levin correlation and AeroSolved.
- [x] Bend-deposition comparison with Pui et al., Pilou et al. and AeroSolved.
- [x] Laminar-flow-tube comparison with Nguyen et al.
- [x] Verification boundaries and non-claims stated in `VALIDATION.md`.
- [x] Tutorial smoke tests recorded in the release validation log.

## Manuscript and CPC metadata

- [ ] Program title, version and CPC Library identifier inserted in the Program Summary.
- [ ] Repository URL, release tag and Zenodo DOI inserted in the manuscript.
- [ ] Licence wording in the manuscript agrees with `LICENSE`.
- [ ] Hardware, compiler, OpenFOAM build and timing conditions agree with
  `DEPENDENCIES.md`.
- [ ] Program Summary states the dilute one-way coupling and validation limitations.
- [ ] All figures in the manuscript identify the script, case and input data that
  reproduce them.
- [ ] CRediT author contributions, funding information and generative-AI disclosure
  checked against the journal's current policy.
- [ ] Final PDF, source archive and `SHA256SUMS` uploaded as the same release candidate.

## Final release test

```sh
source /path/to/OpenFOAM-v2412/etc/bashrc
cd /path/to/aerosolQBMM
./Allwclean
./Allwmake -j 16
scripts/check-install.sh
scripts/package-release.sh
```

The final command checks required members, rejects compiled/generated artefacts and
writes `SHA256SUMS`. Re-download the deposited archive on a clean machine and repeat the
build check before quoting the DOI in the manuscript.
