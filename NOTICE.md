# Provenance and third-party notices

`aerosolQBMM` combines original aerosol transport and population-balance code with code
derived from open-source projects. The individual source-file headers are authoritative
for copyright and licence notices.

## OpenQBMM

The quadrature, moment-inversion, moment-advection, PDF-transport and population-balance
infrastructure under `src/` and parts of `aerosolModels/` are derived from OpenQBMM.
Those files retain their upstream copyright and GPL notices. A separate OpenQBMM
installation is not required by this archive.

## AeroSolved

`tutorials/bendDeposition/bendPipe/bendPipe.C` is derived from AeroSolved and retains its
copyright and GPL notice. AeroSolved reference tables and probe data are included for
comparison only; the AeroSolved solver is not linked into `aerosolQBMM`.

## Experimental and analytical reference data

Reference tables under the tutorial directories are transcriptions or extracts from the
cited publications or from cross-solver runs. Users should cite the original sources when
reusing those data. See the individual tutorial `README.md` files for references.

## Licence of the combined distribution

The distribution is provided under `GPL-3.0-only`; see `LICENSE`. Some upstream files
state that they may also be used under the GNU GPL version 3 or any later version. Those
files retain that notice. No file is relicensed by this notice.
