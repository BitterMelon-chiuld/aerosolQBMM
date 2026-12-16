#!/bin/sh
set -eu

fail=0
module_appbin=${FOAM_MODULE_APPBIN:-${FOAM_USER_APPBIN:-}}
module_libbin=${FOAM_MODULE_LIBBIN:-${FOAM_USER_LIBBIN:-}}
legacy_openqbmm_re='lib(vandermonde|quadratureNode|momentSets|momentInversion|fieldMomentInversion|quadratureApproximation|momentAdvection|PDFTransportModel)\.so'

if [ -z "$module_appbin" ] || [ -z "$module_libbin" ]; then
    echo "FOAM_MODULE_* and FOAM_USER_* install directories are not set." >&2
    echo "Source the OpenFOAM environment before running this check." >&2
    exit 2
fi

for app in pbeAerosolFoam icoAerosolTransportFoam reactingAerosolTransportFoam \
           generateMoments computeMoments reconstructPointDistribution bendPipe
do
    if ! command -v "$app" >/dev/null 2>&1; then
        echo "MISSING executable: $app" >&2
        fail=1
        continue
    fi

    resolved=$(command -v "$app")
    case "$resolved" in
        "$module_appbin"/*) ;;
        *) echo "WARNING: $app resolves to $resolved" >&2 ;;
    esac

    if ldd "$resolved" 2>/dev/null | grep -q 'not found'; then
        echo "MISSING dynamic dependency for $app" >&2
        ldd "$resolved" | grep 'not found' >&2 || true
        fail=1
    fi

    legacy=$(ldd "$resolved" 2>/dev/null | grep -E "$legacy_openqbmm_re" || true)
    if [ -n "$legacy" ]; then
        echo "LEGACY OpenQBMM library in runtime closure of $app:" >&2
        printf '%s\n' "$legacy" >&2
        fail=1
    fi
done

for lib in \
    libaerosolQBMMVandermonde \
    libaerosolQBMMMomentSets \
    libaerosolQBMMMomentInversion \
    libaerosolQBMMQuadratureNode \
    libaerosolQBMMFieldMomentInversion \
    libaerosolQBMMQuadratureApproximation \
    libaerosolQBMMMomentAdvection \
    libaerosolQBMMPDFTransportModel \
    libaerosolQBMMPopulationBalance \
    libaerosolQBMMPopulationBalanceAerosol \
    libaerosolQBMMMomentGenerationModels
do
    if [ ! -f "$module_libbin/$lib.so" ]; then
        echo "MISSING library: $module_libbin/$lib.so" >&2
        fail=1
        continue
    fi

    legacy=$(ldd "$module_libbin/$lib.so" 2>/dev/null \
        | grep -E "$legacy_openqbmm_re" || true)
    if [ -n "$legacy" ]; then
        echo "LEGACY OpenQBMM library in runtime closure of $lib.so:" >&2
        printf '%s\n' "$legacy" >&2
        fail=1
    fi
done

repo_root=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)

for script in \
    "$repo_root/Allwmake" \
    "$repo_root/Allwclean" \
    "$repo_root/applications/Allwmake" \
    "$repo_root/applications/solvers/Allwmake" \
    "$repo_root/src/Allwmake" \
    "$repo_root/src/Allwclean" \
    "$repo_root/scripts/check-install.sh" \
    "$repo_root/scripts/package-release.sh" \
    "$repo_root/tutorials/aspirationProbe/Allrun" \
    "$repo_root/tutorials/aspirationProbe/Allclean" \
    "$repo_root/tutorials/bendDeposition/Allrun" \
    "$repo_root/tutorials/bendDeposition/Allclean" \
    "$repo_root/tutorials/diffusionDeposition/Allrun" \
    "$repo_root/tutorials/diffusionDeposition/Allclean" \
    "$repo_root/tutorials/laminarFlowTube/Allrun" \
    "$repo_root/tutorials/laminarFlowTube/Allclean" \
    "$repo_root/tutorials/uniformCoagulation/Allrun" \
    "$repo_root/tutorials/uniformCoagulation/Allclean"
do
    if [ ! -x "$script" ]; then
        echo "MISSING executable permission: $script" >&2
        fail=1
    fi
done

if grep -R -n -E '/home/|/media/|bokong' \
    "$repo_root" --include='files' --include='options' \
    --include='Allwmake' --include='Allrun' >/dev/null 2>&1
then
    echo "FOUND machine-specific path in build/run files" >&2
    grep -R -n -E '/home/|/media/|bokong' \
        "$repo_root" --include='files' --include='options' \
        --include='Allwmake' --include='Allrun' >&2 || true
    fail=1
fi

if [ "$fail" -ne 0 ]; then
    echo "Installation check FAILED" >&2
    exit 1
fi

echo "Installation check passed."
