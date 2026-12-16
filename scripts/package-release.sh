#!/bin/sh
set -eu

repo_root=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
version=$(cat "$repo_root/VERSION")
parent=$(dirname "$repo_root")
outdir=${1:-"$parent/dist"}
archive_name="aerosolQBMM-v${version}-source.tar.gz"
archive="$outdir/$archive_name"

mkdir -p "$outdir"

tar -C "$parent" \
    --exclude='aerosolQBMM/.git' \
    --exclude='aerosolQBMM/dist' \
    --exclude='lnInclude' \
    --exclude='aerosolQBMM/Make/linux*' \
    --exclude='aerosolQBMM/*/Make/linux*' \
    --exclude='aerosolQBMM/*/*/Make/linux*' \
    --exclude='aerosolQBMM/*/*/*/Make/linux*' \
    --exclude='aerosolQBMM/*/*/*/*/Make/linux*' \
    --exclude='*.o' \
    --exclude='*.so' \
    --exclude='*.dep' \
    --exclude='*.pyc' \
    --exclude='__pycache__' \
    --exclude='.venv' \
    --exclude='*.log' \
    --exclude='log.*' \
    --exclude='postProcessing' \
    --exclude='processor*' \
    --exclude='polyMesh' \
    --exclude='runs' \
    --exclude='jobs' \
    --exclude='sweep.csv' \
    --exclude='eta_st.csv' \
    --exclude='cells.npz' \
    --exclude='aerosolQBMM/tutorials/aspirationProbe/0/C' \
    --exclude='aerosolQBMM/tutorials/aspirationProbe/0/Cx' \
    --exclude='aerosolQBMM/tutorials/aspirationProbe/0/Cy' \
    --exclude='aerosolQBMM/tutorials/aspirationProbe/0/Cz' \
    --exclude='aerosolQBMM/tutorials/aspirationProbe/0/V' \
    --exclude='aerosolQBMM/tutorials/diffusionDeposition/0/T' \
    --exclude='aerosolQBMM/tutorials/diffusionDeposition/0/C*' \
    --exclude='aerosolQBMM/tutorials/diffusionDeposition/0.0*' \
    --exclude='*.pdf' \
    --exclude='*.png' \
    --exclude='*.bak' \
    -czf "$archive" aerosolQBMM

required='aerosolQBMM/Allwmake
aerosolQBMM/Allwclean
aerosolQBMM/VERSION
aerosolQBMM/README.md
aerosolQBMM/DEPENDENCIES.md
aerosolQBMM/VALIDATION.md
aerosolQBMM/CHANGELOG.md
aerosolQBMM/SUBMISSION_CHECKLIST.md
aerosolQBMM/LICENSE
aerosolQBMM/NOTICE.md
aerosolQBMM/CITATION.cff
aerosolQBMM/.zenodo.json
aerosolQBMM/scripts/check-install.sh
aerosolQBMM/scripts/package-release.sh
aerosolQBMM/tutorials/README.md'

listing=$(mktemp "${TMPDIR:-/tmp}/aerosolQBMM-listing.XXXXXX")
trap 'rm -f "$listing"' EXIT HUP INT TERM
tar tzf "$archive" > "$listing"

for path in $required; do
    if ! grep -Fxq "$path" "$listing"; then
        echo "MISSING required archive member: $path" >&2
        exit 1
    fi
done

for pattern in '\.o$' '\.so$' '\.dep$' '/lnInclude/' '/Make/linux' '/postProcessing/' \
               '/processor[0-9]+/' '/polyMesh/' '/__pycache__/' '/(log\.|[^/]*\.log$)' \
               '/(sweep\.csv|eta_st\.csv|cells\.npz)$' '\.(pdf|png|pyc)$'
do
    if grep -Eq "$pattern" "$listing"; then
        echo "FORBIDDEN archive member matching: $pattern" >&2
        grep -E "$pattern" "$listing" >&2 || true
        exit 1
    fi
done

for time_dir in $(grep -E '^aerosolQBMM/tutorials/[^/]+/[0-9]+(\.[0-9]+)?/$' "$listing" || true)
do
    if [ "$time_dir" != "aerosolQBMM/tutorials/aspirationProbe/0/" ] && \
       [ "$time_dir" != "aerosolQBMM/tutorials/bendDeposition/0/" ] && \
       [ "$time_dir" != "aerosolQBMM/tutorials/diffusionDeposition/0/" ] && \
       [ "$time_dir" != "aerosolQBMM/tutorials/laminarFlowTube/0/" ] && \
       [ "$time_dir" != "aerosolQBMM/tutorials/uniformCoagulation/0/" ]
    then
        echo "FORBIDDEN generated time directory: $time_dir" >&2
        exit 1
    fi
done

(
    cd "$outdir"
    sha256sum "$archive_name" > SHA256SUMS
)

echo "Created $archive"
echo "Created $outdir/SHA256SUMS"
echo "Archive members: $(wc -l < "$listing")"
