#!/bin/sh
# Replay the series on a private copy. Launch a fresh Octave process for each stage.
set -eu
reference=$(CDPATH= cd "$(dirname "$0")" && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/pcmin.XXXXXXXX")
trap 'rm -rf "$scratch"' 0
git init -q "$scratch"
cd "$scratch"
routine=emanuel_2017_pcmin.m
cp "$reference/../$routine" .
stage=0

check_stage() {
    # Expose the local CAPE function to Octave without changing its body.
    sed -n '/^[[:space:]]*function \[CAPED,TOB,/,$p' "$routine" > cape.m
    octave-cli --no-history -qf "$reference/test_patches.m" "$stage"
}

check_stage
for patch in "$reference"/patches/steps/*.patch; do
    stage=$((stage + 1))
    number=$(printf '%02d' "$stage")
    case ${patch##*/} in
        "$number"-*) ;;
        *) echo "Expected patch $number, found $patch" >&2; exit 1 ;;
    esac
    git apply --whitespace=nowarn "$patch"
    if [ "$stage" -eq 4 ]; then
        routine=gilford_2016_pcmin.m
    fi
    check_stage
done
[ "$stage" -eq 12 ] || { echo "Expected twelve patches, found $stage" >&2; exit 1; }
