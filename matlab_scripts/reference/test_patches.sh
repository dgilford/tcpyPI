#!/bin/sh
# Replay the series on a private copy. Launch a fresh Octave process for each stage.
set -eu
reference=$(CDPATH= cd "$(dirname "$0")" && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/pcmin.XXXXXXXX")
trap 'rm -rf "$scratch"' 0
git init -q "$scratch"
cd "$scratch"
tr -d '\r' < "$reference/../pcmin_2017.m" > pcmin.m
stage=0

check_stage() {
    # Expose the local CAPE function to Octave without changing its body.
    sed -n '/^[[:space:]]*function \[CAPED,TOB,/,$p' pcmin.m > cape.m
    octave-cli --no-history -qf "$reference/test_patches.m" "$1"
}

check_stage 00
set -- "$reference"/patches/steps/*.patch
while [ "$#" -gt 0 ]; do
    stage=$((stage + 1))
    number=$(printf '%02d' "$stage")
    # A split stage has two consecutive patches, each checked on its own.
    case ${1##*/} in
        "${number}a"-*)
            git apply --whitespace=nowarn "$1"
            check_stage "${number}a"
            shift
            [ "$#" -eq 0 ] && break
            number=${number}b ;;
    esac
    case ${1-} in
        */"$number"-*) ;;
        *) echo "Expected patch $number, found ${1-end of series}" >&2; exit 1 ;;
    esac
    git apply --whitespace=nowarn "$1"
    if [ "$number" = 04 ]; then
        cmp pcmin.m "$reference/../pcmin_2016.m"
    fi
    check_stage "$number"
    shift
done
