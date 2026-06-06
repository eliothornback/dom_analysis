#!/bin/bash

# Usage: run_acceptance.sh <pattern> <detector file> [output directory]
#   pattern: full path like /data/DOM_2282_2026-06-05_17.40

if (( $# < 2 )); then
    echo "Usage: ${0##*/} <pattern> <detector file> [output directory]"
    exit 1
fi

INPUT=$1
DETECTOR=$2

DATA_DIR=$(dirname "$INPUT")
PATTERN=$(basename "$INPUT")

JFIT_TOT="${DATA_DIR}/${PATTERN}_JFit_TOT.root"
JDA="${DATA_DIR}/${PATTERN}_JDA.root"

for f in "$JFIT_TOT" "$JDA" "$DETECTOR"; do
    if [[ ! -f $f ]]; then
        echo "File not found: $f"
        exit 1
    fi
done

if [[ -n $3 ]]; then
    OUTPUT_DIR=$3
else
    OUTPUT_DIR="$DATA_DIR"
fi

mkdir -p "$OUTPUT_DIR"
echo "Output directory: $OUTPUT_DIR"

FORMAT=${GRAPHICS_FORMAT:-gif}
declare -A existing
for f in "$OUTPUT_DIR"/*."$FORMAT"; do
    [[ -f $f ]] && existing["$f"]=1
done

"$(dirname "$0")/JPlotAcceptance.sh" "$JFIT_TOT" "$JDA" "$DETECTOR" "$OUTPUT_DIR"

for f in "$OUTPUT_DIR"/*."$FORMAT"; do
    [[ -f $f ]] || continue
    [[ ${existing["$f"]+_} ]] && continue
    base=$(basename "$f")
    mv "$f" "${OUTPUT_DIR}/${PATTERN}_${base}"
done
