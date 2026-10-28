#!/bin/bash
# Batched alignment, for either model type.
#
# PoseX's alignment script dies partway through a long target list: pymol accumulates
# state and is OOM-killed (exit 137) or throws, leaving the tail silently unprocessed.
# Splitting the benchmark table gives each batch a fresh interpreter. Nothing about the
# alignment itself changes -- verified inert earlier: 245/245 bit-identical, max diff 0 A.
set -u
V=$1; D=$2; M=$3; BATCH=${4:-100}
cd /home/claude/cataai/posex
B="data/benchmark/$V/${V}_benchmark.csv"; O="data/benchmark/$V/$M/output"
hdr=$(head -1 "$B"); n=$(( $(wc -l < "$B") - 1 )); i=0; start=2
while [ $start -le $((n+1)) ]; do
  i=$((i+1)); f="/tmp/align_${V}_b$i.csv"
  echo "$hdr" > "$f"; tail -n +$start "$B" | head -n $BATCH >> "$f"
  python3 scripts/complex_structure_alignment.py --input_file "$f" --dataset_folder "$D" \
      --model_output_folder "$O" --model_type "$M" > /dev/null 2>&1
  echo "  batch $i: aligned so far $(find $O -name '*_model_ligand_aligned.sdf'|wc -l)/$n"
  start=$((start+BATCH))
done
