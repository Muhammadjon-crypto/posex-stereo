#!/bin/bash
# TankBind on the PoseX CROSS-DOCKING set (1312 targets), in chunks.
#
# Same structure as run_tb_chunked.sh. Chunking is required, not optional: a single run
# builds protein and compound features for every target before constructing the dataset
# and is OOM-killed on this 8 GB box (exit 137).
#
# Cross-docking differs from self-docking in what the receptor is: the protein is a
# structure the ligand was NOT crystallised in, so the pocket does not already fit it.
# Nothing about the runner changes -- it reads whatever PROTEIN_PDB_PATH the benchmark
# CSV names -- but the task is harder and the published numbers are much lower.
set -u
CHUNK=${CHUNK:-60}
BASE=/home/claude/cataai/posex
SRC=$BASE/data/benchmark/astex/tankbind/input/data.csv
WORK=/home/claude/astex_chunks
POSES=/home/claude/poses_tankbind_astex
mkdir -p "$WORK" "$POSES/rdkit"

cd "$BASE"
HEADER=$(head -1 "$SRC")
TOTAL=$(( $(wc -l < "$SRC") - 1 ))
echo "total targets: $TOTAL, chunk size: $CHUNK"

i=0; start=2
while [ $start -le $((TOTAL + 1)) ]; do
  i=$((i + 1)); d="$WORK/c$i"
  if [ -f "$d/.done" ]; then
    echo "chunk $i already done, skipping"; start=$((start + CHUNK)); continue
  fi
  rm -rf "$d"; mkdir -p "$d/input" "$d/output"
  echo "$HEADER" > "$d/input/data.csv"
  tail -n +$start "$SRC" | head -n $CHUNK >> "$d/input/data.csv"
  n=$(( $(wc -l < "$d/input/data.csv") - 1 ))
  echo "=== chunk $i: $n targets (rows $start..) ==="

  /home/claude/tb38/bin/python /home/claude/run_tankbind_wrapped.py \
    --tankbind_exec_dir /home/claude/tankbind_src \
    --p2rank_exec_path /home/claude/prank_wrap.sh \
    --input_dir "$d/input" --output_dir "$d/output" --gpu_id 0 > "$d/run.log" 2>&1
  rc=$?
  got=$(ls "$d/output"/*_tankbind_chosen.sdf 2>/dev/null | wc -l)
  echo "chunk $i: exit=$rc poses=$got/$n"

  if [ "$got" -gt 0 ]; then
    cp "$d/output"/*_tankbind_chosen.sdf "$POSES"/ 2>/dev/null
    cp "$d/output"/rdkit/*.sdf "$POSES/rdkit"/ 2>/dev/null
    touch "$d/.done"
  fi
  # free the per-chunk caches immediately; disk is the binding constraint at 1312 targets
  rm -rf "$d/input/dataset" "$d/input/protein_remove_extra_chains_10A" \
         "$d/input/p2rank_protein_remove_extra_chains_10A" "$d/output/rdkit" 2>/dev/null
  start=$((start + CHUNK))
done

echo "ALLCHUNKS poses=$(ls $POSES/*_tankbind_chosen.sdf 2>/dev/null | wc -l)"
