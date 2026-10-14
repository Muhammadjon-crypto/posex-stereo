#!/bin/bash
# Run TankBind over the 718 self-docking targets in chunks.
#
# A single run is OOM-killed (exit 137) on this 8 GB box: PoseX's driver builds
# protein_dict and compound_dict for every target before constructing the dataset, and
# the GVP protein features for 718 receptors do not fit. Chunking bounds peak memory;
# each chunk is an independent, complete run of the unmodified driver, and the poses are
# collected into one directory afterwards.
#
# p2rank is re-run per chunk (~45 s for 60 proteins), which costs the same in total as
# one 718-protein run, so nothing is gained by sharing its output between chunks.
set -u
CHUNK=${CHUNK:-60}
BASE=/home/claude/cataai/posex
SRC=$BASE/data/benchmark/tb/tankbind/input/data.csv
WORK=/home/claude/tb_chunks
POSES=/home/claude/poses_tankbind
mkdir -p "$WORK" "$POSES"

cd "$BASE"
HEADER=$(head -1 "$SRC")
TOTAL=$(( $(wc -l < "$SRC") - 1 ))
echo "total targets: $TOTAL, chunk size: $CHUNK"

i=0
start=2
while [ $start -le $((TOTAL + 1)) ]; do
  i=$((i + 1))
  d="$WORK/c$i"
  # Skip a chunk that already produced poses, so the script can be resumed.
  if [ -f "$d/.done" ]; then
    echo "chunk $i already done, skipping"
    start=$((start + CHUNK)); continue
  fi
  rm -rf "$d"; mkdir -p "$d/input" "$d/output"
  echo "$HEADER" > "$d/input/data.csv"
  tail -n +$start "$SRC" | head -n $CHUNK >> "$d/input/data.csv"
  n=$(( $(wc -l < "$d/input/data.csv") - 1 ))
  echo "=== chunk $i: $n targets (rows $start..) ==="

  /home/claude/tb38/bin/python /home/claude/run_tankbind_wrapped.py \
    --tankbind_exec_dir /home/claude/tankbind_src \
    --p2rank_exec_path /home/claude/prank_wrap.sh \
    --input_dir "$d/input" \
    --output_dir "$d/output" \
    --gpu_id 0 > "$d/run.log" 2>&1
  rc=$?
  got=$(ls "$d/output"/*_tankbind_chosen.sdf 2>/dev/null | wc -l)
  echo "chunk $i: exit=$rc poses=$got/$n"

  if [ "$got" -gt 0 ]; then
    cp "$d/output"/*_tankbind_chosen.sdf "$POSES"/ 2>/dev/null
    mkdir -p "$POSES/rdkit"
    cp "$d/output"/rdkit/*.sdf "$POSES/rdkit"/ 2>/dev/null
    touch "$d/.done"
  fi
  # free the per-chunk dataset cache; only the poses are needed downstream
  rm -rf "$d/input/dataset" "$d/input/protein_remove_extra_chains_10A" \
         "$d/input/p2rank_protein_remove_extra_chains_10A" 2>/dev/null

  start=$((start + CHUNK))
done

echo "ALLCHUNKS poses=$(ls $POSES/*_tankbind_chosen.sdf 2>/dev/null | wc -l)"
