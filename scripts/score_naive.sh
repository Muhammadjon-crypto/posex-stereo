#!/bin/bash
cd /home/claude/cataai/posex
D="data/dataset/posex/posex_self_docking_set"
B="data/benchmark/naive/naive_benchmark.csv"; O="data/benchmark/naive/unimol/output"
python3 scripts/extract_model_output.py --input_file $B --output_folder $O --model_type unimol 2>&1 | tail -2
python3 scripts/complex_structure_alignment.py --input_file $B --dataset_folder $D --model_output_folder $O --model_type unimol 2>&1 | grep -v "it/s\]" | tail -3
python3 scripts/calculate_benchmark_result.py --input_file $B --dataset_folder $D --model_output_folder $O --model_type unimol --dataset posex_self_dock --relax false 2>&1 | grep -viE "it/s\]|FutureWarning|pd.concat" | tail -6
echo NAIVEDONE
