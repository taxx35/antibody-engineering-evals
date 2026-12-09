#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
source_python="${PYTHON:-python}"
number_python="${NUMBERING_PYTHON:-$source_python}"
export PYTHONPATH="$PWD/scripts"
 "$number_python" scripts/verify_numbering_environment.py
"$source_python" scripts/00_fetch_data.py
for step in 01_titeseq_qc 02_structure_features 03_pair_additivity 04_selection_noise 05_bh1_specificity 06_met_liability 08_bh1_threshold_sensitivity 09_structure_validation 12_bh1_assembly_and_paired 14_pdb_provenance_check; do
  "$source_python" "scripts/$step.py"
done
"$number_python" scripts/10_kabat_mapping.py
"$source_python" scripts/11_second_eval_screen.py
"$source_python" scripts/13_figures_revised.py
E=evals/eval_a_titeseq_evidence
mkdir -p "$E/results"
for version in v1 v2; do
  "$source_python" "$E/run_comparators.py" data/titeseq "$E/results" "$version"
  key="$E/results/key.json"
  if [[ "$version" == v2 ]]; then key="$E/results/key_v2.json"; fi
  args=()
  if [[ -f solver_runs/eval_a_run1/answer.json ]]; then args=(--solver-runs solver_runs); fi
  if [[ -f solver_runs/eval_a_run1/answer.json ]]; then
    "$source_python" "$E/consistency.py" data/titeseq "$key" "${args[@]}" --out "$E/results/coherence_$version.json"
  else
    "$source_python" "$E/consistency.py" data/titeseq "$key" --out "$E/results/coherence_${version}_local.json"
  fi
done
if [[ -f solver_runs/eval_a_run1/answer.json ]]; then "$source_python" "$E/regrade_historical.py"; fi
"$source_python" "$E/depth_diagnostics.py" data/titeseq "$E/results/depth_diagnostics_rebuilt.json"
"$source_python" evals/makowski_evidence/reference.py
 "$source_python" evals/makowski_evidence/verify_source.py
"$source_python" scripts/15_aggregate_figures.py
"$source_python" -m pytest -q tests "$E/tests"
