#!/usr/bin/env bash
#SBATCH --job-name=stmfit-mol-consensus
#SBATCH --time=03:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000MB
set -euo pipefail
# One raw-to-prediction run of the promoted method: fresh GCV counting,
# molecule consensus, corroborated assignment and latent-class fusion.
# Export the four required paths with sbatch --export. Optional overrides:
# STMFIT_RAW_SUBDIR (raw subdirectory of STMFIT_INPUT_DIR, default full146_raw),
# STMFIT_COUNT_CONFIG (default: the promoted config, the same for the 6-mer and
# the 10-20mer), STMFIT_ASSIGNMENT_CONFIG,
# STMFIT_TEMPLATES (default: tracked frozen molds), STMFIT_SELECTED_SUMMARY
# (reuse per-scan counts; development only) and STMFIT_COUNT_SHARDS (count and
# fit in that many single-thread processes; default: every CPU of the job, about
# 1 GB of memory each).
if [[ $# -gt 1 ]] || [[ $# -eq 1 && "$1" != "--dry-run" ]]; then
    echo "Usage: $0 [--dry-run]" >&2; exit 2
fi
: "${STMFIT_PROJECT_DIR:?Set committed source checkout}"
: "${STMFIT_INPUT_DIR:?Set raw input directory}"
: "${STMFIT_OUTDIR:?Set new output directory}"
: "${JULIA_BIN:?Set Julia 1.13 executable}"
for path in "$STMFIT_PROJECT_DIR" "$STMFIT_INPUT_DIR" "$STMFIT_OUTDIR" "$JULIA_BIN"; do
    [[ "$path" = /* ]] || { echo "Absolute paths required" >&2; exit 2; }
done
[[ ! -e "$STMFIT_OUTDIR" && ! -L "$STMFIT_OUTDIR" ]] || { echo "Output exists" >&2; exit 2; }
cd "$STMFIT_PROJECT_DIR"
if [[ $# -eq 0 ]]; then
    : "${SLURM_JOB_ID:?Run on a compute node}"
    [[ "${SLURM_CPUS_PER_TASK:-0}" -ge 4 ]] || { echo "Four CPUs required" >&2; exit 2; }
fi
shards="${STMFIT_COUNT_SHARDS:-${SLURM_CPUS_PER_TASK:-}}"
export GKSwstype=100 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=4
exec "$JULIA_BIN" --startup-file=no -t 4 --project=. scripts/pipeline/run_molecule_consensus_chitosan.jl \
    --data-dir "$STMFIT_INPUT_DIR/${STMFIT_RAW_SUBDIR:-full146_raw}" --count-config "${STMFIT_COUNT_CONFIG:-config/chitosan_unified_hybrid_exact.toml}" \
    --config "${STMFIT_ASSIGNMENT_CONFIG:-config/unit_assignment_corroborated_training.toml}" \
    --consensus-config config/molecule_consensus.toml \
    --templates "${STMFIT_TEMPLATES:-dft/molds/chitosan_cc_molds_native_v1.tsv}" --outdir "$STMFIT_OUTDIR" \
    ${STMFIT_SELECTED_SUMMARY:+--selected-summary "$STMFIT_SELECTED_SUMMARY"} \
    ${shards:+--count-shards "$shards"} "$@"
