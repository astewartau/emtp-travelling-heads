#!/bin/bash
# QSMxT#554 scans + #554 harmonization subset: `qsmxt run` with QSMxT's defaults (phase-quality mask) and
# HARPERELLA, ROMEO template tuu 0.5 vs individual + global; BET-mask references on the 6 #554 scans.
# Binary: QSMxT main + QSM.rs 7313d883 (tuu-evidence bin). BIDS read-only.
#SBATCH --job-name=harp-554
#SBATCH --account=a_ai_collab
#SBATCH --partition=general
#SBATCH --qos=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=24G --time=01:00:00
#SBATCH --array=0-39%20
#SBATCH --output=$EMTP_SCRATCH/2026-12-01-harperella-indiv/logs/run554b-%A_%a.out
set -euo pipefail
umask 077
D=$EMTP_SCRATCH/2026-12-01-harperella-indiv
BIN=$EMTP_SCRATCH/2026-11-23-romeo-tuu-evidence/bin/qsmxt
B=$EMTP_SCRATCH/src/romeo-template
read -r acq cfg < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $D/tasks554b.txt)
if [ -d $EMTP_SCRATCH/src/qsm-qc-sweeps/bids/$acq ]; then bids=$EMTP_SCRATCH/src/qsm-qc-sweeps/bids/$acq; else bids=$B/bids/$acq; fi
H=(--bf-algorithm harperella)
case $cfg in
  def05) args=("${H[@]}" --romeo-temporal-uncertain-unwrapping 0.5) ;;
  defI)  args=("${H[@]}" --romeo-individual --romeo-correct-global) ;;
  bet05) args=("${H[@]}" --mask-preset bet --bet-fractional-intensity 0.4 --romeo-temporal-uncertain-unwrapping 0.5) ;;
  betI)  args=("${H[@]}" --mask-preset bet --bet-fractional-intensity 0.4 --romeo-individual --romeo-correct-global) ;;
esac
out=$D/out/$acq/$cfg; rm -rf "$out"; mkdir -p "$out"
echo "host $(hostname) acq $acq cfg $cfg args ${args[*]}"
export RAYON_NUM_THREADS=4
s0=$(date +%s)
$BIN run "$bids" "$out" --n-procs 1 "${args[@]}" > "$out.log" 2>&1
echo "elapsed $(( $(date +%s) - s0 ))s"
rm -rf "$out/derivatives/qsmxt/workflow"
find "$out" -name '*.nii' -exec gzip -f {} +
du -sh "$out"
