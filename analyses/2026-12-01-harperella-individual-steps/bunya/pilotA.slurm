#!/bin/bash
# ROMEO t05 vs indiv on the 23 pilot acquisitions: per-echo turns (probe + #492 tuu_check),
# HARPERELLA variants / V-SHARP local fields, iLSQR / STAR ROI rows. Volumes stay node-local except 3 kept acqs' diff maps.
#SBATCH --job-name=harp-indiv
#SBATCH --account=a_ai_collab
#SBATCH --partition=general
#SBATCH --qos=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=32G --time=01:30:00
#SBATCH --array=0-22%23
#SBATCH --output=$EMTP_SCRATCH/2026-12-01-harperella-indiv/logs/pilotA-%A_%a.out
set -uo pipefail
umask 077
source ~/venvs/qsmci/bin/activate
E=$EMTP_SCRATCH/2026-12-01-harperella-indiv; RUN=$EMTP_SCRATCH/
FU=$EMTP_SCRATCH/2026-11-23-romeo-followups; BIN=$EMTP_SCRATCH/2026-11-23-romeo-tuu-evidence/bin/qsmxt
export PYTHONPATH=$RUN QSMCI_SANDBOX_DIR=$EMTP_SCRATCH/ PROOT_NO_SECCOMP=1 RAYON_NUM_THREADS=4 OMP_NUM_THREADS=4
export APPTAINER_CACHEDIR=$EMTP_SCRATCH/2026-11-25-qsmnet-romeo/.apptainer_cache APPTAINER_TMPDIR=$TMPDIR
mapfile -t ACQS < <(ls $RUN/data/harmonization | grep -E "^(cima|prisma)-" | sort)
A=${ACQS[$SLURM_ARRAY_TASK_ID]}; IN=$RUN/data/harmonization/$A/inputs
KEEP=""; case $A in cima-local-run1|prisma-pulseq-online-run1|cima-bridge-run1) KEEP=keep;; esac
W=$TMPDIR/hi-$A; rm -rf $W; mkdir -p $W/in $W/p $W/o; cp $IN/phase.nii.gz $IN/magnitude.nii.gz $IN/mask.nii.gz $IN/params.json $W/in/
t0=$(date +%s); echo "== $A $(hostname)"
$FU/romeo_probe $W/in/phase.nii.gz $W/in/magnitude.nii.gz $W/in/mask.nii.gz $W/in/params.json $W/p template indiv_global 2>&1 | tail -3
$FU/tuu-parity/tuu_check_new $W/p/corrected.nii.gz $W/in/magnitude.nii.gz $W/in/mask.nii.gz $W/in/params.json $W/o 2>&1 | tail -1
$FU/romeo_probe --b0-from $W/o/new_template_tuu05.nii.gz $W/in/magnitude.nii.gz $W/p/valid.nii.gz $W/in/params.json $W/b0_t05.nii.gz
python -I - "$W" <<'PY'
import sys, json, nibabel as nib, numpy as np
W = sys.argv[1]; c = nib.load(f"{W}/p/corrected.nii.gz"); m = nib.load(f"{W}/in/magnitude.nii.gz")
for i, (img, nm) in enumerate([(c, "e1"), (c, "e2"), (m, "m1")]):
    e = 1 if nm == "e2" else 0
    nib.save(nib.Nifti1Image(np.nan_to_num(np.asarray(img.dataobj)[..., e]).astype(np.float32), c.affine), f"{W}/{nm}.nii.gz")
PY
TES=($(python -I -c "import json;t=json.load(open('$W/in/params.json'))['TE'];print(t[0],t[1])"))
$BIN quality-map $W/e1.nii.gz --phase2 $W/e2.nii.gz --magnitude $W/m1.nii.gz --te1 ${TES[0]} --te2 ${TES[1]} -o $W/quality.nii.gz 2>&1 | tail -1
echo "probe $(( $(date +%s) - t0 ))s"
python $E/chainA.py "$A" "$W"
echo "chains $(( $(date +%s) - t0 ))s"
python -I $E/voxana.py "$W" "$E" "$A" $KEEP
echo "done $(( $(date +%s) - t0 ))s"
rm -rf $W
