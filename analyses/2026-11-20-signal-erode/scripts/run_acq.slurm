#!/bin/bash
#SBATCH --job-name=sigerode
#SBATCH --account=a_ai_collab
#SBATCH --partition=general
#SBATCH --qos=normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=06:00:00
#SBATCH --output=$EMTP_SCRATCH/signal-erode-emtp/logs/acq_%A_%a.log
set -euo pipefail
W=$EMTP_SCRATCH/signal-erode-emtp
export S=$W/scripts ALG=$W/algos
export SIF=$EMTP_SCRATCH/ghcr.io_astewartau_qsm-ci_qsmxt_sha256_d9e80a9b39c8e5a5d68fcb94fc7a894534ee16e9ec5180013e6420462bfa4f72.sif
NG=$EMTP_SCRATCH/qsmci-repro-ng
ACQ=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $S/acqs.txt)
export IN=$NG/data/harmonization/$ACQ/inputs OUTD=$W/out/$ACQ
export APPTAINER_CACHEDIR=$TMPDIR/ac APPTAINER_TMPDIR=$TMPDIR/at
mkdir -p $OUTD/masks $OUTD/chi $OUTD/dmask $TMPDIR/w $APPTAINER_TMPDIR
source ~/venvs/qsmci/bin/activate
mkdir -p $ALG; for a in romeo-qsmrs laplacian-qsmrs iharperella-qsmrs harperella-qsmrs rts-qsmrs; do mkdir -p $ALG/$a; cp $NG/algorithms/$a/run.sh $ALG/$a/; done
echo "== $ACQ on $(hostname)"
T=$TMPDIR/w
python $S/rss.py $IN/magnitude.nii.gz $T/rss.nii.gz
# masks
while read V SPEC; do
  case $SPEC in
    none) cp $IN/mask.nii.gz $OUTD/masks/$V.nii.gz ;;
    erode:*) apptainer exec -B /scratch -B $TMPDIR $SIF qsmxt mask erode $IN/mask.nii.gz -o $OUTD/masks/$V.nii.gz --iterations ${SPEC#erode:} ;;
    *) apptainer exec -B /scratch -B $TMPDIR $SIF qsmxt mask and $IN/mask.nii.gz $IN/mask.nii.gz -o $OUTD/masks/$V.nii.gz --op $SPEC --magnitude $T/rss.nii.gz ;;
  esac
  python -c "import nibabel as n,sys;print('mask',sys.argv[1],int((n.load(sys.argv[2]).get_fdata()>0.5).sum()))" $V $OUTD/masks/$V.nii.gz
done < $S/variants.txt
# field maps (original mask), in parallel
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=4
for FM in romeo laplacian; do
  ( mkdir -p $T/fm-$FM/in $T/fm-$FM/out
    for f in magnitude phase mask; do ln -sf $IN/$f.nii.gz $T/fm-$FM/in/$f.nii.gz; done; cp $IN/params.json $T/fm-$FM/in/
    t0=$(date +%s); apptainer exec -B /scratch -B $TMPDIR $SIF bash $ALG/$FM-qsmrs/run.sh $T/fm-$FM/in $T/fm-$FM/out > $T/fm-$FM.log 2>&1 || { echo FM_FAIL $FM; tail $T/fm-$FM.log; }
    mv $T/fm-$FM/out/totalfield.nii.gz $T/fm-$FM/; echo "FM $FM $(( $(date +%s)-t0 ))s" ) &
done; wait
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=2
for FM in romeo laplacian; do for B in iharperella harperella; do cut -d' ' -f1 $S/variants.txt | sed "s/^/$FM $B /"; done; done \
  | xargs -P 4 -L 1 bash $S/one_chain.sh
echo "== done $ACQ"; ls $OUTD/chi | wc -l; du -sh $OUTD
