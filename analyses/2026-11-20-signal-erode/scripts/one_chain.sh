#!/bin/bash
# one FM x BFR x variant chain: BFR -> valid mask -> RTS -> packed output
set -euo pipefail
FM=$1; BFR=$2; V=$3
T=$TMPDIR/w; O=$OUTD
D=$T/$FM-$BFR-$V; mkdir -p $D/bin $D/bout $D/din $D/dout
ln -sf $T/fm-$FM/totalfield.nii.gz $D/bin/totalfield.nii.gz
ln -sf $O/masks/$V.nii.gz $D/bin/mask.nii.gz
cp $IN/params.json $D/bin/params.json
t0=$(date +%s)
apptainer exec -B /scratch -B $TMPDIR $SIF bash $ALG/$BFR-qsmrs/run.sh $D/bin $D/bout > $D/bfr.log 2>&1 || { echo "BFR_FAIL $FM $BFR $V"; tail -5 $D/bfr.log; exit 0; }
t1=$(date +%s)
python $S/valid_mask.py $O/masks/$V.nii.gz $D/bout/localfield.nii.gz $D/din/mask.nii.gz
ln -sf $D/bout/localfield.nii.gz $D/din/localfield.nii.gz; cp $IN/params.json $D/din/
apptainer exec -B /scratch -B $TMPDIR $SIF bash $ALG/rts-qsmrs/run.sh $D/din $D/dout > $D/rts.log 2>&1 || { echo "RTS_FAIL $FM $BFR $V"; tail -5 $D/rts.log; exit 0; }
t2=$(date +%s)
python $S/pack_out.py $D/dout/chimap.nii.gz $D/din/mask.nii.gz $O/chi/${FM}_${BFR}_${V}.nii.gz $O/dmask/${FM}_${BFR}_${V}.nii.gz
echo "OK $FM $BFR $V bfr=$((t1-t0))s rts=$((t2-t1))s"
rm -rf $D
