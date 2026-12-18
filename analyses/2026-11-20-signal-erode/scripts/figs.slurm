#!/bin/bash
#SBATCH --job-name=sigerode-figs
#SBATCH --account=a_ai_collab
#SBATCH --partition=general
#SBATCH --qos=debug
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=$EMTP_SCRATCH/signal-erode-emtp/logs/figs_%j.log
source ~/venvs/qsmci/bin/activate
W=$EMTP_SCRATCH/signal-erode-emtp
SC="s005001-site5-prisma-local-run3 s003001-site3-mr750w-bridge-run1 s006001-site6-ingenia-bridge-run3 s004001-site4-skyra-local-run1"
for B in iharperella harperella; do python $W/scripts/figs.py $W/figs romeo $B base,e1,e3,seD,seD3 $SC; done
python $W/scripts/figs.py $W/figs laplacian iharperella base,e1,e3,seD,seD3 $SC
ls -la $W/figs
