#!/bin/bash
#SBATCH --job-name=sigerode-score
#SBATCH --account=a_ai_collab
#SBATCH --partition=general
#SBATCH --qos=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=$EMTP_SCRATCH/signal-erode-emtp/logs/score_%j.log
source ~/venvs/qsmci/bin/activate
python $EMTP_SCRATCH/signal-erode-emtp/scripts/score.py
