#!/bin/bash
#SBATCH --job-name=harp-554-an
#SBATCH --account=a_ai_collab
#SBATCH --partition=general
#SBATCH --qos=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=32G --time=00:45:00
#SBATCH --output=$EMTP_SCRATCH/2026-12-01-harperella-indiv/logs/analyze554b-%j.out
export OMP_NUM_THREADS=4
$HOME/venvs/qsmci/bin/python -I $EMTP_SCRATCH/2026-12-01-harperella-indiv/analyze554b.py $EMTP_SCRATCH/2026-12-01-harperella-indiv
