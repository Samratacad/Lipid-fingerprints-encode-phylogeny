#!/bin/bash
#SBATCH -J chainchem
#SBATCH -p zen2_1024_t4x1
#SBATCH -A ter
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 04:00:00
#SBATCH -o <WORK_DIR>/chain_chemistry/logs/%x_%j.out
# Step 13 (methods/13_chain_chemistry):  sbatch run.sbatch pins|neg_units|sphingoid|archaeal|controls|profiles
# Upstream files are read, never written; outputs only in chain_chemistry/out. code/COMMIT holds the repository commit.
set -euo pipefail
W=<WORK_DIR>/chain_chemistry; PY=python3
mkdir -p $W/out
case $1 in
  pins) $PY $W/code/pins.py $W/out/SOURCES.tsv ;;
  neg_units|sphingoid|archaeal|profiles) $PY $W/code/$1.py $W/out $(cat $W/code/COMMIT) ;;
  controls) $PY $W/code/controls.py $W/out $(cat $W/code/COMMIT) $W/code/atlas_neg_new_clean.csv ;;
  *) echo "unknown step $1"; exit 1 ;;
esac
echo "$1 done $(date)"
