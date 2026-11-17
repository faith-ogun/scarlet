#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -t 00:30:00
#SBATCH -N 1 -n 1 -c 4 --mem=16G
#SBATCH -J macs2inst
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/macs2inst_%j.out
#SBATCH -e /path/to/project/scarlet/build/annotation_rna/logs/macs2inst_%j.err
module load env/release/2025.1
echo "=== available python modules ==="
module -t avail 2>&1 | grep -iE '^(Python|SciPy-bundle|Anaconda3)/' | head
ml SciPy-bundle 2>/dev/null || ml Python 2>/dev/null
echo "python: $(which python3) $(python3 --version 2>&1)"
VENV=/path/to/project/macs2env
python3 -m venv $VENV
source $VENV/bin/activate
pip install -q --upgrade pip wheel setuptools 2>&1 | tail -2
pip install -q macs3 2>&1 | tail -3
echo "=== macs2 check ==="
$VENV/bin/macs3 --version 2>&1
echo "MACS3_PATH=$VENV/bin/macs3"
echo DONE_MARKER
