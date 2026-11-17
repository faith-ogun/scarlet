#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=120G
#SBATCH -t 06:00:00
#SBATCH -J yost_comp
#SBATCH -o /path/to/project/FERR/logs/45_comp_%j.out
#SBATCH -e /path/to/project/FERR/logs/45_comp_%j.err
exec 2>&1
set -euo pipefail

# P36: A/B compartments per lineage arm, to test whether P27's z = +16.5 is folding or compartment.
#
#   sbatch 45_yost_compartments.sh
#
# Fortin & Hansen 2015 show A/B compartment identity is recoverable from open chromatin alone, so
# "regions luminal tumours open sit in more luminal contact" may be a compartment statement rather
# Than a folding one. P27's design removes distance, crowding, sequence and bin, because those are
# properties of the PAIR. It does not remove compartment, because compartment is a property of the
# pair IN AN ARM, and that is exactly what can differ between arms at a fixed locus.
#
# The 10 kb matrix already extracted is a 510 kb BAND and cannot see megabase compartments, so this
# is a second, coarse, COMPLETE extraction rather than a reuse.
#
# Disk is at 97%. Full cis at 100 kb is a few hundred MB per arm held in RAM and one compressed npz
# of eigenvectors written out, which is a few MB. Nothing large lands on the filesystem.

module --force purge
module load env/release/2025.1
module load Apptainer/1.4.2-GCCcore-14.2.0
module load micromamba/1.5.7
export MAMBA_ROOT_PREFIX=/path/to/project/FERR/envs/mamba_root
eval "$(micromamba shell hook --shell bash)"
micromamba activate /path/to/project/FERR/envs/neoloop   # same env 43_yost_dense_extract used

F=/path/to/project/FERR
HIC=$F/data/yost/hic_brca/TCGA_HiChIP_hic
OUT=$F/work/yost_dense/yost_compartments_100kb.npz
mkdir -p $F/logs $F/work/yost_dense

echo "################ P36: A/B compartments per arm ################"
date; echo "node=$(hostname)"
echo "hic files: $(ls $HIC/*.hic | wc -l)"
python3 $F/scripts/yost_compartments.py "$HIC" "$F/config/yost_column_map.csv" "$OUT" \
  --resolution 100000 --tss "$F/config/gene_tss.csv"
date
ls -la $OUT
echo "DONE_P36_COMPARTMENTS"
