#!/bin/bash
#SBATCH -p zen2_1024_t4x1
#SBATCH -A ter
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 6:00:00
#SBATCH -J t11_partA
#SBATCH -o <SCRATCH_DIR>/public_recount_all_2026-11-05/%x_%j.out
# T11 Part A: recount the saved fastMASST results per file. Writes only inside $W.
#   POS IndVal (must reproduce T10), NEG all, and POS composite once its per_feature files are in $W/composite_per_feature.
set -euo pipefail
W=<SCRATCH_DIR>/public_recount_all_2026-11-05
T10=<SCRATCH_DIR>/public_recount_2026-11-05
PANREDU=<WORK_DIR>/sla_reprocess/public_validation_v3/inputs/panredu_slim.tsv.gz
export PATH=~/.conda/envs/extval/bin:$PATH
cd $W
Z=$T10/SoilLipidAtlas_Zenodo_v1_2026-08-31.zip
M=$T10/redu_soil_environmental_metadata.tsv
POS_PF=$T10/unz/SoilLipidAtlas_Zenodo_v1/05_public_validation/fastmasst_POS/per_feature
NEG_PF=$W/unz/SoilLipidAtlas_Zenodo_v1/05_public_validation/fastmasst_NEG/per_feature
if [ ! -d "$NEG_PF" ]; then
  unzip -q -o "$Z" 'SoilLipidAtlas_Zenodo_v1/05_public_validation/fastmasst_NEG/*' -d unz
fi
echo "POS per_feature: $(find $POS_PF -name '*_matches.tsv.gz' | wc -l)  NEG per_feature: $(find $NEG_PF -name '*_matches.tsv.gz' | wc -l)"

python recount_set.py --set-name pos_indval --mode POS --per-feature $POS_PF --metadata $M --panredu $PANREDU --out out/pos_indval
python recount_set.py --set-name neg_all --mode NEG --per-feature $NEG_PF --metadata $M --panredu $PANREDU --out out/neg_all
if [ -d composite_per_feature ]; then
  python recount_set.py --set-name pos_composite --mode POS --per-feature composite_per_feature --metadata $M --panredu $PANREDU --out out/pos_composite
fi
echo PARTA_DONE
