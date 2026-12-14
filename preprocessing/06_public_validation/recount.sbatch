#!/bin/bash
#SBATCH -p zen2_1024_t4x1
#SBATCH -A ter
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 12:00:00
#SBATCH -J public_recount
#SBATCH -o <SCRATCH_DIR>/public_recount_2026-11-05/%x_%j.out
# File-level recount of the August fastMASST matches. Writes only inside this folder.
set -euo pipefail
W=<SCRATCH_DIR>/public_recount_2026-11-05
export PATH=~/.conda/envs/extval/bin:$PATH
cd $W
if [ ! -d unz ]; then
  mkdir -p unz
  unzip -q SoilLipidAtlas_Zenodo_v1_2026-08-31.zip '*05_public_validation/fastmasst_POS/per_feature/*' -d unz
fi
FIRST=$(find unz -name '*_matches.tsv.gz' -path '*fastmasst_POS*' -print -quit)
[ -n "$FIRST" ] || { echo "STOP: no fastmasst_POS per_feature files in the zip"; unzip -l SoilLipidAtlas_Zenodo_v1_2026-08-31.zip | grep -i -m 20 'fastmasst\|per_feature' || true; exit 1; }
PF=$(dirname "$FIRST")
echo "per_feature: $PF  files: $(find "$PF" -name '*_matches.tsv.gz' | wc -l)"
python recount_public_matches_file_level.py --per-feature "$PF" --metadata redu_soil_environmental_metadata.tsv \
  --features public_match_features_pos.csv \
  --panredu <WORK_DIR>/sla_reprocess/public_validation_v3/inputs/panredu_slim.tsv.gz --out out
