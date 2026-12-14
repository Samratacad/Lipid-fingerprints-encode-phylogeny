"""Polarity settings for the reprocessing scripts (T2/T3).

Set SLA_POL=NEG to run a script on negative mode; the default is POS, and with it every script behaves
exactly as before. Output names keep the polarity suffix (`mass_error_POS.csv` / `mass_error_NEG.csv`).
"""
import json, os

POL = os.environ.get('SLA_POL', 'POS').upper()
if POL not in ('POS', 'NEG'):
    raise SystemExit(f'SLA_POL must be POS or NEG, not {POL}')
NEG = POL == 'NEG'

TARGETS = 'targets_NEG.json' if NEG else 'targets.json'
T2_FILES = 'full_files_NEG.tsv' if NEG else 't2_files.tsv'
QC_OUTLIERS_JSON = 'qc_outliers_NEG.json' if NEG else 'qc_outliers.json'
IS_ANCHORS = 'is_rt_anchors_NEG.csv' if NEG else 'is_rt_anchors.csv'   # NEG: step-1 rows + formate standards
CALIB_JSON = 'calibration_numbers_NEG.json' if NEG else 'calibration_numbers.json'
T2DIR = '../t2neg' if NEG else '../t2'            # T2 working directory on LiSC, seen from t3/ or t3neg/
MZBATCH_TEMPLATE = '03_OE23_NEG.mzbatch' if NEG else '03_OE23_POS.mzbatch'

# Internal standards: target name without 'IS ' -> step-1 anchor name (is_rt_anchors.csv).
# Negative mode: the five [M-H]- standards of step 1, plus the formate adducts of LPC, PC and SM, whose
# anchors are added by t2_neg_anchors.py (step 1 traced only the five).
STEP1 = {
    'POS': {'LPC 18:1(d7)': 'LPC 18:1(d7)', 'PE 15:0-18:1(d7)': 'PE 15:0-18:1(d7)',
            'SM d18:1-18:1(d9)': 'SM d18:1-18:1(d9)', 'PC 15:0-18:1(d7)': 'PC 15:0-18:1(d7)',
            'DG 15:0-18:1(d7)': 'DG 15:0-18:1(d7) NH4', 'TG 15:0-18:1(d7)-15:0': 'TG 15:0-18:1(d7)-15:0 NH4'},
    'NEG': {'LPE 18:1(d7)': 'LPE 18:1(d7)', 'PE 15:0-18:1(d7)': 'PE 15:0-18:1(d7)', 'PG 15:0-18:1(d7)': 'PG 15:0-18:1(d7)',
            'PS 15:0-18:1(d7)': 'PS 15:0-18:1(d7)', 'PI 15:0-18:1(d7)': 'PI 15:0-18:1(d7)',
            'LPC 18:1(d7)': 'LPC 18:1(d7) HCOO', 'PC 15:0-18:1(d7)': 'PC 15:0-18:1(d7) HCOO',
            'SM d18:1-18:1(d9)': 'SM d18:1-18:1(d9) HCOO'},
}[POL]
IS_STEP1 = {'IS ' + k: v for k, v in STEP1.items()}

# Standards strong enough to set an injection's global RT shift in layer 1 (t3_build_maps.py).
ROBUST = {
    'POS': ('LPC 18:1(d7)', 'PC 15:0-18:1(d7)', 'SM d18:1-18:1(d9)', 'TG 15:0-18:1(d7)-15:0'),
    'NEG': ('LPE 18:1(d7)', 'LPC 18:1(d7)', 'PG 15:0-18:1(d7)', 'PI 15:0-18:1(d7)', 'SM d18:1-18:1(d9)', 'PC 15:0-18:1(d7)'),
}[POL]

# Targets never used as landmarks or evaluation targets: positive-mode CE (T2: low intensity, alternative peaks);
# negative-mode free fatty acids (their trace also holds the in-source fatty acyl anions of every phospholipid).
NOT_LANDMARK = {'POS': ('SRM CE ',), 'NEG': ('SRM FA ',)}[POL]

# Batch groups whose standards cannot place an injection (layer 1 of t3_build_maps.py): every injection gets no
# per-injection shift (the batch map only); SRM and pooled-QC injections are still refined through their lipids.
# Negative-mode soil run: its standards are 15-45x suppressed by the matrix; t3_l1_check.py shows the samples' own
# lipids at the pools' raw RT (median offset 0.00 +/- 0.02 min) while the standards moved them by up to 2 min.
NO_LAYER1 = {'POS': set(), 'NEG': {'soil_OE12-3_E5|B'}}[POL]

# Pooled-QC injections that are not used (T2 outliers, and injections without MS1 scans).
NO_MS1 = {'POS': {'OE12-3-POOLQC-MSMS3POS'}, 'NEG': set()}[POL]


def qc_outliers(base=os.path.dirname(os.path.abspath(__file__))):
    """Injection names from the T2 outlier list of this polarity (entries look like 'NAME (14/26)')."""
    for d in (base, os.path.join(base, '..'), '.'):
        p = os.path.join(d, QC_OUTLIERS_JSON)
        if os.path.exists(p):
            return {e.split(' (')[0] for v in json.load(open(p)).values() for e in v}
    raise SystemExit(f'{QC_OUTLIERS_JSON} not found')


def sfx(name):
    """'mass_error_POS.csv' -> 'mass_error_NEG.csv' when SLA_POL=NEG."""
    return name.replace('_POS', f'_{POL}')


def pn(name):
    """Positive-mode analysis name -> this polarity's: 'analysis_pos/atlas/atlas_pos_new.csv' ->
    'analysis_neg/atlas/atlas_neg_new.csv', 'figures/fig22_fig3_pos.png' -> 'figures/neg/fig22_fig3_neg.png'."""
    if not NEG:
        return name
    name = name.replace('analysis_pos', 'analysis_neg').replace('_pos', '_neg').replace('pos_', 'neg_').replace('_POS', '_NEG')
    return name.replace('figures/', 'figures/neg/', 1) if name.startswith('figures/') and 'figures/neg/' not in name else name

MODE = 'negative' if NEG else 'positive'            # for figure titles
OLD_ATLAS = '../../03_biomarker_atlas/neg/strict_atlas_NEG.csv' if NEG else '../../03_biomarker_atlas/pos/atlas_pos_strict.csv'
OLD_B04 = 'OE26-1-NEG' if NEG else 'OE26-1POS'      # batch-04 label in the old consensus table

# Main rows of PC-d7 and SM-d9 in the final step-3 table (the row of that identity present in the most samples;
# this rule gives the rows positive mode hard-coded). Used for the standard factor of the per-mg values (section 19).
MAIN_STD = {'POS': {'PC-d7': '659674', 'SM-d9': '624213'}, 'NEG': {'PC-d7': '378034', 'SM-d9': '349604'}}[POL]
