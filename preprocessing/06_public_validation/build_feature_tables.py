#!/usr/bin/env python3
"""Build one feature table per T11 set: labels, lipid class, annotation tier, m/z, RT and contaminant flags.

Usage (from the repository root):
  python methods/05_public_validation/public_match_review_2026-11-05/recount_all/build_feature_tables.py OUT_DIR \
      [--pos-mass-list feature_mz_rt_POS.csv] [--composite-ids ids.txt]

Sets
  pos_indval     the 7,406 features of T10, labels and flags taken unchanged from tables/public_match_features_pos.csv
  pos_composite  composite-attributed POS biomarkers with a usable spectrum (3,615); labels from the atlas release
                 (methods/04_annotation/evidence/annotation_evidence_pos.csv), m/z and RT from atlas_pos_strict.csv
  neg_all        all NEG biomarkers with a usable spectrum (5,695); labels from annotation_evidence_neg.csv,
                 m/z and RT from methods/03_biomarker_atlas/neg/strict_atlas_NEG.csv

Contaminant flag (flag_strict), as in ../scripts/step3.py and step4.py:
  POS: (>= 3 of the six +/-1..3 x 44.02621 Da partners within 3 ppm in the POS mass list, and RT < 13 min) or a known
       quaternary-amine/amide contaminant mass within 3 ppm. The mass list is feature_mz_rt_POS.csv (Drive
       1WOvmPBf534vDkRS8h_i7czicVxu__FKI); without it pos_composite flags are left empty. The rule is checked against
       the 7,406 T10 flags before it is applied to the composite set.
  NEG: the same ladder rule with the m/z of the 5,697 NEG atlas biomarkers as the mass list. The known-contaminant masses
       are positive-mode [M]+ / [M+H]+ ions of quaternary amines and amides, which do not form these negative ions, so
       none are used in NEG and no negative contaminant masses are added. The NEG list holds only biomarkers, not every
       NEG feature, so the NEG ladder test is less sensitive than the POS one.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[4]
HERE = Path(__file__).resolve().parents[1]
GROUP = {'Cer': 'Cer', 'Ceramide': 'Cer', 'Archaeal_Lipid': 'Archaeal', 'GDGT/Archaeol': 'Archaeal', 'Archaeal lipids': 'Archaeal',
         'LPC': 'Lyso-PL', 'LPE': 'Lyso-PL', 'LPG': 'Lyso-PL', 'PC/SM': 'PC', 'PC': 'PC', 'MePC': 'PC', 'SM': 'SM',
         'Ubiquinone': 'Quinones', 'CoQ': 'Quinones', 'Prenol lipids': 'Prenol(other)', 'Terpenoid': 'Terpenoid', 'Hopanoid': 'Hopanoid'}
EO = 44.02621
KNOWN = {'BAC C12': 304.29988, 'BAC C14': 332.33118, 'BAC C16': 360.36248, 'BAC C18': 388.39378, 'DDAC C10': 326.37813,
         'C12 diethanolamine': 274.27406, 'C14 diethanolamine': 302.30536}
COLS = ['feature_id', 'set', 'mode', 'discovery_method', 'phylum', 'kingdom', 'lipid_group', 'annotation_class_normalised',
        'annotation_molecular_species', 'annotation_tier', 'consensus_mz', 'consensus_rt', 'ladder_rungs',
        'known_contaminant_mass', 'flag_strict']

def lipid_group(x):
    return GROUP.get(x, x) if isinstance(x, str) else 'Unannotated'

def rungs(mz, masses, ppm=3):
    m = np.sort(np.asarray(masses, float))
    def has(x):
        t = ppm * 1e-6 * x; i = np.searchsorted(m, x - t); return i < len(m) and m[i] <= x + t
    return np.array([sum(has(x + k * EO) for k in (-3, -2, -1, 1, 2, 3)) if x == x else 0 for x in mz])

def known(mz):
    return np.array([any(abs(x - v) <= 3e-6 * v for v in KNOWN.values()) if x == x else False for x in mz])

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out", type=Path)
    p.add_argument("--pos-mass-list", type=Path)
    p.add_argument("--composite-ids", type=Path, help="feature ids with a composite per_feature file (default: all usable)")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    t10 = pd.read_csv(HERE / "tables/public_match_features_pos.csv", low_memory=False)
    ev_pos = pd.read_csv(REPO / "methods/04_annotation/evidence/annotation_evidence_pos.csv", low_memory=False)
    ev_neg = pd.read_csv(REPO / "methods/04_annotation/evidence/annotation_evidence_neg.csv", low_memory=False)
    at_pos = pd.read_csv(REPO / "methods/03_biomarker_atlas/pos/atlas_pos_strict.csv", low_memory=False,
                         usecols=['feature_id', 'consensus_mz', 'consensus_rt'])
    at_neg = pd.read_csv(REPO / "methods/03_biomarker_atlas/neg/strict_atlas_NEG.csv", low_memory=False,
                         usecols=['feature_id', 'consensus_mz', 'consensus_rt'])

    # pos_indval: T10 table as it is
    ind = t10.merge(ev_pos[['feature_id', 'discovery_method']], on='feature_id', how='left')
    ind = ind.assign(set='pos_indval', mode='POS', ladder_rungs=np.nan)
    ind = ind.rename(columns={'known_contaminant_mass': 'known_contaminant_mass'})

    # POS rule check against T10, then composite
    comp = ev_pos[(ev_pos.discovery_method == 'composite') & ev_pos.has_usable_ms2].merge(at_pos, on='feature_id', how='left')
    if a.composite_ids:
        ids = set(x.strip() for x in open(a.composite_ids) if x.strip())
        comp = comp[comp.feature_id.isin(ids)]
    comp = comp.assign(set='pos_composite', mode='POS', lipid_group=comp.annotation_class_normalised.map(lipid_group))
    if a.pos_mass_list:
        masses = pd.read_csv(a.pos_mass_list).dropna(subset=['consensus_mz']).consensus_mz.values
        r = rungs(ind.consensus_mz.values, masses); k = known(ind.consensus_mz.values)
        check = ((r >= 3) & (ind.consensus_rt.values < 13)) | k
        bad = int((check != ind.flag_strict.values).sum())
        print("POS rule vs T10 flags: mismatches", bad, "of", len(ind))
        if bad: raise SystemExit("POS contaminant rule does not reproduce the T10 flags; stop")
        ind['ladder_rungs'] = r
        comp['ladder_rungs'] = rungs(comp.consensus_mz.values, masses)
        comp['known_contaminant_mass'] = known(comp.consensus_mz.values)
        comp['flag_strict'] = ((comp.ladder_rungs >= 3) & (comp.consensus_rt < 13)) | comp.known_contaminant_mass
    else:
        print("no POS mass list: pos_composite flags left empty")
        comp['ladder_rungs'] = np.nan; comp['known_contaminant_mass'] = np.nan; comp['flag_strict'] = np.nan

    # neg_all
    neg = ev_neg[ev_neg.has_usable_ms2].merge(at_neg, on='feature_id', how='left')
    # NEG release uses Plantae / Protozoa; the figures and POS tables use Viridiplantae / Protists
    neg['kingdom'] = neg.kingdom.replace({'Plantae': 'Viridiplantae', 'Protozoa': 'Protists'})
    neg = neg.assign(set='neg_all', mode='NEG', lipid_group=neg.annotation_class_normalised.map(lipid_group))
    neg['ladder_rungs'] = rungs(neg.consensus_mz.values, at_neg.consensus_mz.values)
    neg['known_contaminant_mass'] = False
    neg['flag_strict'] = (neg.ladder_rungs >= 3) & (neg.consensus_rt < 13)

    for name, d in (('pos_indval', ind), ('pos_composite', comp), ('neg_all', neg)):
        d = d[COLS]
        d.to_csv(a.out / f"features_{name}.csv", index=False)
        fl = d.flag_strict
        print(name, len(d), "flagged", int(fl.sum()) if fl.notna().all() else "n/a",
              "kingdoms", d.kingdom.value_counts().to_dict())

if __name__ == "__main__":
    main()
