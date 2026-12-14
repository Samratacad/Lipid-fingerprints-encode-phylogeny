#!/usr/bin/env python3
"""Physical-ceiling biomass estimator, Step 7 .

  ceiling.py inputs T3 T3NEG OUT COMMIT
    ether.csv      archaeal lipids with diagnostic ions (ArchLips, keep_diag): class, level, soils of the design that contain them
    standards.csv  deuterated standards per mode: reference cultures and soils in which each is detected
    classes.csv    membrane lipids per mode and class: rows, rows in soil and in a culture, share of the soil membrane signal
    archaea.csv    archaeal reference cultures per mode: membrane lipids and signal before and after keeping ether lipids only
    zeros.csv      per phylum and soil (per mode): reference lipids of the phylum, and those with zero signal in that soil
Nothing is fitted. Soil 50 replaces soil 48 in the membrane tables (negative-mode run of 48 without standards).
  ceiling.py build T3 T3NEG OUT COMMIT WORK
    matrix_both.npz, matrix_pos.npz   molar-equivalent membrane lipids x 123 paired cultures (per mg) and x 12 soils; both modes linked, or
                   positive mode only; negative-mode rows split into chain pairs where the soil spectra resolve them
    matrix_raw.npz the E5u input (positive mode, all lipids, surfactants in) for the same cultures
    responses.csv, bridge.csv, features.csv, cultures.csv, summary.json   class responses, link between the modes, lipids, cultures, counts
"""
import csv
import json
import os
import re
import sys

import numpy as np

cmd, t3, t3neg, out, commit = sys.argv[1:6]
if cmd != 'inputs':
    from ceiling_model import main
    main(sys.argv[1:])
    sys.exit(0)
os.makedirs(out, exist_ok=True)
ETHER = re.compile(r'Archaeol|GDGT|Caldarchaeol')
CORE = {'Archaeol', 'GDGT', 'MeO-Archaeol', 'AC-Archaeol'}                       # no head group: decay pool of Step 2
ARCH = ('Methanobacteriota', 'Thermoproteota')
DESIGN = ['19', '22', '36', '28', '44', '49', '35', '40', '52', '27', '43']


def write(name, rows):
    with open(f'{out}/{name}', 'w', newline='') as fo:
        w = csv.DictWriter(fo, list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def soil_rows(path, ids):
    """{row: {soil number: height_norm}} for the rows in ids."""
    d = {}
    for r in csv.DictReader(open(path)):
        m = re.fullmatch(r'OE12-3-(\d+)(POS|NEG)', r['injection'])
        if m and r['feature_id'] in ids and float(r['height_norm']) > 0:
            d.setdefault(r['feature_id'], {})[m[1]] = float(r['height_norm'])
    return d


T = {'POS': t3, 'NEG': t3neg}
A = {'POS': f'{t3}/analysis_pos', 'NEG': f'{t3neg}/analysis_neg'}
ROWSF = {'POS': f'{t3}/step3r2/step3r_rows.csv', 'NEG': f'{t3neg}/step3r/step3r_rows.csv'}
PRES = {'POS': f'{t3}/step3r2/step3r_presence_long.csv', 'NEG': f'{t3neg}/step3r/step3r_presence_long.csv'}
summary = {'step': 'ceiling_inputs', 'code_commit': commit}

# archaeal lipids with diagnostic ions
keep = set(open(f'{A["POS"]}/archlips_final/keep_diag.txt').read().split())
hits = {r['feature_id']: r for r in csv.DictReader(open(f'{A["POS"]}/archlips_final/archlips_hits.csv')) if r['feature_id'] in keep}
S = soil_rows(f'{t3}/soilfix/layer/soil_presence_long.csv', keep)
rows = []
for f in sorted(keep, key=int):
    h, s = hits[f], S.get(f, {})
    rows.append(dict(feature_id=f, mz=h['mz'], rt=h['rt'], level=h['diag_level'], name=h['diag_name'], lipid_class=h['diag_class'],
                     ether=int(bool(ETHER.search(h['diag_class']))), head_group=int(bool(ETHER.search(h['diag_class'])) and h['diag_class'] not in CORE),
                     soils_with_48=sum(x in s for x in DESIGN + ['48']), soils_with_50=sum(x in s for x in DESIGN + ['50'])))
write('ether.csv', rows)

std, cls, arc, zer = [], [], [], []
for m in ('POS', 'NEG'):
    z = np.load(f'{t3neg}/analysis_neg/biomass_joint_final/noprey/dump_{m}.npz', allow_pickle=False)
    X, Y, c, lab = z['X'], z['Y'], z['cls'], z['lab']
    # standards
    ids = {r['feature_id']: r['identity'] for r in csv.DictReader(open(ROWSF[m])) if r['identity'].startswith('IS ')}
    inj = {i: r['unit'] for r in csv.DictReader(open(f'{A[m]}/units.csv')) for i in r['injections'].split(';')}
    units = set(z['units'])
    seen = {}
    for r in csv.DictReader(open(PRES[m])):
        if r['feature_id'] in ids and inj.get(r['injection']) in units and float(r['height_norm']) > 0:
            seen.setdefault(ids[r['feature_id']], set()).add(inj[r['injection']])
    soilf = f'{T[m]}/soilfix/layer/soil_presence_long.csv'
    ss = {}
    for f, d in soil_rows(soilf, set(ids)).items():
        ss.setdefault(ids[f], set()).update(d)
    for n in sorted(set(ids.values())):
        std.append(dict(mode=m, standard=n, cultures=len(seen.get(n, ())), of_cultures=len(units),
                        soils=len(ss.get(n, set()) & set(DESIGN + ['50'])), of_soils=12))
    # classes
    sh = (Y / Y.sum(0)).mean(1)
    both = (Y > 0).any(1) & (X > 0).any(1)
    for k in sorted(set(c)):
        i = c == k
        cls.append(dict(mode=m, lipid_class=k, rows=int(i.sum()), in_soil_and_culture=int((i & both).sum()), soil_membrane_signal_pct=round(100 * float(sh[i].sum()), 3)))
    # archaeal references
    eth = np.array([bool(ETHER.search(k)) and k not in CORE for k in c])
    for u in np.nonzero(np.isin(lab, ARCH))[0]:
        x = X[:, u]
        arc.append(dict(mode=m, unit=z['units'][u], phylum=lab[u], lipids=int((x > 0).sum()), ether_lipids=int((eth & (x > 0)).sum()),
                        ether_signal_pct=round(100 * float(x[eth].sum() / max(x.sum(), 1e-300)), 3), ether_lipids_in_soil=int((eth & (x > 0) & (Y > 0).any(1)).sum())))
    summary[f'{m}_acyl_lipids_removed_from_archaea'] = int(((X[:, np.isin(lab, ARCH)] > 0).any(1) & ~eth).sum())
    # zeros: lipids present in at least one soil only
    anys = (Y > 0).any(1)
    for p in sorted(set(lab)):
        ref = (X[:, lab == p] > 0).any(1) & anys
        for j, so in enumerate(z['soils']):
            zer.append(dict(mode=m, phylum=p, soil=so, reference_lipids=int(ref.sum()), zero_in_this_soil=int((ref & (Y[:, j] == 0)).sum())))
write('standards.csv', std)
write('classes.csv', cls)
write('archaea.csv', arc)
write('zeros.csv', zer)
json.dump(summary, open(f'{out}/summary.json', 'w'), indent=1)
print(json.dumps(summary))
