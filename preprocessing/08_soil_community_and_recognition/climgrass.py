#!/usr/bin/env python3
"""ClimGrass steps that read the joint-aligned table through the upstream estimator module.

Both commands run t3_climgrass.py from its first line up to its '# ---...--- estimators' marker in this process, so
every matrix is exactly this study's; nothing after the marker runs. Arguments after OUT are the 12 t3_climgrass inputs.

  climgrass.py bundle OUT COMMIT <12 args>
      E5u input bundle (OUT/bundle.npz) on the §26 baseline, the fields of t3_final_climgrass.py's BAYES_DUMP
      (no prey correction, so Xq = X; folds = t3_climgrass's StratifiedGroupKFold with its SEED). Gate printed and
      stored: E5 group shares (signal, per mg), mean of the 12 soils. Run without CG_EXCLUDE (the §26 baseline).
  climgrass.py table OUT COMMIT <12 args>
      Soil lipid table of the drought tests: rows.csv (every C2 lipid in >= 1 design soil and >= 1 reference unit,
      S_all, with in_fp = fingerprint set S_fp, annotation, enriched phyla and soil height_norm), totals.csv (per soil,
      summed height_norm of all soil rows without surfactant and internal-standard rows), soils.csv.
      Run with CG_EXCLUDE = the surfactant list (joint-aligned build settings, T12).
"""
import csv
import json
import os
import sys

cmd, out, commit, args = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
script = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'upstream', 't3_climgrass.py')
src = open(script).read()
marker = '# ------------------------------------------------------------------ estimators'
assert src.count(marker) == 1, 'estimators marker not found exactly once'
head, tail = src.split(marker)
sys.argv = [script] + args
ns = {'__name__': 't3_climgrass_head', '__file__': script}
exec(compile(head, script, 'exec'), ns)

import numpy as np  # noqa: E402

os.makedirs(out, exist_ok=True)
summary = {'step': cmd, 'code_commit': commit, 'cg_exclude': os.environ.get('CG_EXCLUDE', '')}

if cmd == 'bundle':
    assert not os.environ.get('CG_EXCLUDE'), 'the bundle is the §26 baseline: run without CG_EXCLUDE'
    fk = tail[tail.index('def fit_kl('):]
    exec(compile(fk[:fk.index('\ndef ', 1)], script, 'exec'), ns)
    from sklearn.model_selection import StratifiedGroupKFold
    S_all, units, lab, genus = ns['S_all'], ns['units'], ns['lab'], ns['genus']
    XM, YM, C2, soils, META, GRP = ns['XM'], ns['YM'], ns['C2'], ns['soils'], ns['META'], ns['GRP']
    Bs, Braw = ns['fit_kl'](XM[S_all], YM[S_all])
    fold = np.full(len(units), -1)
    for f_, (_, te_) in enumerate(StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=ns['SEED']).split(
            np.arange(len(units)), lab, [genus[u] for u in units])):
        fold[te_] = f_
    np.savez_compressed(f'{out}/bundle.npz', X=XM[S_all].astype(np.float64), Xq=XM[S_all].astype(np.float64),
                        Y=YM[S_all].astype(np.float64), bg=ns['HS'].mean(1)[S_all], rows=np.array([C2[i] for i in S_all]),
                        units=np.array(units), lab=lab, group=np.array([GRP[p] for p in lab]),
                        genus=np.array([genus[u] for u in units]), fold=fold, fstd_ref=ns['fstd_ref'], mg=ns['mg'],
                        soils=np.array(soils), treatment=np.array([META[s]['treatment'] for s in soils]),
                        weight_g=np.array([float(META[s]['weight_g']) for s in soils]), e5_sig=Bs, e5_bio=Braw,
                        groups=np.array(ns['GROUPS']), phyla=np.array(ns['phyla']), pol=np.array(ns['POL']))
    G = ns['GROUPS']
    grp = np.array([GRP[p] for p in lab])

    def gsh(B):
        o = np.array([[B[grp == g, s].sum() for g in G] for s in range(B.shape[1])])
        return {g: round(float(v), 2) for g, v in zip(G, 100 * (o / o.sum(1, keepdims=True)).mean(0))}
    summary.update(lipids=len(S_all), units=len(units), soils=len(soils), gate_e5_signal=gsh(Bs), gate_e5_biomass=gsh(Braw))

elif cmd == 'table':
    assert os.environ.get('CG_EXCLUDE'), 'set CG_EXCLUDE to the surfactant exclude list'
    C2, HS, soils, phyla, pix = ns['C2'], ns['HS'], ns['soils'], ns['phyla'], ns['pix']
    S_all, S_fp, Mfull, ANN, ROWS, EXCL, META = (ns[k] for k in ('S_all', 'S_fp', 'Mfull', 'ANN', 'ROWS', 'EXCL', 'META'))
    fp = set(int(i) for i in S_fp)
    with open(f'{out}/rows.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['feature_id', 'in_fp', 'lipid_class', 'name', 'ls_molecule', 'ms2_class', 'tier', 'enriched_phyla'] + soils)
        for i in S_all:
            a = ANN.get(C2[i], {})
            w.writerow([C2[i], int(i in fp), a.get('lipid_class', ''), a.get('name', ''), a.get('ls_molecule', ''),
                        a.get('ms2_class', ''), a.get('tier', ''), ';'.join(p for p in phyla if Mfull[pix[p], i])]
                       + [repr(float(v)) for v in HS[i]])
    six = {s: k for k, s in enumerate(soils)}
    tot, n = np.zeros(len(soils)), np.zeros(len(soils), int)
    for r in csv.DictReader(open(args[5])):
        s, f = r['injection'], r['feature_id']
        if s not in six or f in EXCL or ROWS.get(f, {}).get('identity', '').startswith('IS '):
            continue
        tot[six[s]] += float(r['height_norm'])
        n[six[s]] += 1
    with open(f'{out}/totals.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['soil', 'total_height_norm', 'n_rows'])
        for s in soils:
            w.writerow([s, repr(float(tot[six[s]])), int(n[six[s]])])
    with open(f'{out}/soils.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['soil', 'climate', 'drought', 'treatment'])
        for s in soils:
            w.writerow([s, META[s]['climate'], META[s]['drought'], META[s]['treatment']])
    summary.update(s_all=len(S_all), s_fp=len(S_fp), soils=len(soils), surfactant_rows_excluded=len(EXCL),
                   c2_share_of_soil_total_pct=[round(float(v), 2) for v in 100 * HS[S_all].sum(0) / tot])
else:
    sys.exit(f'unknown command {cmd}')

json.dump(summary, open(f'{out}/summary.json', 'w'), indent=1)
print(json.dumps(summary))
