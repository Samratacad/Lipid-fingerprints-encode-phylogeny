"""Negative mode: signal totals per unit, lyso chains per unit, names of membrane rows (DECISIONS.md R1, R2, R6).
  unit_totals.csv  unit, phylum, batch, all per-mg signal, rows present, and per-mg signal per class
  row_phylum.csv   membrane, lyso and CL rows: units with the row and summed per-mg per phylum
  lyso_units.csv   lyso rows: per-mg and chain weights (anion intensity) per unit
  row_names.csv    annotation of those rows
Usage: neg_units.py OUT COMMIT"""
import bisect, csv, json, sys
from collections import Counter, defaultdict
import numpy as np
out, commit = sys.argv[1:3]
T = '<WORK_DIR>/sla_reprocess/t3neg/'
H, C, O = 1.00782503207, 12.0, 15.99491461956
H2O, MH, TOL = 2 * H + O, 1.00727646688, 0.006
ADD = (-44.99820, -59.01385, -34.96940)                      # formate, acetate, chloride (as negchains.py)
EL = dict(C=C, H=H, O=O, N=14.0030740048, P=30.97376163)
mono = lambda **k: sum(EL[e] * n for e, n in k.items())        # noqa: E731
HEAD = {'LPE': mono(C=5, H=14, N=1, O=6, P=1), 'LPC': mono(C=8, H=20, N=1, O=6, P=1), 'LPG': mono(C=6, H=15, O=8, P=1),
        'LPI': mono(C=9, H=19, O=11, P=1), 'LPS': mono(C=6, H=14, N=1, O=8, P=1), 'LPA': mono(C=3, H=9, O=6, P=1)}
OFF = {c: (ADD if c == 'LPC' else (MH,)) for c in HEAD}        # neutral M = precursor + offset; lyso M = head + FA - H2O
CH = [(n, d) for n in range(10, 27) for d in range(7) if d <= (n - 2) // 2]
FA = np.array([C * n + H * (2 * n - 2 * d) + 2 * O for n, d in CH])
DIACYL = {'PE', 'PC', 'PG', 'BMP', 'PI', 'PS', 'PA', 'MGDG', 'DGDG', 'SQDG', 'Glycerophospholipid', 'Glycerophospholipids'}
WANT = DIACYL | set(HEAD) | {'CL'}

EX = set(open(T + 'analysis_neg/surfactant_scan/exclude_rows_with_section13.txt').read().split())
ROWS = {r['feature_id']: r for r in csv.DictReader(open(T + 'step3r/step3r_rows.csv'))}
ANN = {r['feature_id']: r for r in csv.DictReader(open(T + 'annot/merged/annotations_neg.csv'))}
keep = {f for f, r in ROWS.items() if f not in EX and not r.get('identity', '').startswith('IS ')
        and ANN.get(f, {}).get('tier') != 'internal standard'}
cls = {f: ANN[f]['lipid_class'] for f in keep if ANN.get(f, {}).get('lipid_class') in WANT}
USED = {r['unit']: r for r in csv.DictReader(open(T + 'analysis_neg/enrichment_v2/units_used.csv'))}
UN = {r['unit']: r for r in csv.DictReader(open(T + 'analysis_neg/units.csv'))}
iu = {i: u for u, r in UN.items() for i in r['injections'].split(';')}

V = defaultdict(list)
for r in csv.DictReader(open(T + 'step3r/step3r_presence_long.csv')):
    u = iu.get(r['injection'])
    if u in USED and r['feature_id'] in keep:
        V[(r['feature_id'], u)].append(float(r['height_norm']))
PM = {(f, u): np.mean(v) / (float(USED[u]['standard_factor']) * float(USED[u]['dry_mass_mg'])) for (f, u), v in V.items()}
tot, nrow, bycls, rp = Counter(), Counter(), defaultdict(Counter), defaultdict(lambda: [0, 0.0])
for (f, u), v in PM.items():
    tot[u] += v; nrow[u] += 1
    if f in cls:
        bycls[u][cls[f]] += v
        e = rp[(f, USED[u]['phylum'])]; e[0] += 1; e[1] += v
CL = sorted(WANT)
w = csv.writer(open(f'{out}/unit_totals.csv', 'w'), lineterminator='\n')
w.writerow(['unit', 'phylum', 'batch', 'rows_present', 'all_signal'] + CL)
for u in sorted(USED):
    w.writerow([u, USED[u]['phylum'], UN[u]['batch'], nrow[u], repr(float(tot[u]))] + [repr(float(bycls[u][c])) for c in CL])
w = csv.writer(open(f'{out}/row_phylum.csv', 'w'), lineterminator='\n')
w.writerow(['row', 'lipid_class', 'phylum', 'units_with_row', 'sum_per_mg'])
for (f, p), (n, s) in sorted(rp.items()):
    w.writerow([f, cls[f], p, n, repr(float(s))])
w = csv.writer(open(f'{out}/row_names.csv', 'w'), lineterminator='\n')
K = ['tier', 'source', 'name', 'ls_molecule', 'ls_grade', 'mzmine_name']
w.writerow(['row', 'mz', 'rt', 'lipid_class'] + K)
for f in sorted(cls):
    w.writerow([f, ROWS[f]['mz'], ROWS[f]['rt'], cls[f]] + [ANN[f][k] for k in K])

ids = sorted(ROWS, key=lambda f: float(ROWS[f]['mz'])); rm = [float(ROWS[f]['mz']) for f in ids]; rt = [float(ROWS[f]['rt']) for f in ids]
W, scans = defaultdict(Counter), Counter()
for i, u in sorted(iu.items()):
    if u not in USED:
        continue
    z = np.load(f'{T}chainms2/npz/{i}.npz'); P, R, OF, M, I = (z[k] for k in ('prec', 'rt', 'offs', 'mz', 'inten'))
    for s in range(len(P)):
        best, bd = None, 0.3
        for k in range(bisect.bisect_left(rm, P[s] * (1 - 1e-5)), bisect.bisect_right(rm, P[s] * (1 + 1e-5))):
            if abs(rt[k] - R[s]) <= bd:
                best, bd = ids[k], abs(rt[k] - R[s])
        if best is None or cls.get(best) not in HEAD:
            continue
        c = cls[best]; scans[(best, u)] += 1
        mz, it = M[OF[s]:OF[s + 1]], I[OF[s]:OF[s + 1]].astype(float) ** 2
        for off in OFF[c]:
            for k in np.where(np.abs(P[s] + off - HEAD[c] + H2O - FA) <= 0.008)[0]:
                hit = np.abs(mz - (FA[k] - MH)) <= TOL
                if hit.any():
                    W[(best, u)][f'{CH[k][0]}:{CH[k][1]}'] += float(it[hit].max())
w = csv.writer(open(f'{out}/lyso_units.csv', 'w'), lineterminator='\n')
w.writerow(['row', 'lipid_class', 'unit', 'phylum', 'per_mg', 'scans', 'chain_weights'])
for (f, u), v in sorted(PM.items()):
    if cls.get(f) in HEAD:
        w.writerow([f, cls[f], u, USED[u]['phylum'], repr(float(v)), scans[(f, u)], ';'.join(f'{a}={b:.6g}' for a, b in W[(f, u)].most_common())])
json.dump(dict(commit=commit, rows_kept=len(keep), class_rows=len(cls), units=len(USED)), open(f'{out}/neg_units.json', 'w'))
print(len(keep), len(cls), len(USED))
