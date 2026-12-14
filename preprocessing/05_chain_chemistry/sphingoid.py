"""Positive mode: sphingoid bases of Cer, HexCer and SM rows on per-injection MS/MS of the corrected mzML (DECISIONS.md R13).
Usage: sphingoid.py OUT COMMIT"""
import bisect, csv, glob, json, os, sys
from collections import Counter, defaultdict
from multiprocessing import Pool
import numpy as np
from pyteomics import mzml
out, commit = sys.argv[1:3]
T = '<WORK_DIR>/sla_reprocess/t3/'
H, C, O, N, PP = 1.00782503207, 12.0, 15.99491461956, 14.0030740048, 30.97376163
H2O, PR = 2 * H + O, 1.00727646688
EXTRA = {'Cer': 0.0, 'HexCer': 6 * C + 10 * H + 5 * O, 'SM': 5 * C + 12 * H + N + 3 * O + PP}
KIND = {'Cer': 'Cer', 'Ceramide': 'Cer', 'HexCer': 'HexCer', 'GlcCer': 'HexCer', 'SM': 'SM'}
BASE = [(t, n, d, C * n + H * (2 * n + 3 - 2 * d) + N + O * (2 + (t == 't'))) for t, ds in (('t', (0, 1)), ('d', (0, 1, 2)))
        for n in range(14, 20) for d in ds]                  # t first: preferred when both fit
ACYL = [(f'{n}:{d}' + (';O' if o else ''), C * n + H * (2 * n - 2 * d) + O * (2 + o)) for o in (0, 1) for n in range(12, 31) for d in range(3)]
AM = np.array([a[1] for a in ACYL])
SHIFT = {'target': 0.0, 'decoy+0.03': 0.03, 'decoy-0.03': -0.03}
EX = set(open(T + 'analysis_pos/surfactant_scan/exclude_rows.txt').read().split())
ROWS = {r['feature_id']: r for r in csv.DictReader(open(T + 'step3r2/step3r_rows.csv'))}
ANN = {r['feature_id']: (KIND[r['lipid_class']], r['tier']) for r in csv.DictReader(open(T + 'annot/merged/annotations_pos.csv'))
       if r['lipid_class'] in KIND and r['tier'] != 'internal standard'}
ANN = {f: a for f, a in ANN.items() if f in ROWS and f not in EX and not ROWS[f].get('identity', '').startswith('IS ')}
ids = sorted(ROWS, key=lambda f: float(ROWS[f]['mz'])); rm = [float(ROWS[f]['mz']) for f in ids]; rt = [float(ROWS[f]['rt']) for f in ids]
PH = {i: r['phylum'] for r in csv.DictReader(open(T + 'analysis_pos/units.csv')) for i in r['injections'].split(';')}
MZ = {os.path.basename(p)[:-5]: p for p in glob.glob('<SCRATCH_DIR>/sla_reprocess/mzml_corrected_full/POS/**/*.mzML', recursive=True)}


def calls(mz, it, prec, kind, shift):
    """{(base, acyl): base-ion intensity} of one spectrum."""
    top, got = it.max(), {}

    def ion(m):
        k = np.abs(mz - (m + shift)) <= 0.005
        v = it[k].max() if k.any() else 0.0
        return v if v >= 0.01 * top else 0.0
    for t, n, d, B in BASE:
        i1, i2 = ion(B + PR - H2O), ion(B + PR - 2 * H2O)
        if not i2 or (t == 't' and not i1):
            continue
        for lost in ((0.0, H2O) if kind != 'SM' else (0.0,)):
            fa = prec - PR + lost - EXTRA[kind] - B + H2O
            k = int(np.argmin(np.abs(AM - fa)))
            if abs(AM[k] - fa) <= 0.008:
                got[(f'{t}{n}:{d}', ACYL[k][0])] = float(i1 + i2)
                break
    if any(b[0] == 't' for b, _ in got):
        got = {k: v for k, v in got.items() if k[0][0] == 't'}
    return got


def one(i):
    res, seen = [], Counter()
    with mzml.MzML(MZ[i], read_schema=False) as rd:
        for s in rd:
            if s.get('ms level') != 2:
                continue
            p = float(s['precursorList']['precursor'][0]['selectedIonList']['selectedIon'][0]['selected ion m/z'])
            sst = s['scanList']['scan'][0]['scan start time']
            t = float(sst) / 60 if 'second' in (getattr(sst, 'unit_info', 'minute') or 'minute') else float(sst)
            best, bd = None, 0.3
            for k in range(bisect.bisect_left(rm, p * (1 - 1e-5)), bisect.bisect_right(rm, p * (1 + 1e-5))):
                if abs(rt[k] - t) <= bd:
                    best, bd = ids[k], abs(rt[k] - t)
            if best not in ANN:
                continue
            mz, it = np.asarray(s['m/z array'], float), np.asarray(s['intensity array'], float)
            if not len(mz):
                continue
            seen[best] += 1
            for lab, sh in SHIFT.items():
                for (b, a), v in calls(mz, it, p, ANN[best][0], sh).items():
                    res.append((lab, best, b, a, v))
    return i, seen, res


if __name__ == '__main__':
    scans, hit = Counter(), defaultdict(lambda: [0, 0.0])
    with Pool(16) as pool:
        for i, seen, res in pool.imap_unordered(one, sorted(PH)):
            for f, n in seen.items():
                scans[(f, PH[i])] += n
            for lab, f, b, a, v in res:
                e = hit[(lab, f, PH[i], b, a)]; e[0] += 1; e[1] += v
    best = {}
    for (lab, f, p, b, a), (n, v) in hit.items():
        if v > best.get((lab, f, p), (0,))[0]:
            best[(lab, f, p)] = (v, b, a, n)
    w = csv.writer(open(f'{out}/sphingoid_rows.csv', 'w'), lineterminator='\n')
    w.writerow(['set', 'row', 'kind', 'tier', 'phylum', 'scans', 'base', 'acyl', 'scans_with_base', 'resolved'])
    sp = defaultdict(set)
    for (lab, f, p), (v, b, a, n) in sorted(best.items()):
        w.writerow([lab, f, *ANN[f], p, scans[(f, p)], b, a, n, int(n >= 2)])
        if n >= 2:
            sp[(lab, p)].add((ANN[f][0], b, a))
    S = {p: dict(rows_with_scans=sum(1 for (f, q) in scans if q == p), scans=sum(n for (f, q), n in scans.items() if q == p),
                 **{lab: len(sp[(lab, p)]) for lab in SHIFT}, by_class=dict(Counter(k for k, _, _ in sp[('target', p)])),
                 by_base=dict(Counter(b for _, b, _ in sp[('target', p)]))) for p in sorted(set(PH.values()))}
    json.dump(dict(commit=commit, sphingolipid_rows=len(ANN), phyla=S), open(f'{out}/sphingoid.json', 'w'), indent=1)
    print(json.dumps(S, indent=1))
