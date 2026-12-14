#!/usr/bin/env python3
"""Triacylglycerol (TG) steps on the this study joint-aligned positive-mode table (LiSC t3/), read in place.

  tg.py sums    T3 OUT COMMIT   TG by sum composition over all rows (any tier, satellites included)
  tg.py ms2     T3 OUT COMMIT   chain losses of TG 48:3 [M+NH4]+ (m/z 818.7232) in soils and cultures
  tg.py network T3 OUT COMMIT   soil TG molecular network (nodes, edges, culture matches)

Common rules: TG = rows with annotations_pos.csv lipid_class TG; surfactant rows (analysis_pos/surfactant_scan/
exclude_rows.txt) and internal standards ('IS ' identity) out; soil values = soilfix/layer/soil_presence_long.csv
height_norm; the 12 design soils from analysis_pos/climgrass_meta.csv. Every output folder gets summary.json with the
code commit.

sums: each TG row gets a sum composition C:DB from its name (chains summed when the molecular species is given) or
  LipidSearch molecule; oxidised names (+O) are suffixed ' ox'. soil_tg.csv: summed height_norm per sum composition and
  design soil, plus the soil total (__total__); ref_tg.csv: mean height_norm per phylum over the analysis units;
  rows_tg.csv: the rows.
ms2: MS/MS with precursor 818.7232 +- 0.01 in fixed RT windows of fixed files (FILES below, chosen 4 Dec 2026 from the
  draft's dominant TG: three soils, the Actinomycetota culture with the best soil match, two units with the most TG 48:3);
  relative intensity of [M+NH4 - (RCOOH + NH3)]+ for 11 chains, and the top 8 ions.
network: nodes = TG rows (no '+O') in >= 6 design soils with a soil MS/MS spectrum (soilms2/npz: all soil-material
  files, precursor 5 ppm, RT 0.2 min; node spectrum = medoid by cosine); chains = losses C10-C24, DB 0-6, within
  0.01 Da, >= 10 % of the strongest; edges = modified cosine (matchms ModifiedCosineGreedy, 0.01) >= 0.7 with >= 4
  matched peaks, top 10 per node; atlas match = best cosine to culture spectra (analysis units) within 10 ppm and
  0.5 min.
"""
import csv
import glob
import json
import os
import re
import sys
from collections import defaultdict

import numpy as np

cmd, t3, out, commit = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
EXCL = set(open(f'{t3}/analysis_pos/surfactant_scan/exclude_rows.txt').read().split())
ROWS = {r['feature_id']: r for r in csv.DictReader(open(f'{t3}/step3r2/step3r_rows.csv'))}
META = {f"OE12-3-{r['sample_id']}POS": r for r in csv.DictReader(open(f'{t3}/analysis_pos/climgrass_meta.csv'))}
SOILS = sorted(META, key=lambda s: (META[s]['treatment'], s))
U = {r['unit']: r for r in csv.DictReader(open(f'{t3}/analysis_pos/units.csv'))}
INJ_UNIT = {i: u for u, r in U.items() for i in r['injections'].split(';')}
summary = {'step': f'tg_{cmd}', 'code_commit': commit}


def is_out(f):
    return f in EXCL or ROWS.get(f, {}).get('identity', '').startswith('IS ')


def tg_rows(keep_ox):
    tg = {}
    for r in csv.DictReader(open(f'{t3}/annot/merged/annotations_pos.csv')):
        nm = r['name'] or r['ls_molecule']
        if r['lipid_class'] == 'TG' and not is_out(r['feature_id']) and (keep_ox or '+O' not in (nm or '')):
            tg[r['feature_id']] = nm
    return tg


def soil_heights(keys):
    H, tot = defaultdict(dict), defaultdict(float)
    for r in csv.DictReader(open(f'{t3}/soilfix/layer/soil_presence_long.csv')):
        s, f = r['injection'], r['feature_id']
        if s not in META or is_out(f):
            continue
        v = float(r['height_norm'])
        tot[s] += v
        if f in keys:
            H[f][s] = v
    return H, tot


def write_soils():
    with open(f'{out}/soils.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['soil', 'climate', 'drought', 'treatment'])
        for s in SOILS:
            w.writerow([s, META[s]['climate'], META[s]['drought'], META[s]['treatment']])


CHAIN = re.compile(r'(?<![\d.])(\d+):(\d+)')


def sumcomp(name):
    if not name:
        return None
    m = re.search(r'\(([^)]*)\)', name)
    ch = [(int(a), int(b)) for a, b in CHAIN.findall(m.group(1) if m else name)]
    if not ch:
        return None
    c, d = (sum(x for x, _ in ch), sum(y for _, y in ch)) if len(ch) > 1 else ch[0]
    return f'TG {c}:{d}' + (' ox' if '+O' in name else '')


if cmd == 'sums':
    TG = {f: sumcomp(n) for f, n in tg_rows(keep_ox=True).items()}
    TG = {f: s for f, s in TG.items() if s}
    H, tot = soil_heights(TG)
    S = defaultdict(lambda: defaultdict(float))
    for f, d in H.items():
        for s, v in d.items():
            S[TG[f]][s] += v
    with open(f'{out}/soil_tg.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['sum_composition'] + SOILS)
        w.writerow(['__total__'] + [repr(tot[s]) for s in SOILS])
        for sc in sorted(S):
            w.writerow([sc] + [repr(S[sc][s]) for s in SOILS])
    uv = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader(open(f'{t3}/step3r2/step3r_presence_long.csv')):
        u = INJ_UNIT.get(r['injection'])
        if r['feature_id'] in TG and u:
            uv[TG[r['feature_id']]][u].append(float(r['height_norm']))
    ph = sorted({U[u]['phylum'] for u in U})
    n_unit = defaultdict(int)
    for u in U:
        n_unit[U[u]['phylum']] += 1
    with open(f'{out}/ref_tg.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['sum_composition'] + ph)
        for sc in sorted(uv):
            per = defaultdict(float)
            for u, v in uv[sc].items():
                per[U[u]['phylum']] += sum(v) / len(v)
            w.writerow([sc] + [repr(per[p] / n_unit[p]) for p in ph])
    with open(f'{out}/rows_tg.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['feature_id', 'mz', 'rt', 'satellite_of', 'adduct', 'sum_composition'])
        for f, sc in TG.items():
            r = ROWS.get(f, {})
            w.writerow([f, r.get('mz', ''), r.get('rt', ''), r.get('satellite_of', ''), r.get('adduct', ''), sc])
    write_soils()
    summary.update(tg_rows=len(TG), sum_compositions=len(S), reference_units=len(U))

elif cmd == 'ms2':
    from pyteomics import mzml
    PREC, TOL = 818.7232, 0.01
    NH3 = 17.026549
    FA = {'12:0': 200.1776, '14:0': 228.2089, '14:1': 226.1933, '15:0': 242.2246, '15:1': 240.2089, '16:0': 256.2402,
          '16:1': 254.2246, '17:0': 270.2559, '17:1': 268.2402, '18:1': 282.2559, '18:2': 280.2402}
    FILES = [('OE12-3-19POS', 22.5, 23.1), ('OE12-3-28POS', 22.5, 23.1), ('OE12-3-48POS', 22.5, 23.1),
             ('UV287-4POS', 22.5, 23.1), ('RN3POS', 21.5, 23.5), ('Nkorea-1POS', 21.5, 23.5)]
    root = '<SCRATCH_DIR>/sla_reprocess/mzml_corrected_full/POS'
    rows = []
    for name, lo, hi in FILES:
        path = glob.glob(f'{root}/*/{name}.mzML')[0]
        acc, n = {}, 0
        for s in mzml.read(path):
            if s.get('ms level') != 2:
                continue
            rt = float(s['scanList']['scan'][0]['scan start time'])
            pm = float(s['precursorList']['precursor'][0]['selectedIonList']['selectedIon'][0]['selected ion m/z'])
            if not (lo <= rt <= hi) or abs(pm - PREC) > TOL or len(s['intensity array']) == 0:
                continue
            n += 1
            it = s['intensity array'] / s['intensity array'].max()
            for m, v in zip(np.round(s['m/z array'], 2), it):
                acc[m] = acc.get(m, 0) + v
        tot = max(acc.values()) if acc else 1
        at = lambda x: max([v for m, v in acc.items() if abs(m - x) <= 0.02] or [0]) / tot * 100  # noqa: E731
        top = sorted(acc.items(), key=lambda kv: -kv[1])[:8]
        rows.append(dict(file=name, unit=INJ_UNIT.get(name, ''), phylum=U.get(INJ_UNIT.get(name, ''), {}).get('phylum', ''),
                         rt_window=f'{lo}-{hi}', n_spectra=n,
                         **{f'loss_{k}': round(at(PREC - v - NH3), 1) for k, v in FA.items()},
                         top_ions=';'.join(f'{m:.2f}={v / tot * 100:.0f}' for m, v in top)))
    with open(f'{out}/tg483_ms2.csv', 'w', newline='') as fo:
        w = csv.DictWriter(fo, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    summary.update(files=len(rows), precursor=PREC)

elif cmd == 'network':
    from matchms import Spectrum
    from matchms.similarity import CosineGreedy, ModifiedCosineGreedy
    NPZ = f'{t3}/soilms2/npz'
    TG = tg_rows(keep_ox=False)
    H, _ = soil_heights(TG)
    nodes = [f for f in TG if sum(1 for s in SOILS if H[f].get(s, 0) > 0) >= 6]

    def load(fn):
        d = np.load(f'{NPZ}/{fn}')
        return d['prec'], d['rt'], d['offs'], d['mz'], d['inten']

    soil_files = sorted(x for x in os.listdir(NPZ) if x.startswith('OE12-3-'))
    culture_files = sorted(x for x in os.listdir(NPZ) if x[:-4] in INJ_UNIT)

    def collect(files, targets, ppm, drt):
        tm = np.array([t[1] for t in targets])
        tr = np.array([t[2] for t in targets])
        order = np.argsort(tm)
        found = defaultdict(list)
        for fn in files:
            prec, rt, offs, mz, it = load(fn)
            for j in range(len(prec)):
                lo = np.searchsorted(tm[order], prec[j] * (1 - ppm * 1e-6))
                hi = np.searchsorted(tm[order], prec[j] * (1 + ppm * 1e-6))
                for k in order[lo:hi]:
                    if abs(rt[j] - tr[k]) <= drt:
                        a, b = offs[j], offs[j + 1]
                        found[targets[k][0]].append((fn[:-4], mz[a:b].copy(), it[a:b].astype(float).copy(), float(prec[j])))
        return found

    def spec(mz, it, pm):
        o = np.argsort(mz)
        return Spectrum(mz=mz[o], intensities=it[o], metadata={'precursor_mz': pm})

    cos = CosineGreedy(tolerance=0.01)
    soil_sp = collect(soil_files, [(f, float(ROWS[f]['mz']), float(ROWS[f]['rt'])) for f in nodes], 5, 0.2)
    node_spec = {}
    for f in nodes:
        L = soil_sp.get(f, [])
        if not L:
            continue
        S = [spec(m, i, p) for _, m, i, p in L[:60]]
        M = np.zeros((len(S), len(S)))
        for a in range(len(S)):
            for b in range(a + 1, len(S)):
                M[a, b] = M[b, a] = cos.pair(S[a], S[b])['score']
        best = int(np.argmax(M.mean(1))) if len(S) > 1 else 0
        node_spec[f] = (S[best], len(L), L[best][0])
    NH3 = 17.026549
    FA = {f'{c}:{db}': 12 * c + 1.007825032 * (2 * c - 2 * db) + 2 * 15.99491462 for c in range(10, 25) for db in range(7)}
    with open(f'{out}/nodes.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['feature_id', 'mz', 'rt', 'name', 'n_soil_spectra', 'spectrum_file', 'chains_ms2', 'chain_losses'] + SOILS)
        for f, (s, n, fn) in node_spec.items():
            pm = float(ROWS[f]['mz'])
            mz, it = s.peaks.mz, s.peaks.intensities
            hits = {}
            for k, m in FA.items():
                j = np.where(np.abs(mz - (pm - m - NH3)) <= 0.01)[0]
                if len(j):
                    hits[k] = float(it[j].max())
            mx = max(hits.values()) if hits else 0
            ch = sorted([k for k, v in hits.items() if v >= 0.1 * mx], key=lambda k: -hits[k])
            w.writerow([f, ROWS[f]['mz'], ROWS[f]['rt'], TG[f], n, fn, ';'.join(ch),
                        ';'.join(f'{k}={hits[k] / mx:.2f}' for k in ch)] + [repr(H[f].get(s_, 0.0)) for s_ in SOILS])
    ids = list(node_spec)
    mcos = ModifiedCosineGreedy(tolerance=0.01)
    E = defaultdict(list)
    for a in range(len(ids)):
        for b in range(a + 1, len(ids)):
            r = mcos.pair(node_spec[ids[a]][0], node_spec[ids[b]][0])
            sc, nm = float(r['score']), int(r['matches'])
            if sc >= 0.7 and nm >= 4:
                E[ids[a]].append((sc, ids[b], nm))
                E[ids[b]].append((sc, ids[a], nm))
    keep = set()
    for f, L in E.items():
        for sc, g, nm in sorted(L, reverse=True)[:10]:
            keep.add((min(f, g), max(f, g), round(sc, 4), nm))
    with open(f'{out}/edges.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['source', 'target', 'modified_cosine', 'matched_peaks'])
        w.writerows(sorted(keep))
    cul = collect(culture_files, [(f, float(ROWS[f]['mz']), float(ROWS[f]['rt'])) for f in ids], 10, 0.5)
    with open(f'{out}/atlas_match.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['feature_id', 'best_cosine', 'best_unit', 'best_phylum', 'phyla_cos07'])
        for f in ids:
            best, bu, ph7 = 0.0, '', set()
            for fn, m, i, p in cul.get(f, []):
                sc = float(cos.pair(node_spec[f][0], spec(m, i, p))['score'])
                u = INJ_UNIT[fn]
                if sc >= 0.7:
                    ph7.add(U[u]['phylum'])
                if sc > best:
                    best, bu = sc, u
            w.writerow([f, round(best, 3), bu, U[bu]['phylum'] if bu else '', ';'.join(sorted(ph7))])
    write_soils()
    summary.update(tg_rows=len(TG), nodes_in_6_soils=len(nodes), nodes_with_spectrum=len(ids), edges=len(keep),
                   soil_files=len(soil_files), culture_files=len(culture_files))
else:
    sys.exit(f'unknown command {cmd}')

json.dump(summary, open(f'{out}/summary.json', 'w'), indent=1)
print(json.dumps(summary))
