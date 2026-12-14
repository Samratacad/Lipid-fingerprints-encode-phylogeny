#!/usr/bin/env python3
"""Molecular network of the core soil lipidome (compounds in all 12 ClimGrass design soils), this study joint table read in place.

  network.py core  T3 OUT COMMIT [THREADS]   compounds in all 12 ClimGrass soils (soil MS/MS)
  network.py atlas T3 OUT COMMIT [THREADS]   every C2 row of the atlas (culture MS/MS); see atlas section below

Rules in study protocol (Core soil lipidome network). Compounds: analysis_pos/soil_compounds (one entry per molecule),
soils_present == 12, representative row not a surfactant. Node spectrum: medoid (cosine) of the first 60 soil-material
MS/MS spectra (soilms2/npz, files OE12-3-*, sorted) within 5 ppm and 0.2 min of the representative row. Edges: matchms
ModifiedCosineGreedy 0.01 Da, score >= 0.7, >= 6 matched peaks, mutual top 10, components cut at the weakest edge to
<= 100 nodes.
Outputs: nodes.csv (compound, rep_row, m/z, RT, class, name, tier, MS/MS status, phyla, n soil spectra, per-soil
signal of all member rows), edges.csv, soils.csv, summary.json.
"""
import csv
import gzip
import json
import os
import sys
from collections import defaultdict
from multiprocessing import Pool

import numpy as np

cmd, t3, out, commit = sys.argv[1:5]
threads = int(sys.argv[5]) if len(sys.argv) > 5 else 4
assert cmd in ('core', 'atlas'), f'unknown command {cmd}'
os.makedirs(out, exist_ok=True)
A = f'{t3}/analysis_pos'
NPZ = f'{t3}/soilms2/npz'
EXCL = set(open(f'{A}/surfactant_scan/exclude_rows.txt').read().split())
META = {f"OE12-3-{r['sample_id']}POS": r for r in csv.DictReader(open(f'{A}/climgrass_meta.csv'))}
SOILS = sorted(META, key=lambda s: (META[s]['treatment'], s))


def _components(edges, nodes):
    adj = defaultdict(set)
    for a, b, *_ in edges:
        adj[a].add(b)
        adj[b].add(a)
    seen, out_ = set(), []
    for n_ in nodes:
        if n_ in seen:
            continue
        st, cc = [n_], set()
        while st:
            x = st.pop()
            if x in cc:
                continue
            cc.add(x)
            st.extend(adj[x] - cc)
        seen |= cc
        out_.append(cc)
    return out_


def topk_union_cap(raw, n_nodes, k=10, cap=100):
    """Mutual top-k edges; then edges are added from the strongest down and an edge that would join two families into
    one larger than cap is left out (union-find). Same cap as GNPS, fast enough for the whole atlas."""
    nb = defaultdict(list)
    for a, b, s_, m in raw:
        nb[a].append((s_, b))
        nb[b].append((s_, a))
    top = {a: {b for _, b in sorted(L, reverse=True)[:k]} for a, L in nb.items()}
    E = sorted([(a, b, s_, m) for a, b, s_, m in raw if b in top.get(a, ()) and a in top.get(b, ())], key=lambda e: -e[2])
    parent, size = list(range(n_nodes)), [1] * n_nodes

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    kept = []
    for e in E:
        ra, rb = find(e[0]), find(e[1])
        if ra == rb:
            kept.append(e)
        elif size[ra] + size[rb] <= cap:
            parent[rb] = ra
            size[ra] += size[rb]
            kept.append(e)
    return kept


def topk_and_cap(raw, n_nodes, k=10, cap=100):
    """Mutual top-k edges, then cut the weakest edge of any component above cap nodes (GNPS style). Components are
    recomputed after each round; only edges inside oversized components are touched."""
    nb = defaultdict(list)
    for a, b, s_, m in raw:
        nb[a].append((s_, b))
        nb[b].append((s_, a))
    top = {a: {b for _, b in sorted(L, reverse=True)[:k]} for a, L in nb.items()}
    E = [(a, b, s_, m) for a, b, s_, m in raw if b in top.get(a, ()) and a in top.get(b, ())]
    while True:
        big = [cc for cc in _components(E, range(n_nodes)) if len(cc) > cap]
        if not big:
            return E
        drop = set()
        for cc in big:
            inner = [e for e in E if e[0] in cc and e[1] in cc]
            drop.add(min(inner, key=lambda e: e[2]))
        E = [e for e in E if e not in drop]


# ============================================================================================== atlas network
# Rules: study protocol (Atlas molecular network). Nodes: C2 rows (surfactants, internal standards out). Node spectrum:
# medoid (binned cosine, 0.02 Da) of up to 30 culture spectra within 10 ppm / 0.2 min. Candidates: binned fragment and
# neutral-loss cosine, 30 best per node with score >= 0.5; edges: exact ModifiedCosineGreedy >= 0.7, >= 6 peaks,
# mutual top 10, components <= 100. Presence per phylum: units carrying the row and mean per-mg abundance.
BIN = 0.02


def _bins(mz, it):
    k = np.floor(mz / BIN).astype(np.int64)
    d = defaultdict(float)
    for a, b in zip(k, it):
        d[a] += b
    return d


def _medoid(args):
    key, specs = args
    if len(specs) == 1:
        return key, 0
    B = [_bins(m, i) for m, i, _ in specs]
    keys = sorted(set().union(*B))
    ix = {k: j for j, k in enumerate(keys)}
    M = np.zeros((len(B), len(keys)))
    for r, d in enumerate(B):
        for k, v in d.items():
            M[r, ix[k]] = v
    M /= np.maximum(np.linalg.norm(M, axis=1, keepdims=True), 1e-12)
    C = M @ M.T
    return key, int(np.argmax(C.mean(1)))


def _exact(pairs):
    from matchms.similarity import ModifiedCosineGreedy
    mc = ModifiedCosineGreedy(tolerance=0.01)
    res = []
    for a, b in pairs:
        r = mc.pair(mk(*ANODE[a]), mk(*ANODE[b]))
        if float(r['score']) >= 0.7 and int(r['matches']) >= 6:
            res.append((a, b, float(r['score']), int(r['matches'])))
    return res


def mk(m, i, p):
    from matchms import Spectrum
    o = np.argsort(m)
    return Spectrum(mz=m[o], intensities=i[o], metadata={'precursor_mz': p})


def run_atlas():
    global ANODE
    import scipy.sparse as sp
    ROWS = {r['feature_id']: r for r in csv.DictReader(open(f'{t3}/step3r2/step3r_rows.csv'))}
    C2 = [r['feature_id'] for r in csv.DictReader(open(f'{t3}/step3r2/tiers.csv')) if r['tier_C2'] == '1'
          and r['feature_id'] not in EXCL and not ROWS[r['feature_id']]['identity'].startswith('IS ')]
    U = {r['unit']: r for r in csv.DictReader(open(f'{A}/units.csv'))}
    inj_unit = {i: u for u, r in U.items() for i in r['injections'].split(';')}
    tm = np.array([float(ROWS[f]['mz']) for f in C2])
    tr = np.array([float(ROWS[f]['rt']) for f in C2])
    order = np.argsort(tm)
    tms = tm[order]
    specs = defaultdict(list)
    files = sorted(x for x in os.listdir(NPZ) if x[:-4] in inj_unit)
    for fn in files:
        d = np.load(f'{NPZ}/{fn}')
        prec, rt, offs, mz, it = d['prec'], d['rt'], d['offs'], d['mz'], d['inten']
        for j in range(len(prec)):
            lo = np.searchsorted(tms, prec[j] * (1 - 10e-6))
            hi = np.searchsorted(tms, prec[j] * (1 + 10e-6))
            for k in order[lo:hi]:
                if abs(rt[j] - tr[k]) <= 0.2 and len(specs[k]) < 30:
                    a, b = offs[j], offs[j + 1]
                    specs[k].append((mz[a:b].copy(), it[a:b].astype(float).copy(), float(prec[j])))
    keys = sorted(specs)
    with Pool(threads) as pool:
        med = dict(pool.map(_medoid, [(k, specs[k]) for k in keys], chunksize=200))
    ANODE = {i: specs[k][med[k]] for i, k in enumerate(keys)}
    n = len(keys)
    # binned fragment and neutral-loss matrices
    fr, fc, fv, lr, lc, lv = [], [], [], [], [], []
    for i in range(n):
        m, v, p = ANODE[i]
        for k, x in _bins(m, v).items():
            fr.append(i); fc.append(k); fv.append(x)
        keep = m < p - 1.0
        for k, x in _bins(p - m[keep], v[keep]).items():
            lr.append(i); lc.append(k); lv.append(x)
    def norm(r, c, v):
        M = sp.csr_matrix((v, (r, c)), shape=(n, max(c) + 1 if c else 1))
        nrm = np.sqrt(np.asarray(M.multiply(M).sum(1)).ravel())
        return sp.diags(1 / np.maximum(nrm, 1e-12)) @ M
    F, L = norm(fr, fc, fv), norm(lr, lc, lv)
    cand = set()
    for s0 in range(0, n, 1000):
        S = (F[s0:s0 + 1000] @ F.T).maximum(L[s0:s0 + 1000] @ L.T).tocsr()
        for r in range(S.shape[0]):
            a = s0 + r
            row = S.getrow(r)
            idx, val = row.indices, row.data
            sel = (val >= 0.5) & (idx != a)
            idx, val = idx[sel], val[sel]
            for b in idx[np.argsort(-val)[:30]]:
                cand.add((min(a, int(b)), max(a, int(b))))
    cand = sorted(cand)
    chunks = [cand[i:i + 2000] for i in range(0, len(cand), 2000)]
    with Pool(threads) as pool:
        raw = [e for L_ in pool.map(_exact, chunks) for e in L_]
    E = topk_union_cap(raw, n)
    # presence per phylum (analysis units, per mg)
    USED = {r['unit']: r for r in csv.DictReader(open(f'{A}/enrichment_v2/units_used.csv'))}
    row_node = {C2[k]: i for i, k in enumerate(keys)}
    V = defaultdict(list)
    for r in csv.DictReader(open(f'{t3}/step3r2/step3r_presence_long.csv')):
        i = row_node.get(r['feature_id'])
        u = inj_unit.get(r['injection'])
        if i is not None and u in USED:
            V[(i, u)].append(float(r['height_norm']))
    n_units = defaultdict(int)
    for u in USED:
        n_units[USED[u]['phylum']] += 1
    per = defaultdict(lambda: [0, 0.0])
    for (i, u), v in V.items():
        ph = USED[u]['phylum']
        per[(i, ph)][0] += 1
        per[(i, ph)][1] += (sum(v) / len(v)) / (float(USED[u]['standard_factor']) * float(USED[u]['dry_mass_mg']))
    ANN = {r['feature_id']: r for r in csv.DictReader(open(f'{t3}/annot/merged/annotations_pos.csv'))}
    BM = {r['feature_id']: r for r in csv.DictReader(open(f'{A}/atlas/atlas_pos_new.csv'))}
    with open(f'{out}/nodes.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['node', 'feature_id', 'mz', 'rt', 'lipid_class', 'name', 'tier', 'biomarker_phylum', 'biomarker_method',
                    'n_culture_spectra'])
        for i, k in enumerate(keys):
            f = C2[k]
            a, b = ANN.get(f, {}), BM.get(f, {})
            w.writerow([i, f, ROWS[f]['mz'], ROWS[f]['rt'], a.get('lipid_class', ''), a.get('name', ''), a.get('tier', ''),
                        b.get('phylum', ''), b.get('method', ''), len(specs[k])])
    with open(f'{out}/edges.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['source', 'target', 'modified_cosine', 'matched_peaks'])
        for a, b, s_, m in sorted(E):
            w.writerow([a, b, round(s_, 4), m])
    with open(f'{out}/node_phyla.csv', 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['node', 'phylum', 'units_with_row', 'units_in_phylum', 'mean_per_mg'])
        for (i, ph), (c, v) in sorted(per.items()):
            w.writerow([i, ph, c, n_units[ph], repr(v / n_units[ph])])
    summary = {'step': 'network_atlas', 'code_commit': commit, 'c2_rows': len(C2), 'nodes_with_spectrum': n,
               'culture_files': len(files), 'candidates': len(cand), 'edges_exact': len(raw), 'edges': len(E)}
    json.dump(summary, open(f'{out}/summary.json', 'w'), indent=1)
    print(json.dumps(summary))


if cmd == 'atlas':
    run_atlas()
    sys.exit(0)
members = defaultdict(list)
for r in csv.DictReader(open(f'{A}/soil_compounds/soil_rows_to_compounds.csv')):
    members[r['compound']].append(r['row'])
comp = {r['compound']: r for r in csv.DictReader(open(f'{A}/soil_compounds/soil_compounds.csv'))
        if r['soils_present'] == '12' and r['rep_row'] not in EXCL}
status = {}
with gzip.open(f'{A}/soil_compound_ms2/compound_ms2_status.csv.gz', 'rt') as fh:
    for r in csv.DictReader(fh):
        if r['compound'] in comp:
            status[r['compound']] = r
row_comp = {m: c for c in comp for m in members[c]}
H = defaultdict(lambda: defaultdict(float))
tot = defaultdict(float)
for r in csv.DictReader(open(f'{t3}/soilfix/layer/soil_presence_long.csv')):
    s = r['injection']
    if s not in META:
        continue
    c = row_comp.get(r['feature_id'])
    if c is not None:
        H[c][s] += float(r['height_norm'])

ids = list(comp)
tm = np.array([float(comp[c]['mz']) for c in ids])
tr = np.array([float(comp[c]['rt']) for c in ids])
order = np.argsort(tm)
spec_list = defaultdict(list)
for fn in sorted(x for x in os.listdir(NPZ) if x.startswith('OE12-3-')):
    d = np.load(f'{NPZ}/{fn}')
    prec, rt, offs, mz, it = d['prec'], d['rt'], d['offs'], d['mz'], d['inten']
    for j in range(len(prec)):
        lo = np.searchsorted(tm[order], prec[j] * (1 - 5e-6))
        hi = np.searchsorted(tm[order], prec[j] * (1 + 5e-6))
        for k in order[lo:hi]:
            if abs(rt[j] - tr[k]) <= 0.2 and len(spec_list[ids[k]]) < 60:
                a, b = offs[j], offs[j + 1]
                spec_list[ids[k]].append((mz[a:b].copy(), it[a:b].astype(float).copy(), float(prec[j])))


def mk(m, i, p):
    from matchms import Spectrum
    o = np.argsort(m)
    return Spectrum(mz=m[o], intensities=i[o], metadata={'precursor_mz': p})


def medoid(c):
    from matchms.similarity import CosineGreedy
    S = [mk(*x) for x in spec_list[c]]
    if len(S) == 1:
        return c, 0, len(S)
    cos = CosineGreedy(tolerance=0.01)
    M = np.zeros((len(S), len(S)))
    for a in range(len(S)):
        for b in range(a + 1, len(S)):
            M[a, b] = M[b, a] = cos.pair(S[a], S[b])['score']
    return c, int(np.argmax(M.mean(1))), len(S)


with_spec = [c for c in ids if spec_list[c]]
with Pool(threads) as pool:
    med = {c: (k, n) for c, k, n in pool.map(medoid, with_spec, chunksize=20)}
NODE = {c: spec_list[c][med[c][0]] for c in with_spec}


def row_edges(a):
    from matchms.similarity import ModifiedCosineGreedy
    mc = ModifiedCosineGreedy(tolerance=0.01)
    sa = mk(*NODE[with_spec[a]])
    res = []
    for b in range(a + 1, len(with_spec)):
        r = mc.pair(sa, mk(*NODE[with_spec[b]]))
        if float(r['score']) >= 0.7 and int(r['matches']) >= 6:
            res.append((a, b, float(r['score']), int(r['matches'])))
    return res


with Pool(threads) as pool:
    raw = [e for L in pool.map(row_edges, range(len(with_spec)), chunksize=10) for e in L]
nb = defaultdict(list)
for a, b, s, m in raw:
    nb[a].append((s, b))
    nb[b].append((s, a))
top = {a: {b for _, b in sorted(L, reverse=True)[:10]} for a, L in nb.items()}
E = [(a, b, s, m) for a, b, s, m in raw if b in top.get(a, ()) and a in top.get(b, ())]


def components(edges, nodes):
    adj = defaultdict(set)
    for a, b, *_ in edges:
        adj[a].add(b)
        adj[b].add(a)
    seen, out_ = set(), []
    for n in nodes:
        if n in seen:
            continue
        st, cc = [n], set()
        while st:
            x = st.pop()
            if x in cc:
                continue
            cc.add(x)
            st.extend(adj[x] - cc)
        seen |= cc
        out_.append(cc)
    return out_


while True:   # GNPS-style: cut the weakest edge of any component above 100 nodes
    big = [cc for cc in components(E, range(len(with_spec))) if len(cc) > 100]
    if not big:
        break
    for cc in big:
        inner = [e for e in E if e[0] in cc and e[1] in cc]
        weakest = min(inner, key=lambda e: e[2])
        E.remove(weakest)

with open(f'{out}/nodes.csv', 'w', newline='') as fo:
    w = csv.writer(fo)
    w.writerow(['compound', 'rep_row', 'mz', 'rt', 'lipid_class', 'name', 'annotation_tier', 'satellite_row',
                'ms2_status', 'best_cosine_rt05', 'phyla_confirmed', 'phyla_aligned', 'n_soil_spectra'] + SOILS)
    for c in ids:
        r, s = comp[c], status.get(c, {})
        w.writerow([c, r['rep_row'], r['mz'], r['rt'], r['lipid_class'], r['name'], r['annotation_tier'], r['satellite_row'],
                    s.get('ms2_status', ''), s.get('best_cosine_rt05', ''), s.get('phyla_confirmed', ''),
                    s.get('phyla_aligned', ''), med.get(c, (0, 0))[1]] + [repr(H[c].get(x, 0.0)) for x in SOILS])
with open(f'{out}/edges.csv', 'w', newline='') as fo:
    w = csv.writer(fo)
    w.writerow(['source', 'target', 'modified_cosine', 'matched_peaks'])
    for a, b, s, m in sorted(E):
        w.writerow([with_spec[a], with_spec[b], round(s, 4), m])
with open(f'{out}/soils.csv', 'w', newline='') as fo:
    w = csv.writer(fo)
    w.writerow(['soil', 'climate', 'drought', 'treatment'])
    for s in SOILS:
        w.writerow([s, META[s]['climate'], META[s]['drought'], META[s]['treatment']])
summary = {'step': 'network_core', 'code_commit': commit, 'compounds': len(ids), 'with_soil_spectrum': len(with_spec),
           'edges_before_topk': len(raw), 'edges': len(E)}
json.dump(summary, open(f'{out}/summary.json', 'w'), indent=1)
print(json.dumps(summary))
