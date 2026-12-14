#!/usr/bin/env python3
"""Biomass estimates of MS2 Figure 8a on the joint table: E1 (MS2 similarity), E5 and E5u (mixing models) with three archaeal
rules and five signal-to-biomass conversions, on held-out mixtures and on the 12 soils .

  biomass.py ARCH PART OUT COMMIT T3 <12 t3_climgrass arguments>      run in T3 with CG_EXCLUDE = the surfactant list
    ARCH  none | ms (ArchLips match, RT > 9.3 min) | strict (diagnostic ions)
          or a typical-lipid rule, no archaeal rule: off | A3 | A10 (animals) | AP3 | AP10 (animals, protists) | ALL3 | ALL10 (every group): the group keeps
          lipids > 3 or > 10 times the comparison groups in the training cultures; E5u only, random and soil-like mixtures 
    PART  0-4 mixtures of that genus fold; 5 the soils and the gates; 6-9 50 reference bootstraps of E5u on the soils each;
          10-14 (typical-lipid rules) mixtures with protists of fold PART - 10; writes nothing when the fold holds out no protist

The matrices are this study's: upstream/t3_climgrass.py is run up to its estimators marker (as climgrass.py does).
Outputs: OUT/est_ARCH_PART.csv.gz, one row per query, method and quantity (signal, or biomass by conversion) with the six group shares;
PART 5 also units_ARCH.csv (signal per mg of each culture) and gates_ARCH.json.
"""
import csv
import gzip
import json
import os
import re
import sys
import time

import numpy as np

arch, part, out, commit, t3, args = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6:]
assert os.environ.get('CG_EXCLUDE'), 'set CG_EXCLUDE to the surfactant exclude list'
script = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'upstream', 't3_climgrass.py')
marker = '# ------------------------------------------------------------------ estimators'
src = open(script).read()
assert src.count(marker) == 1, 'estimators marker not found exactly once'
sys.argv = [script] + args
ns = {'__name__': 't3_climgrass_head', '__file__': script}
exec(compile(src.split(marker)[0], script, 'exec'), ns)

from sklearn.model_selection import StratifiedGroupKFold  # noqa: E402

EPS, FC_CAP, RT_MIN = 1e-12, 100.0, 9.3
S, lab, phyla, G, units, GRP = (ns[k] for k in ('S_all', 'lab', 'phyla', 'GROUPS', 'units', 'GRP'))
C2, ROWS = ns['C2'], ns['ROWS']
P = len(phyla)
pi = np.array([ns['pix'][p] for p in lab])                                       # phylum index of each culture
pg = np.array([G.index(GRP[p]) for p in phyla])                                  # group index of each phylum
gi = pg[pi]
gmat = np.array([[1.0 if g == j else 0.0 for g in pg] for j in range(len(G))])
content = np.array([ns['CONTENT'][GRP[p]] for p in phyla])
genus = [ns['genus'][u] for u in units]

# reference columns under the archaeal rule; XQ (test mixtures) keeps every lipid
XQ = ns['XM'][S].copy()
XMf, XNf = ns['XM'].copy(), ns['XN'].copy()
n_keep = len(C2)
RULE = re.fullmatch(r'(off|A|AP|ALL)(\d*)', arch)
if arch != 'none' and not RULE:
    f = {'ms': 'keep_mstier.txt', 'strict': 'keep_diag.txt'}[arch]
    keep = set(open(f'{t3}/analysis_pos/archlips_final/{f}').read().split())
    if arch == 'ms':
        keep = {x for x in keep if float(ROWS[x]['rt']) > RT_MIN}
    n_keep = len(keep)
    drop = np.ix_(np.array([x not in keep for x in C2]), np.isin(lab, ['Methanobacteriota', 'Thermoproteota']))
    XMf[drop] = 0.0
    XNf[drop] = 0.0
XM, YM, YN, rie = XMf[S], ns['YM'][S], ns['YN'][S], ns['rie'][S]
bg = ns['HS'].mean(1)[S]
pc_typ = float(np.median(ns['pc_ref']))


def norm(a):
    return a / np.maximum(a.sum(0), EPS)


def wbc(a, b, w):                                                                # weighted Bray-Curtis of t3_climgrass.py
    wn = w / (w.sum() + 1e-10)
    num, den = np.sum(wn * np.abs(a - b)), np.sum(wn * (a + b))
    return num / (den + 1e-10) if den > 0 else 1.0


def e1(cols, Yn):
    """MS2 similarity with lipids and weights from the cultures in cols. Phylum shares x queries."""
    X, l = XNf[:, cols], lab[cols]
    W, M, fp = np.full((P, len(X)), 0.01), np.zeros((P, len(X)), bool), np.zeros(len(X), bool)
    for i, p in enumerate(phyla):
        t = l == p
        if not t.any():
            continue
        mt, mb = X[:, t].mean(1), X[:, ~t].mean(1)
        top = np.argsort(-np.abs(mt - mb))[:3000]
        fp[top] = True
        en = top[mt[top] >= mb[top]]
        W[i, en] = np.minimum((mt[en] + 1e-9) / (mb[en] + 1e-9), FC_CAP)
        M[i, en] = True
    W = np.where(M, W / np.maximum(M.sum(0), 1), W)[:, S][:, fp[S]]
    X, Yn = X[S][fp[S]], Yn[fp[S]]
    ref = np.array([X[:, l == p].mean(1) if (l == p).any() else np.zeros(len(X)) for p in phyla])
    s = np.array([[max(0.0, 1 - wbc(y, ref[i], W[i])) if ref[i].sum() > 0 else 0.0 for y in Yn.T] for i in range(P)])
    return norm(s)


def em(X, Y, unknown, iters=3000, tol=1e-10):
    """KL mixture of unit-sum columns for all queries at once (E5); unknown=True adds a column spread evenly over each query's
    observed lipids (E5u, as upstream fit_em_u). Returns signal per culture x query and the unknown weight per query."""
    cs = X.sum(0)
    ok = cs > 0
    Xn = np.where(ok, X / np.where(ok, cs, 1.0), 0.0)
    if not unknown:
        cov = Xn.sum(1) > 0                                                      # E5 sees the lipids its references cover
        Xn, Y = Xn[cov], Y[cov]
    obs, p = Y > 0, Y / Y.sum(0)
    L, n = obs.sum(0), ok.sum() + int(unknown)
    B = np.repeat(np.where(ok, 1.0 / n, 0.0)[:, None], Y.shape[1], 1)
    bu = np.full(Y.shape[1], 1.0 / n if unknown else 0.0)
    prev = None
    for it in range(iters):
        mu = np.maximum(Xn @ B + bu / L, EPS)
        if it % 50 == 0:
            ll = (p * np.log(mu)).sum(0)
            if prev is not None and np.all(np.abs(ll - prev) < tol * np.maximum(np.abs(prev), 1.0)):
                break
            prev = ll
        r = p / mu
        B = B * (Xn.T @ r)
        bu = bu * (r.sum(0) / L)
    return B, bu


def typical(cols):
    """Reference columns of cols under the typical-lipid rule, and the fraction of each culture's signal that is kept."""
    X, g = XM[:, cols].copy(), gi[cols]
    full = X.sum(0)
    if RULE[1] != 'off':
        mean = np.array([X[:, g == j].mean(1) if (g == j).any() else np.zeros(len(X)) for j in range(len(G))])
        who = {'A': ['Animalia'], 'AP': ['Animalia', 'Protists'], 'ALL': G}[RULE[1]]
        for j in [G.index(x) for x in who]:
            comp = [i for i in range(len(G)) if i != j and (RULE[1] == 'ALL' or G[i] not in ('Animalia', 'Protists'))]
            X[np.ix_(mean[j] <= float(RULE[2]) * mean[comp].max(0), g == j)] = 0.0
    return X, np.where(full > 0, X.sum(0) / np.where(full > 0, full, 1.0), 0.0)


def to_biomass(sp, su, cols, X=None):
    """Group biomass shares by conversion from phylum signal sp and, for mixing models, culture signal su."""
    cs = (XM[:, cols] if X is None else X).sum(0)
    ok = cs > 0

    def med(m):
        return np.median(cs[m & ok]) if (m & ok).any() else np.inf
    ph = np.array([med(pi[cols] == i) for i in range(P)])
    gr = np.array([med(gi[cols] == j) for j in range(len(G))])
    o = {'lit': gmat @ (sp / content[:, None]), 'phylum': gmat @ (sp / ph[:, None]), 'group': (gmat @ sp) / gr[:, None], 'same': gmat @ sp}
    if su is not None:
        b = np.where(ok, 1.0 / np.where(ok, cs, 1.0), 0.0)[:, None] * su
        o['unit'] = np.array([b[gi[cols] == j].sum(0) for j in range(len(G))])
    return {k: norm(v) for k, v in o.items()}


out_rows = []


def estimate(cols, Yn, Ym, tags, which=('E1', 'E5', 'E5u')):
    for m in which:
        su, bu = (None, None) if m == 'E1' else em(XM[:, cols], Ym, m == 'E5u')
        sp = e1(cols, Yn) if m == 'E1' else np.array([su[pi[cols] == i].sum(0) for i in range(P)])
        for q, v in {'signal': norm(gmat @ sp), **to_biomass(sp, su, cols)}.items():
            for k, tag in enumerate(tags):
                out_rows.append([*tag, m, q] + [f'{x:.6g}' for x in v[:, k]] + [f'{bu[k]:.6g}' if m == 'E5u' else ''])


def estimate_typical(cols, Ym, tags):
    X, kept = typical(cols)
    su, bu = em(X, Ym, True)
    fu = np.where(kept > 0, 1.0 / np.where(kept > 0, kept, 1.0), 0.0)[:, None] * su      # scaled up to the whole profile

    def phy(b):
        return np.array([b[pi[cols] == i].sum(0) for i in range(P)])
    R = {'signal': norm(gmat @ phy(su)), **to_biomass(phy(su), su, cols, X),
         'signal_full': norm(gmat @ phy(fu)), 'lit_full': norm(gmat @ (phy(fu) / content[:, None]))}
    for q, v in R.items():
        for k, tag in enumerate(tags):
            out_rows.append([*tag, 'E5u', q] + [f'{x:.6g}' for x in v[:, k]] + [f'{bu[k]:.6g}'])
    return X, kept


def soil_like(by, rng):
    """Cultures and biomass shares of one soil-like mixture from the test cultures by phylum."""
    mean = {'Bacteria': 0.40, 'Archaea': 0.03, 'Fungi': 0.30, 'Viridiplantae': 0.20, 'Animalia': 0.04, 'Protists': 0.03}
    have = [g for g in G if any(GRP[p] == g for p in by)]
    share, cs, ws = rng.dirichlet([20 * mean[g] for g in have]), [], []
    for g, w in zip(have, share):
        ps = sorted(p for p in by if GRP[p] == g)
        n = min(2 if g in ('Bacteria', 'Fungi', 'Viridiplantae') else 1, len(ps))
        for p, v in zip(rng.choice(ps, size=n, replace=False), rng.dirichlet(np.ones(n))):
            cs.append(int(rng.choice(by[p])))
            ws.append(w * v)
    return cs, ws


os.makedirs(out, exist_ok=True)
t0 = time.time()
allc = np.arange(len(units))
if part < 5 and not RULE:
    head = ['fold', 'mix', 'n_cultures', 'background', 'level']
    tr, te = list(StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=ns['SEED']).split(allc, lab, genus))[part]
    assert not {genus[c] for c in tr} & {genus[c] for c in te}, 'a genus is in both sets'
    rng = np.random.default_rng(20261207 + part)
    by = {}
    for c in te:
        if lab[c] in set(lab[tr]) and XQ[:, c].sum() > 0:
            by.setdefault(lab[c], []).append(c)
    cand, Q, tags = sorted(by), [], []
    for m in range(60):
        k = min((1, 2, 4, 6)[m % 4], len(cand))
        chosen, w = rng.choice(cand, size=k, replace=False), rng.dirichlet(np.ones(k))
        y, tb, ts = np.zeros(len(S)), np.zeros(len(G)), np.zeros(len(G))
        for p, wi in zip(chosen, w):
            c = int(rng.choice(by[p]))
            comp = wi * 10.0 * XQ[:, c]                                          # 10 mg dry mass in total
            y += comp
            tb[gi[c]] += wi
            ts[gi[c]] += comp.sum()
        perm = rng.permutation(len(S))
        for kind, b in [('none', 0.0)] + [(kd, lv) for kd in ('shuffled', 'real') for lv in (0.3, 0.6, 0.8)]:
            v = bg if kind == 'real' else bg[perm]
            Q.append(y + b / (1 - b) * y.sum() * v / v.sum())
            tags.append((part, m, k, kind, b))
            for q, t in (('true_signal', ts / ts.sum()), ('true_biomass', tb)):
                out_rows.append([*tags[-1], 'truth', q] + [f'{x:.6g}' for x in t] + [''])
    Y = np.array(Q).T
    estimate(tr, Y * 100 / pc_typ / rie[:, None], Y, tags)
elif part < 5:
    head = ['fold', 'design', 'mix', 'n_cultures', 'background', 'level']
    tr, te = list(StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=ns['SEED']).split(allc, lab, genus))[part]
    assert not {genus[c] for c in tr} & {genus[c] for c in te}, 'a genus is in both sets'
    rng = np.random.default_rng(20261300 + part)                                 # the same draws under every rule
    by = {}
    for c in te:
        if lab[c] in set(lab[tr]) and XQ[:, c].sum() > 0:
            by.setdefault(lab[c], []).append(c)
    cand, Q, tags = sorted(by), [], []
    for design in ('random', 'soil-like'):
        for m in range(60):
            if design == 'random':
                k = min((1, 2, 4, 6)[m % 4], len(cand))
                chosen, ws = rng.choice(cand, size=k, replace=False), rng.dirichlet(np.ones(k))
                cs = [int(rng.choice(by[p])) for p in chosen]
            else:
                cs, ws = soil_like(by, rng)
            tb, ts = np.zeros(len(G)), np.zeros(len(G))
            y = XQ[:, cs] @ (10.0 * np.array(ws))                                # 10 mg dry mass in total
            for c, w in zip(cs, ws):
                tb[gi[c]] += w
                ts[gi[c]] += w * XQ[:, c].sum()
            perm = rng.permutation(len(S))
            for kind, b in (('none', 0.0), ('shuffled', 0.3), ('shuffled', 0.6), ('shuffled', 0.8), ('real', 0.6)):
                v = bg if kind == 'real' else bg[perm]
                Q.append(y + b / (1 - b) * y.sum() * v / v.sum())
                tags.append((part, design, m, len(cs), kind, b))
                for q, t in (('true_signal', ts / ts.sum()), ('true_biomass', tb)):
                    out_rows.append([*tags[-1], 'truth', q] + [f'{x:.6g}' for x in t] + [''])
    estimate_typical(tr, np.array(Q).T, tags)
elif part >= 10:
    head = ['fold', 'design', 'mix', 'n_cultures', 'background', 'level']
    tr, te = list(StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=ns['SEED']).split(allc, lab, genus))[part - 10]
    by = {}
    for c in te:
        if gi[c] in set(gi[tr]) and XQ[:, c].sum() > 0:                          # the group, not the phylum, stays in the references
            by.setdefault(lab[c], []).append(c)
    prot, rest = (sorted(p for p in by if (GRP[p] == 'Protists') == x) for x in (True, False))
    print('held-out protists', {p: sorted({genus[c] for c in by[p]}) for p in prot}, 'phyla in references', sorted(set(lab[tr])))
    if not prot:
        sys.exit(0)
    rng, Q, tags = np.random.default_rng(20261400 + part), [], []
    for design in ('random+protist', 'soil-like+protist'):
        for m in range(60):
            if design == 'random+protist':
                k = min((1, 3, 5)[m % 3], len(rest))
                ps = [str(rng.choice(prot)), *rng.choice(rest, size=k, replace=False)]
                cs, ws = [int(rng.choice(by[p])) for p in ps], rng.dirichlet(np.ones(len(ps)))
            else:
                cs, ws = soil_like(by, rng)
            tb, ts = np.zeros(len(G)), np.zeros(len(G))
            y = XQ[:, cs] @ (10.0 * np.array(ws))
            for c, w in zip(cs, ws):
                tb[gi[c]] += w
                ts[gi[c]] += w * XQ[:, c].sum()
            perm = rng.permutation(len(S))
            for kind, b in (('none', 0.0), ('shuffled', 0.3), ('shuffled', 0.6), ('shuffled', 0.8), ('real', 0.6)):
                v = bg if kind == 'real' else bg[perm]
                Q.append(y + b / (1 - b) * y.sum() * v / v.sum())
                tags.append((part - 10, design, m, len(cs), kind, b))
                for q, t in (('true_signal', ts / ts.sum()), ('true_biomass', tb)):
                    out_rows.append([*tags[-1], 'truth', q] + [f'{x:.6g}' for x in t] + [''])
    estimate_typical(tr, np.array(Q).T, tags)
elif part == 5 and RULE:
    head = ['soil', 'treatment']
    X, kept = estimate_typical(allc, YM, [(s, ns['META'][s]['treatment']) for s in ns['soils']])
    with open(f'{out}/units_{arch}.csv', 'w', newline='') as fo:
        w_ = csv.writer(fo, lineterminator='\n')
        w_.writerow(['unit', 'phylum', 'group', 'genus', 'lipids_kept', 'signal_kept'])
        w_.writerows([u, lab[k], G[gi[k]], genus[k], int((X[:, k] > 0).sum()), f'{kept[k]:.6g}'] for k, u in enumerate(units))
    with open(f'{out}/typical_{arch}.csv', 'w', newline='') as fo:
        w_ = csv.writer(fo, lineterminator='\n')
        w_.writerow(['feature_id'] + G)                                          # 1 = the group keeps this lipid
        w_.writerows([C2[S[i]]] + [int((X[i, gi == j] > 0).any()) for j in range(len(G))] for i in range(len(S)))
elif part == 5:
    head = ['soil', 'treatment']
    tags = [(s, ns['META'][s]['treatment']) for s in ns['soils']]
    estimate(allc, YN, YM, tags)
    from t3_unknown_mix import fit_em_u
    cs = XM.sum(0)
    Xn = np.where(cs > 0, XM / np.where(cs > 0, cs, 1.0), 0.0)
    B, bu = em(XM, YM, True)
    dif = []
    for k in range(YM.shape[1]):
        w, u = fit_em_u(Xn, YM[:, k])
        dif.append(max(abs(u - bu[k]), max(abs(w[gi == j].sum() - B[gi == j, k].sum()) for j in range(len(G)))))
    json.dump({'step': 'biomass', 'code_commit': commit, 'arch': arch, 'lipids': len(S), 'cultures': len(units), 'keep_list': n_keep,
               'e5u_max_group_difference_from_upstream': float(max(dif))}, open(f'{out}/gates_{arch}.json', 'w'), indent=1)
    with open(f'{out}/units_{arch}.csv', 'w', newline='') as fo:
        w_ = csv.writer(fo, lineterminator='\n')
        w_.writerow(['unit', 'phylum', 'group', 'genus', 'signal_per_mg'])
        w_.writerows([u, lab[k], G[gi[k]], genus[k], f'{cs[k]:.6g}'] for k, u in enumerate(units))
else:
    head = ['bootstrap', 'soil']
    rng = np.random.default_rng(20261208 + part)
    for b in range(50):
        cols = np.concatenate([rng.choice(np.nonzero(lab == p)[0], size=int((lab == p).sum())) for p in phyla])
        tags = [((part - 6) * 50 + b, s) for s in ns['soils']]
        if RULE:
            estimate_typical(cols, YM, tags)
        else:
            estimate(cols, YN, YM, tags, ('E5u',))
with gzip.GzipFile(f'{out}/est_{arch}_{part}.csv.gz', 'wb', mtime=0) as gz:
    gz.write('\n'.join(','.join(map(str, r)) for r in [head + ['method', 'quantity'] + G + ['unknown']] + out_rows).encode() + b'\n')
print('done', arch, part, len(out_rows), 'rows', round(time.time() - t0), 's', commit)
