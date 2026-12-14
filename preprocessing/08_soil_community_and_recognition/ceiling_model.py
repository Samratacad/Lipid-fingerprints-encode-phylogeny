"""Matrices, models, benchmark and soil fits of the biomass ceiling (called by ceiling.py; rules: study protocol, Biomass ceiling)."""
import csv
import gzip
import json
import os
import re
import time

import numpy as np

G6 = ['Bacteria', 'Archaea', 'Fungi', 'Viridiplantae', 'Animalia', 'Protists']
GROUP = {'Actinomycetota': 'Bacteria', 'Bacillota': 'Bacteria', 'Pseudomonadota': 'Bacteria', 'Methanobacteriota': 'Archaea', 'Thermoproteota': 'Archaea',
         'Ascomycota': 'Fungi', 'Basidiomycota': 'Fungi', 'Mucoromycota': 'Fungi', 'Chlorophyta': 'Viridiplantae', 'Streptophyta': 'Viridiplantae',
         'Arthropoda': 'Animalia', 'Mollusca': 'Animalia', 'Nematoda': 'Animalia', 'Discosea': 'Protists', 'Evosea': 'Protists', 'Heterolobosea': 'Protists'}
ARCH6 = {'627179': 'PA-Archaeol(20:3_20:3)', '688235': 'PS-Archaeol(20:4(Me)_20:1)', '728781': 'PE-Archaeol(20:1_20:4)', '742305': 'PGly-Archaeol(20:0_20:1)',
         '762599': 'Sulfo-Gly-AHH-Archaeol(20:0_20:1)', '785886': 'PA-Archaeol(20:0_20:0)'}      # confirmed or probable, head group, in >= 1 soil
MODE = {**{c: 'POS' for c in ('PC', 'PC/SM', 'SM', 'CerPE', 'HexCer', 'Hex2Cer', 'Hex3Cer', 'MGDG', 'DGDG', 'DGTS')},
        **{c: 'NEG' for c in ('PE', 'PG', 'PI', 'PS', 'PA', 'CL', 'BMP', 'SQDG')}}                # one mode per class (as this study variant J2)
PREY = {'15:0', '17:0', '17:1', '19:0', '19:1'}
EPS = 1e-12
RT_MIN = 9.3                                                                      # min; intact two-chain lipids elute later 


def write(path, rows):
    op = gzip.open(path, 'wt', newline='') if path.endswith('.gz') else open(path, 'w', newline='')
    with op as fo:
        w = csv.DictWriter(fo, list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def prey_type(pair):
    ch = pair.replace('/', '_').split('_')
    if len(ch) != 2 or not all(re.fullmatch(r'\d+:\d+', c) for c in ch):
        return False
    return any(c in PREY for c in ch) and not any(int(c.split(':')[0]) >= 18 and int(c.split(':')[1]) >= 2 for c in ch)


def composition(name):
    """(carbons, double bonds) of a name such as PC(16:0_18:1) or PE(34:1); None when it cannot be read."""
    m = re.search(r'\(([^)]*)\)', name or '')
    ch = re.findall(r'(\d+):(\d+)', m[1]) if m else []
    return (sum(int(a) for a, _ in ch), sum(int(b) for _, b in ch)) if ch else None


def responses(path):
    """Response per mole of each class and mode from this study's table S10: geometric mean of the 15:0/18:1-type species (labelled and not; the
    17:0/14:1, 17:1 and d18:1(4E)/12:0 series read about ten times higher for every class and are used for ratios only), limited to 0.2-100."""
    T = list(csv.DictReader(open(path)))

    def val(cls, add, keep=lambda s: not re.search(r'17:0/14:1|17:1\(9Z\)|\(4E\)', s)):
        v = [float(r['RIE_LPE']) for r in T if r['class'] == cls and r['adduct'] == add and keep(r['species'])]
        return float(np.exp(np.mean(np.log(v))))

    def odd(cls, add):
        return val(cls, add, lambda s: '17:0/14:1' in s)
    P = {c: val(c, 'M+H') for c in ('PC', 'SM', 'PE', 'PG', 'PI', 'PS', 'DGTS', 'HexCer', 'SQDG')}
    P.update(MGDG=val('MGDG', 'M+NH4'), DGDG=val('DGDG', 'M+NH4'))
    P['PA'] = P['PG'] * odd('PA', 'M+NH4') / odd('PG', 'M+NH4')
    N = {c: val(c, 'M-H') for c in ('PE', 'PG', 'PI', 'PS', 'SQDG')}
    N['PA'] = N['PE'] * odd('PA', 'M-H') / odd('PE', 'M-H')
    N['PC'] = val('PC', 'M+HCOO')
    for D in (P, N):
        D.update(CL=D['PG'], BMP=D['PG'])                                        # no standard: PG
    P.update({'PC/SM': P['PC'], 'CerPE': P['SM'], 'Hex2Cer': P['HexCer'], 'Hex3Cer': P['HexCer']})
    raw = {'POS': P, 'NEG': N}
    return raw, {m: {c: float(np.clip(v, 0.2, 100)) for c, v in d.items()} for m, d in raw.items()}


def build(t3, t3neg, out, commit, work):
    D = {m: dict(np.load(f'{t3neg}/analysis_neg/biomass_joint_final/noprey/dump_{m}.npz', allow_pickle=False)) for m in ('POS', 'NEG')}   # read once
    ann = {}
    for m, p in (('POS', f'{t3}/annot/merged/annotations_pos.csv'), ('NEG', f'{t3neg}/annot/merged/annotations_neg.csv')):
        want = set(D[m]['rows'])
        ann[m] = {r['feature_id']: r['name'] for r in csv.DictReader(open(p)) if r['feature_id'] in want}
    raw, rie = responses(f'{t3}/analysis_pos/rie_table_s10.csv')
    write(f'{out}/responses.csv', [dict(mode=m, lipid_class=c, response=f'{raw[m][c]:.5g}', used=f'{v:.5g}') for m in rie for c, v in rie[m].items()])
    # cultures measured in both modes (pairing of upstream t3_unknown_membrane.py), folds and genera of the section 54 input
    pu = {u: k for k, u in enumerate(D['POS']['units'])}
    pu.update({re.sub(r'_\d+$', '', u): k for u, k in list(pu.items()) if re.search(r'_\d+$', u)})

    def twin(n):
        return next((c for c in (n.replace('NEG', 'POS'), re.sub(r'-?NEG', 'POS', n), n.replace('NEG', '-POS'), re.sub(r'NEG_\d+$', 'POS', n)) if c in pu), None)
    pairs = [(k, pu[twin(u)]) for k, u in enumerate(D['NEG']['units']) if twin(u) is not None]
    pairs = [(a, b) for a, b in pairs if D['NEG']['lab'][a] == D['POS']['lab'][b]]
    kn, kp = (np.array(x) for x in zip(*pairs))
    units, lab = D['POS']['units'][kp], D['POS']['lab'][kp]
    B = dict(np.load(f'{work}/e5u/out/bundle.npz', allow_pickle=False))
    bi = {u: k for k, u in enumerate(B['units'])}
    ki = np.array([bi[u] for u in units])
    fold, genus = B['fold'][ki], B['genus'][ki]
    sid = [re.search(r'12-3-(\d+)', s)[1] for s in D['NEG']['soils']]
    jp = [[re.search(r'12-3-(\d+)', s)[1] for s in D['POS']['soils']].index(i) for i in sid]
    # the six archaeal lipids: raw heights on the scale of the positive table
    inj = {i: r['unit'] for r in csv.DictReader(open(f'{t3}/analysis_pos/units.csv')) for i in r['injections'].split(';')}
    used = {r['unit']: float(r['standard_factor']) * float(r['dry_mass_mg']) for r in csv.DictReader(open(f'{t3}/analysis_pos/enrichment_v2/units_used.csv'))}
    AX, AY = {f: {} for f in ARCH6}, {f: {} for f in ARCH6}
    for r in csv.DictReader(open(f'{t3}/step3r2/step3r_presence_long.csv')):
        if r['feature_id'] in AX and inj.get(r['injection']) in used:
            AX[r['feature_id']].setdefault(inj[r['injection']], []).append(float(r['height_norm']))
    ref = {f: k for k, f in enumerate(D['POS']['rows'])}
    ratio = {}
    for r in csv.DictReader(open(f'{t3}/soilfix/layer/soil_presence_long.csv')):
        m = re.fullmatch(r'OE12-3-(\d+)POS', r['injection'])
        if not m or m[1] not in sid:
            continue
        j = sid.index(m[1])
        if r['feature_id'] in AY:
            AY[r['feature_id']][j] = float(r['height_norm'])
        elif r['feature_id'] in ref and j not in ratio and D['POS']['Y'][ref[r['feature_id']], jp[j]] > 0:
            ratio[j] = D['POS']['Y'][ref[r['feature_id']], jp[j]] / float(r['height_norm'])   # 1 / soil standard factor
    assert len(ratio) == 12
    ax = np.array([[np.mean(AX[f][u]) / used[u] if u in AX[f] else 0.0 for u in units] for f in ARCH6])
    ay = np.array([[AY[f].get(j, 0.0) * ratio[j] for j in range(12)] for f in ARCH6])

    def lyso(name, cls):                                                         # one chain in a two-chain class
        c = composition(name)
        return c is not None and cls not in ('SM', 'CerPE', 'HexCer', 'Hex2Cer', 'Hex3Cer', 'CL') and c[0] < 24
    # link between the modes: species (class and sum composition) of PC, PE, PG with signal in both modes in the same soil
    sp = {}
    for m, kk, jj in (('POS', kp, jp), ('NEG', kn, list(range(12)))):
        d = D[m]
        for i, (f, c) in enumerate(zip(d['rows'], d['cls'])):
            k = composition(ann[m].get(f))
            if c in ('PC', 'PE', 'PG') and k and not lyso(ann[m][f], c) and d['rt'][i] > RT_MIN:
                e = sp.setdefault((c, k), {}).setdefault(m, [np.zeros(12), np.zeros(len(units))])
                e[0] += d['Y'][i, jj] / rie[m][c]
                e[1] += d['X'][i, kk] / rie[m][c]
    rows, rs, rc = [], [], []
    for (c, k), e in sorted(sp.items()):
        if len(e) < 2:
            continue
        for what, q, acc in (('soil', 0, rs), ('culture', 1, rc)):
            ok = (e['POS'][q] > 0) & (e['NEG'][q] > 0)
            if ok.any():
                v = np.log2(e['POS'][q][ok] / e['NEG'][q][ok])
                acc.extend(v)
                rows.append(dict(samples=what, lipid_class=c, species=f'{c}({k[0]}:{k[1]})', n=int(ok.sum()), median_log2_pos_over_neg=round(float(np.median(v)), 3)))
    write(f'{out}/bridge.csv', rows)
    bridge, bridge_c = float(2 ** np.median(rs)), float(2 ** np.median(rc))
    # chain pairs: soils pooled over the 12 soils; cultures own spectra, else the mean of the other cultures on that row
    frac = lambda t: {a: float(b) for a, b in (x.split('=') for x in t.split(';'))} if t else {}  # noqa: E731
    nrm = lambda d: {a: b / sum(d.values()) for a, b in d.items()} if d and sum(d.values()) > 0 else {}  # noqa: E731
    sp_soil = {}
    for step in ('negchains_fauna', 'negchains_soiliso'):                        # the core-compound step wins where both have the row
        for r in csv.DictReader(open(f'{work}/{step}/out/soil_isomers.csv')):
            if r['soil'] == '__pooled__' and r['pair_weights']:
                sp_soil[r['rep_row']] = nrm(frac(r['pair_weights']))
    nu = {u: k for k, u in enumerate(D['NEG']['units'][kn])}
    own = {}
    for r in csv.DictReader(open(f'{work}/negchains_units/out/unit_values.csv')):
        if r['row'] in sp_soil and r['unit'] in nu and r['pair_weights']:
            own.setdefault(r['row'], {})[nu[r['unit']]] = nrm(frac(r['pair_weights']))

    def rows_of(m, classes, kk, jj, split):
        d, F = D[m], []
        for i, (f, c) in enumerate(zip(d['rows'], d['cls'])):
            name = ann[m].get(f, '')
            if c not in classes or lyso(name, c):
                continue
            x, y = d['X'][i, kk] / rie[m][c], d['Y'][i, jj] / rie[m][c]
            pr = '_'.join(re.split(r'[_/]', re.search(r'\(([^)]*)\)', name)[1])) if '(' in name and ')' in name else ''
            if split and f in sp_soil and own.get(f):
                o = own[f]
                allp = sorted(set(sp_soil[f]) | {p for w in o.values() for p in w})
                W = np.zeros((len(allp), len(units)))
                M = {u: np.array([o[u].get(p, 0.0) for p in allp]) for u in o}
                for u in range(len(units)):
                    other = [v for q, v in M.items() if q != u]
                    W[:, u] = M[u] if u in M else np.mean(other, 0)
                for a, p in enumerate(allp):
                    F.append((m, f, c, f'{c}({p})', p, x * W[a], y * sp_soil[f].get(p, 0.0)))
            else:
                F.append((m, f, c, name, pr, x, y))
        return F
    summary = {'step': 'ceiling_build', 'code_commit': commit, 'bridge_soils': bridge, 'bridge_cultures': bridge_c, 'bridge_soil_values': len(rs),
               'bridge_culture_values': len(rc), 'cultures': len(units)}
    arch = [('POS', f, 'Archaeal ether', n, '', ax[k], ay[k]) for k, (f, n) in enumerate(ARCH6.items())]
    P = [c for c, m in MODE.items() if m == 'POS']
    N = [c for c, m in MODE.items() if m == 'NEG']
    isA = np.array([GROUP[p] == 'Archaea' for p in lab])
    feats = []
    rtm = {m: dict(zip(D[m]['rows'], D[m]['rt'])) for m in D}
    Fb = (rows_of('POS', P, kp, jp, False) + [(m, f, c, n, p, x * bridge, y * bridge) for m, f, c, n, p, x, y in rows_of('NEG', N, kn, list(range(12)), True)] + arch)
    late = lambda F: [f for f in F if f[2] == 'Archaeal ether' or rtm[f[0]][f[1]] > RT_MIN]  # noqa: E731
    for v, F in (('both', late(Fb)), ('pos', late(rows_of('POS', list(MODE), kp, jp, False) + arch)), ('all', Fb)):
        X, Y = np.array([f[5] for f in F]), np.array([f[6] for f in F])
        k = (X > 0).any(1) & (Y > 0).any(1)                                      # in at least one soil and one culture
        X, Y, F = X[k], Y[k], [f for f, q in zip(F, k) if q]
        eth = np.array([f[2] == 'Archaeal ether' for f in F])
        prey = np.array([prey_type(f[4]) for f in F])
        Xr = X.copy()
        Xr[np.ix_(~eth, isA)] = 0.0                                              # archaeal references: the six ether lipids only
        np.savez_compressed(f'{out}/matrix_{v}.npz', X=X, Xref=Xr, Y=Y, ether=eth, prey=prey, mode=np.array([f[0] for f in F]), row=np.array([f[1] for f in F]), cls=np.array([f[2] for f in F]),
                            units=units, lab=lab, genus=genus, fold=fold, soils=np.array(sid))
        feats += [dict(matrix=v, mode=f[0], row=f[1], lipid_class=f[2], name=f[3], prey_type=int(p), rt=round(float(rtm[f[0]].get(f[1], np.nan)), 2), soils=int((Y[i] > 0).sum()), cultures=int((X[i] > 0).sum()),
                       soil_share_pct=f'{100 * float((Y[i] / Y.sum(0)).mean()):.5g}') for i, (f, p) in enumerate(zip(F, prey))]
        summary[v] = dict(lipids=len(F), from_neg=int(sum(f[0] == 'NEG' for f in F)), chain_pair_features=int(sum(bool(f[0] == 'NEG' and f[1] in sp_soil and own.get(f[1])) for f in F)),
                          rows_split=len({f[1] for f in F if f[0] == 'NEG' and f[1] in sp_soil and own.get(f[1])}), prey_type=int(prey.sum()),
                          acyl_lipids_removed_from_archaea=int(((X[:, isA] > 0).any(1) & ~eth).sum()), archaeal_cultures=int(isA.sum()),
                          archaeal_cultures_with_reference=int((Xr[:, isA].sum(0) > 0).sum()))
    write(f'{out}/features.csv.gz', feats)
    # positive mode, all lipids (E5u input), same cultures
    np.savez_compressed(f'{out}/matrix_raw.npz', X=B['X'][:, ki], Xref=B['X'][:, ki], Y=B['Y'], bg=B['bg'], units=units, lab=lab, genus=genus, fold=fold,
                        prey=np.zeros(len(B['rows']), bool), ether=np.zeros(len(B['rows']), bool))
    write(f'{out}/cultures.csv', [dict(unit=u, phylum=p, group=GROUP[p], genus=g, fold=int(f)) for u, p, g, f in zip(units, lab, genus, fold)])
    json.dump(summary, open(f'{out}/summary.json', 'w'), indent=1)
    print(json.dumps(summary, indent=1))


# ------------------------------------------------------------------------------------------------ models
TAUS, LAMS, ALPHAS, COLS = (0.05, 0.10, 0.20), (5, 10, 20), ('uniform', 'sqrt'), ('culture', 'phylum', 'group')
PHYLA = list(GROUP)


def columns(Xref, lab, kind, five=False):
    """Unit-sum reference columns and the group of each: cultures, phylum means, or group means of phylum means."""
    cs = Xref.sum(0)
    ok = cs > 0
    U, l = Xref[:, ok] / cs[ok], lab[ok]
    if kind == 'culture':
        return U, np.array([GROUP[p] for p in l])
    ph = [p for p in PHYLA if (l == p).any()]
    P = np.array([U[:, l == p].mean(1) for p in ph]).T
    g = np.array([GROUP[p] for p in ph])
    if kind == 'phylum':
        return P, g
    if five:
        g = np.where(np.isin(g, ['Animalia', 'Protists']), 'Consumers', g)
    names = list(dict.fromkeys(g))
    return np.array([P[:, g == n].mean(1) for n in names]).T, np.array(names)


def ceiling(X, y, tau, lam, alpha, absent=True):
    """Non-negative underapproximation with allowance. y sums to 1. Returns column weights and the unattributed part of y.
    absent=False leaves out the lipids with y = 0 (diagnostic)."""
    from scipy.optimize import linprog
    import scipy.sparse as sp
    d = float(np.quantile(y[y > 0], 0.05))
    r = (X.sum(1) > 0) & (absent | (y > 0))
    A, b = X[r], y[r]
    a = np.ones(len(b)) if alpha == 'uniform' else 1.0 / np.sqrt(b + d)
    a = a / a.mean()
    m, k = A.shape
    S = 1e3                                                                      # scale for the solver's absolute tolerances
    res = linprog(np.concatenate([-(A.T @ a), (1 + lam) * a]), A_ub=sp.hstack([sp.csr_matrix(A), -sp.identity(m)], format='csc'), b_ub=b * S,
                  bounds=np.column_stack([np.zeros(k + m), np.concatenate([np.full(k, np.inf), (tau * b + d) * S])]), method='highs')
    if res.status != 0:
        raise RuntimeError(f'solver status {res.status}: {res.message}')
    w = np.maximum(res.x[:k], 0) / S
    return w, float(np.maximum(y - X @ w, 0).sum())


def e5u(X, y, iters=3000, tol=1e-10):
    from t3_unknown_mix import fit_em_u
    return fit_em_u(X, y, iters, tol)


def by_group(w, g):
    """Six group sums; merged consumers of Ceiling-5 group columns go to the last, seventh place."""
    return [float(w[g == n].sum()) for n in G6 + ['Consumers']]


def factors(X, lab):
    """Dry mass per unit of reference lipid, per group and for merged consumers: median, quartiles, cultures used and left out."""
    cs = X.sum(0)
    g = np.array([GROUP[p] for p in lab])
    out = []
    for n in G6 + ['Consumers']:
        m = np.isin(g, ['Animalia', 'Protists']) if n == 'Consumers' else g == n
        c = 1.0 / cs[m & (cs > 0)]
        if len(c):
            c = np.clip(c, *np.quantile(c, [0.1, 0.9]))
        q = np.quantile(c, [0.25, 0.5, 0.75]) if len(c) else [np.nan] * 3
        out.append(dict(group=n, c_median=f'{q[1]:.6g}', c_q25=f'{q[0]:.6g}', c_q75=f'{q[2]:.6g}', cultures=len(c), left_out=int((m & (cs <= 0)).sum())))
    return out


def existing_mixtures(work, f):
    """Fold f of the 300 mixtures of the synthetic mixtures: [(culture names, biomass shares)]."""
    B = dict(np.load(f'{work}/e5u/out/bundle.npz', allow_pickle=False))
    ok, lab, fold, Xq = B['X'].sum(0) > 0, B['lab'], B['fold'], B['Xq']
    rng = np.random.default_rng(20261017 + f)
    avail, by = set(lab[(fold != f) & ok]), {}
    for c in np.nonzero(fold == f)[0]:
        if lab[c] in avail and Xq[:, c].sum() > 0:
            by.setdefault(lab[c], []).append(c)
    cand, out = sorted(by), []
    for m in range(60):
        k = min((1, 2, 4, 6)[m % 4], len(cand))
        ch, w = rng.choice(cand, size=k, replace=False), rng.dirichlet(np.ones(k))
        cs = [int(rng.choice(by[p])) for p in ch]
        rng.permutation(len(B['bg']))
        out.append(([str(B['units'][c]) for c in cs], w))
    recs = [r for r in json.load(open(f'{work}/e5u/out/fit/task_{f}.json')) if r['kind'] == 'mixture' and r['bg'] == 'none']
    assert [r['units'] for r in sorted(recs, key=lambda r: r['mix'])] == [u for u, _ in out], 'mixtures differ from the archived ones'
    return out


def queries(work, M, f):
    """[(set, number, culture indices, biomass shares, backgrounds)] of fold f."""
    ui = {u: k for k, u in enumerate(M['units'])}
    Q = [('existing', m, [ui[u] for u in us], w, (0.0, 0.8)) for m, (us, w) in enumerate(existing_mixtures(work, f)) if all(u in ui for u in us)]
    te = [c for c in np.nonzero(M['fold'] == f)[0] if M['X'][:, c].sum() > 0]
    g = np.array([GROUP[p] for p in M['lab']])
    rng = np.random.default_rng(20261208 + f)
    by = {}
    for c in te:
        by.setdefault(M['lab'][c], []).append(c)
    prot = sorted(p for p in by if GROUP[p] == 'Protists')
    rest = sorted(p for p in by if GROUP[p] != 'Protists')
    for m in range(60 if prot else 0):
        ps = [str(rng.choice(prot)), *rng.choice(rest, size=min((1, 3, 5)[m % 3], len(rest)), replace=False)]
        Q.append(('protist', m, [int(rng.choice(by[p])) for p in ps], rng.dirichlet(np.ones(len(ps))), (0.0, 0.8)))
    pure = {n: [c for c in te if g[c] == n] for n in ('Bacteria', 'Fungi', 'Viridiplantae')}
    for m in range(40):
        k = m % 3 + 1
        gs = rng.choice([n for n in pure if pure[n]], size=k, replace=False)
        Q.append(('pure', m, [int(rng.choice(pure[n])) for n in gs], rng.dirichlet(np.ones(k)), (0.8,)))
    return Q


def _fit(job):
    """All models on one sample. job = (tags, matrix name, y); the reference columns are in the module variable REF."""
    tags, v, y = job
    rows = []
    X, g = REF[v]['culture']
    w, bu = e5u(X, y)
    rows.append([*tags, v, 'E5u', 'culture', '', '', '', *by_group(w, g), bu])
    if v not in ('raw', 'all'):
        for kind in COLS:
            for model in ('Ceiling', 'Ceiling-5') if kind == 'group' else ('Ceiling',):
                X, g = REF[v][kind + ('5' if model == 'Ceiling-5' else '')]
                for absent in (True, False):
                    for al in ALPHAS:
                        for tau in TAUS:
                            for lam in LAMS:
                                w, u = ceiling(X, y, tau, lam, al, absent)
                                rows.append([*tags, v, model if absent else model + ' diagnostic', kind, al, tau, lam, *by_group(w, g), u])
    return rows


REF = {}
HEAD = ['matrix', 'model', 'columns', 'alpha', 'tau', 'lambda'] + G6 + ['Consumers', 'unknown']


def set_refs(Ms, cols):
    REF.clear()
    for v, M in Ms.items():
        Xr, lab = M['Xref'][:, cols], M['lab'][cols]
        REF[v] = {k: columns(Xr, lab, k) for k in (COLS if v not in ('raw', 'all') else ('culture',))}
        if v not in ('raw', 'all'):
            REF[v]['group5'] = columns(Xr, lab, 'group', True)


def dump(path, head, rows):
    with gzip.open(path, 'wt') as fo:
        fo.write(','.join(head) + '\n')
        for r in rows:
            fo.write(','.join(f'{x:.6g}' if isinstance(x, float) else str(x) for x in r) + '\n')


def bench(out, work, part, ncpu):
    """part 0-4: mixtures of that fold; 5-9: single cultures (a fifth each), genus withheld."""
    from multiprocessing import get_context
    Ms = {v: dict(np.load(f'{work}/ceiling_build/out/matrix_{v}.npz', allow_pickle=False)) for v in ('both', 'pos', 'all', 'raw')}
    M = Ms['both']
    assert all((Ms[v]['units'] == M['units']).all() for v in Ms)
    g = np.array([GROUP[p] for p in M['lab']])
    bgp = {v: (d['bg'] if v == 'raw' else (d['Y'] / d['Y'].sum(0)).mean(1)) for v, d in Ms.items()}
    rows, truth, conv = [], [], []

    def jobs(kind, f, m, cs, w, levels, rng):
        J = []
        for v, d in Ms.items():
            c = d['X'][:, cs] * np.asarray(w)
            ts = [float(c[:, g[cs] == n].sum()) for n in G6]
            truth.append([kind, f, m, v, ';'.join(M['units'][cs]), *[float(np.asarray(w)[g[cs] == n].sum()) for n in G6], *[t / max(sum(ts), EPS) for t in ts]])
            if sum(ts) <= 0:
                continue
            y0, b = c.sum(1) / sum(ts), bgp[v][rng.permutation(len(bgp[v]))]
            for beta in levels:
                J.append(((kind, f, m, beta), v, (1 - beta) * y0 + beta * b / b.sum()))
        return J
    ctx = get_context('fork')
    if part < 5:
        tr = np.nonzero(M['fold'] != part)[0]
        set_refs(Ms, tr)
        for v, d in Ms.items():
            conv += [dict(fold=part, matrix=v, **r) for r in factors(d['Xref'][:, tr], d['lab'][tr])]
        J = [j for q, (kind, m, cs, w, lv) in enumerate(queries(work, M, part)) for j in jobs(kind, part, m, np.array(cs), w, lv, np.random.default_rng([20261208, part, q]))]
        with ctx.Pool(ncpu) as pool:
            for r in pool.imap_unordered(_fit, J, chunksize=2):
                rows += r
        write(f'{out}/factors_{part}.csv', conv)
    else:
        for c in range(len(M['units']))[part - 5::5]:
            tr = np.nonzero(M['genus'] != M['genus'][c])[0]
            if g[c] not in set(g[tr]):
                continue
            set_refs(Ms, tr)
            with ctx.Pool(ncpu) as pool:
                for r in pool.imap_unordered(_fit, jobs('single', int(M['fold'][c]), c, np.array([c]), [1.0], (0.0, 0.8), np.random.default_rng([20261208, 9, c]))):
                    rows += r
    rows.sort(key=lambda r: [str(x) for x in r[:10]])
    dump(f'{out}/fits_{part}.csv.gz', ['set', 'fold', 'mix', 'background'] + HEAD, rows)
    dump(f'{out}/truth_{part}.csv.gz', ['set', 'fold', 'mix', 'matrix', 'cultures'] + [f'biomass_{n}' for n in G6] + [f'lipid_{n}' for n in G6], truth)
    print(len(rows), 'fits')


def _soil(job):
    """One sample: job = (tags, model, X, g, y, setting)."""
    tags, model, X, g, y, st = job
    w, u = e5u(X, y) if model == 'E5u' else ceiling(X, y, st['tau'], st['lambda'], st['alpha'])
    return [*tags, model, *by_group(w, g), float(u)]


def soils(out, work, setting, ncpu):
    """Soil fits. setting = JSON {matrix: {columns, alpha, tau, lambda}} of the chosen Ceiling-6 settings."""
    from multiprocessing import get_context
    ST = json.loads(setting)
    S = json.load(open(f'{work}/ceiling_build/out/summary.json'))
    Ms = {v: dict(np.load(f'{work}/ceiling_build/out/matrix_{v}.npz', allow_pickle=False)) for v in ('both', 'pos', 'all', 'raw')}
    M = Ms['both']
    lab = M['lab']
    g = np.array([GROUP[p] for p in lab])
    con = np.isin(g, ['Animalia', 'Protists'])
    runs = {'main': (M['Xref'], M['Y'], 'both', None)}
    runs['without Archaea'] = (np.where(g == 'Archaea', 0.0, M['Xref']), M['Y'], 'both', None)
    X = M['Xref'].copy()
    X[np.ix_(M['prey'], con)] = 0.0
    runs['prey-type chains out of consumers'] = (X, M['Y'], 'both', None)
    runs['positive mode only'] = (Ms['pos']['Xref'], Ms['pos']['Y'], 'pos', None)
    X = M['Xref'].copy()
    X[M['mode'] == 'NEG'] *= S['bridge_cultures'] / S['bridge_soils']
    runs['cultures with their own link'] = (X, M['Y'], 'both', None)
    runs['tau 0.10'] = (M['Xref'], M['Y'], 'both', 0.10)
    runs['raw positive table (E5u only)'] = (Ms['raw']['Xref'], Ms['raw']['Y'], 'raw', None)
    # added after the first soil result (exploratory)
    ps = (M['cls'] == 'PS')[:, None]
    runs['without PS'] = (np.where(ps, 0.0, M['Xref']), np.where(ps, 0.0, M['Y']), 'both', None)
    runs['no retention limit (E5u only)'] = (Ms['all']['Xref'], Ms['all']['Y'], 'raw', None)
    rr = {(r['mode'], r['lipid_class']): float(r['used']) for r in csv.DictReader(open(f'{work}/ceiling_build/out/responses.csv'))}
    f = np.array([rr.get((m, c), 1.0) for m, c in zip(M['mode'], M['cls'])])[:, None]
    runs['no class response'] = (M['Xref'] * f, M['Y'] * f, 'both', None)
    J, conv = [], []
    for n, (X, Y, v, tau) in runs.items():
        conv += [dict(run=n, **r) for r in factors(X, lab)]
        for model in ('E5u',) if v == 'raw' else ('Ceiling-6', 'E5u'):
            st = dict(ST.get(v, {}), **({'tau': tau} if tau else {}))
            Xc, gc = columns(X, lab, 'culture' if model == 'E5u' else st['columns'])
            for j, so in enumerate(M['soils']):
                J.append(((n, so), model, Xc, gc, Y[:, j] / Y[:, j].sum(), st))
    ctx = get_context('fork')
    with ctx.Pool(ncpu) as pool:
        dump(f'{out}/soil_fits.csv.gz', ['run', 'soil', 'model'] + G6 + ['Consumers', 'unknown'], pool.map(_soil, J, chunksize=1))
    write(f'{out}/factors.csv', conv)
    # which lipids and cultures carry each group's part (E5u, main matrix, mean of the 12 soils)
    Xc, gc = columns(M['Xref'], lab, 'culture')
    A, cw = np.zeros((len(M['Y']), 6)), np.zeros(len(gc))
    for j in range(12):
        y = M['Y'][:, j] / M['Y'][:, j].sum()
        w, u = e5u(Xc, y)
        cw += w / 12
        r = y / np.maximum(Xc @ w + u * (y > 0) / (y > 0).sum(), EPS)
        A += np.array([r * (Xc[:, gc == n] @ w[gc == n]) for n in G6]).T / 12
    F = [r for r in csv.DictReader(gzip.open(f'{work}/ceiling_build/out/features.csv.gz', 'rt')) if r['matrix'] == 'both']
    assert len(F) == len(A) and [r['row'] for r in F] == list(M['row'])
    write(f'{out}/carriers.csv.gz', [dict(mode=r['mode'], row=r['row'], lipid_class=r['lipid_class'], name=r['name'], rt=r['rt'], **{n: f'{100 * A[i, k]:.5g}' for k, n in enumerate(G6)}) for i, r in enumerate(F)])
    ok = M['Xref'].sum(0) > 0
    write(f'{out}/culture_weights.csv', [dict(unit=u, genus=q, group=n, weight_pct=f'{100 * x:.5g}') for u, q, n, x in zip(M['units'][ok], M['genus'][ok], gc, cw)])
    # cultures resampled within phylum: fits and conversion factors are kept apart (the factors use all cultures)
    rng, rows = np.random.default_rng(20261209), []
    with ctx.Pool(ncpu) as pool:
        for b0 in range(0, 200, 20):
            J = []
            for b in range(b0, b0 + 20):
                cols = np.concatenate([rng.choice(np.nonzero(lab == p)[0], size=int((lab == p).sum())) for p in PHYLA if (lab == p).any()])
                for model in ('Ceiling-6', 'E5u'):
                    Xc, gc = columns(M['Xref'][:, cols], lab[cols], 'culture' if model == 'E5u' else ST['both']['columns'])
                    J += [((b, so), model, Xc, gc, M['Y'][:, j] / M['Y'][:, j].sum(), ST['both']) for j, so in enumerate(M['soils'])]
            rows += pool.map(_soil, J, chunksize=2)
    dump(f'{out}/soil_boot.csv.gz', ['bootstrap', 'soil', 'model'] + G6 + ['Consumers', 'unknown'], rows)
    # solver check: mixtures of two cultures that are in the references
    rng, J, T = np.random.default_rng(20261210), [], []
    ok = np.nonzero(M['Xref'].sum(0) > 0)[0]
    Xc, gc = columns(M['Xref'], lab, 'culture')
    bg = (M['Y'] / M['Y'].sum(0)).mean(1)
    for q in range(40):
        a, b = rng.choice(ok, 2, replace=False)
        f = rng.uniform(0.2, 0.8)
        y = f * M['Xref'][:, a] / M['Xref'][:, a].sum() + (1 - f) * M['Xref'][:, b] / M['Xref'][:, b].sum()
        sh = bg[rng.permutation(len(bg))]
        t = [float(f * (g[a] == n) + (1 - f) * (g[b] == n)) for n in G6]
        for beta in (0.0, 0.8):
            for model in ('Ceiling-6', 'E5u'):
                J.append(((q, beta), model, Xc, gc, (1 - beta) * y + beta * sh / sh.sum(), ST['both']))
                T.append(t)
    with ctx.Pool(ncpu) as pool:
        rows = [r + t for r, t in zip(pool.map(_soil, J, chunksize=2), T)]
    dump(f'{out}/self_check.csv.gz', ['mix', 'background', 'model'] + G6 + ['Consumers', 'unknown'] + [f'true_{n}' for n in G6], rows)


def main(a):
    cmd, t3, t3neg, out, commit = a[:5]
    os.makedirs(out, exist_ok=True)
    t = time.time()
    if cmd == 'build':
        build(t3, t3neg, out, commit, a[5])
    elif cmd == 'bench':
        bench(out, a[5], int(a[6]), int(a[7]))
        json.dump({'step': 'ceiling_bench', 'code_commit': commit}, open(f'{out}/run.json', 'w'))
    elif cmd == 'soils':
        soils(out, a[5], a[6], int(a[7]))
        json.dump({'step': 'ceiling_soils', 'code_commit': commit, 'setting': json.loads(a[6])}, open(f'{out}/run.json', 'w'))
    else:
        raise SystemExit(f'unknown command {cmd}')
    print('done', cmd, round(time.time() - t), 's')
