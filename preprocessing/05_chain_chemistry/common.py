"""Shared definitions of step 13 (DECISIONS.md)."""
from collections import defaultdict
import numpy as np
import pandas as pd

SC = '<WORK_DIR>/soil_community/'
NEG = '<WORK_DIR>/sla_reprocess/t3neg/'
GROUP = {'Actinomycetota': 'Bacteria', 'Bacillota': 'Bacteria', 'Pseudomonadota': 'Bacteria', 'Methanobacteriota': 'Archaea',
         'Thermoproteota': 'Archaea', 'Chlorophyta': 'Viridiplantae', 'Streptophyta': 'Viridiplantae', 'Discosea': 'Protists',
         'Evosea': 'Protists', 'Heterolobosea': 'Protists', 'Ascomycota': 'Fungi', 'Basidiomycota': 'Fungi', 'Mucoromycota': 'Fungi',
         'Arthropoda': 'Animalia', 'Mollusca': 'Animalia', 'Nematoda': 'Animalia'}
ORDER = list(GROUP)
SINGLE = {'Arthropoda', 'Chlorophyta', 'Mollusca', 'Nematoda', 'Evosea', 'Thermoproteota'}
DIACYL = ['PC', 'PE', 'PG', 'BMP', 'PI', 'PS', 'PA', 'MGDG', 'DGDG', 'SQDG', 'Glycerophospholipid', 'Glycerophospholipids']
PREY = {'15:0', '17:0', '17:1', '19:0', '19:1'}
EXCL = set(open(NEG + 'analysis_neg/surfactant_scan/exclude_rows_with_section13.txt').read().split())


def key(c):
    return tuple(int(x) for x in c.split(':'))


def total(pair):
    k = [key(c) for c in pair.split('_')]
    return f'{sum(a for a, _ in k)}:{sum(b for _, b in k)}'


def is_prey(pair):
    ch = pair.split('_')
    return any(c in PREY for c in ch) and not any(key(c)[0] >= 18 and key(c)[1] >= 2 for c in ch)


def nonprey(p, s):
    return {x for x in s if not is_prey(x[1])} if GROUP[p] in ('Protists', 'Animalia') else s


def _raw(s):
    return {x.rsplit('=', 1)[0]: float(x.rsplit('=', 1)[1]) for x in s.split(';')} if isinstance(s, str) and s else {}


def load(filtered=True):
    U = pd.read_csv(SC + 'negchains_units/out/unit_values.csv', dtype={'row': str})
    if filtered:
        U = U[~U.row.isin(EXCL)].copy()
    U['raw'] = U.pair_weights.map(_raw)
    U['frac'] = U.raw.map(lambda d: {p: w / sum(d.values()) for p, w in d.items()} if sum(d.values()) > 0 else {})
    if filtered:                                                 # rows whose only pairs came from excluded rows do not exist
        U = U[U.row.isin(U[U.frac.map(len) > 0].row)]
    return U


def means(U, by):
    """Mean own fractions per (row, by)."""
    acc, n = defaultdict(lambda: defaultdict(float)), defaultdict(int)
    for r, b, f in zip(U.row, U[by], U.frac):
        if f:
            n[(r, b)] += 1
            for p, w in f.items():
                acc[(r, b)][p] += w
    return {k: {p: w / n[k] for p, w in d.items()} for k, d in acc.items()}


def expand(d, U, fill='own'):
    """One line per unit, row and pair: value = per-mg x fraction. Values without a pair are left out."""
    pm = means(U, 'phylum') if fill == 'phylum' else {}
    L = []
    for r in d.itertuples():
        f = r.frac or pm.get((r.row, r.phylum), {})
        L += [(r.unit, r.phylum, r.row, r.lipid_class, p, r.per_mg * w) for p, w in f.items()]
    return pd.DataFrame(L, columns=['unit', 'phylum', 'row', 'lipid_class', 'pair', 'value'])


def species(U):
    """R5: phylum -> {(class, pair)}, and the rows behind each."""
    A = pd.read_csv(SC + 'negchains_pairs/out/atlas_pairs.csv', dtype={'row': str})
    cnt = {(r.row, r.phylum): (r.spectra_with_pairs, _raw(r.pairs)) for r in A.itertuples() if isinstance(r.pairs, str)}
    cls = U.drop_duplicates('row').set_index('row').lipid_class
    S, rows = defaultdict(set), defaultdict(list)
    for (r, p), f in means(U, 'phylum').items():
        n, c = cnt.get((r, p), (0, {}))
        for q, w in f.items():
            if w >= 0.15 and (c.get(q, 0) >= 2 or (n and c.get(q, 0) >= 0.3 * n)):
                S[p].add((cls[r], q)); rows[(p, cls[r], q)].append(r)
    return S, rows


def led(U, fill='phylum'):
    """Hand-over definition: rows with >= 2 pairs (each >= 15 % of the row's summed phylum means) led by different groups."""
    nu = pd.read_csv(SC + 'negchains_units/out/units.csv').phylum.value_counts()
    E = expand(U, U, fill)
    E['v'] = E.value / E.phylum.map(nu); E['g'] = E.phylum.map(GROUP)
    tot = (U.per_mg / U.phylum.map(nu)).groupby(U.row).sum()
    g = E.groupby(['row', 'pair', 'g']).v.sum().reset_index()
    t = g.groupby(['row', 'pair']).v.sum().reset_index()
    top = g.sort_values('v').groupby(['row', 'pair']).g.last().rename('top').reset_index()
    t = t.merge(top, on=['row', 'pair'])
    m = t[t.v >= 0.15 * t.row.map(tot)]
    k = m.groupby('row').agg(n=('pair', 'size'), g=('top', 'nunique'))
    return set(k[(k.n >= 2) & (k.g >= 2)].index), E, m


def gate():
    U = load(False)
    L, E, _ = led(U)
    unres = U[~pd.Series([bool(f) for f in U.frac], index=U.index)]
    pm = means(U, 'phylum')
    un = {r for r, p in zip(unres.row, unres.phylum) if (r, p) not in pm}
    return dict(rows=int(U.row.nunique()), isomer_columns=int(len(E.drop_duplicates(['row', 'pair'])) + len(un)), led_by_different_groups=len(L))
