"""Chain profiles, group-typical chains, shared features, bacterial-type share per culture (DECISIONS.md R4-R9, R11). Usage: profiles.py OUT COMMIT"""
import itertools, json, sys
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from common import *                                             # noqa: F401,F403
out, commit = sys.argv[1:3]
UV = load(); SP, _ = species(UV)
PHY = [p for p in ORDER if GROUP[p] != 'Archaea']; CONS = ('Protists', 'Animalia')
E = {f: expand(UV[UV.phylum.isin(PHY)], UV, f) for f in ('own', 'phylum')}
CLN = {'Glycerophospholipid': 'unresolved phospholipid', 'Glycerophospholipids': 'unresolved phospholipid'}
for d in E.values():
    d['prey'] = d.pair.map(is_prey) & d.phylum.map(GROUP).isin(CONS)
    d['cls'] = d.lipid_class.replace(CLN)


def chains(d):
    x = d.assign(chain=d.pair.str.split('_'), v=d.value / 2).explode('chain')
    return x


def unit_profile(d):
    x = chains(d).pivot_table(index=['phylum', 'unit'], columns='chain', values='v', aggfunc='sum', fill_value=0)
    return 100 * x.div(x.sum(axis=1), axis=0)


def index(s):                                                    # s: chain -> %
    k = {c: key(c) for c in s.index}
    f = lambda t: float(sum(v for c, v in s.items() if t(*k[c])))  # noqa: E731
    return dict(saturated=f(lambda n, d: d == 0), odd=f(lambda n, d: n % 2 == 1), three_or_more_db=f(lambda n, d: d >= 3))


L, I, UP = [], [], {}
for fill, prey in itertools.product(E, ('without', 'with')):
    d = E[fill] if prey == 'with' else E[fill][~E[fill].prey]
    U = UP[(fill, prey)] = unit_profile(d)
    for p, g in U.groupby(level=0):
        m = g.mean()
        L += [(p, GROUP[p], 'signal', fill, prey, c, v) for c, v in m.items() if v > 0]
        I.append(dict(phylum=p, group=GROUP[p], weight='signal', fill=fill, prey_type=prey, units=len(g), top_chain=m.idxmax(), top_pct=m.max(), **index(m)))
for prey in ('without', 'with'):
    for p in PHY:
        s = nonprey(p, SP[p]) if prey == 'without' else SP[p]
        m = pd.Series([c for _, q in s for c in q.split('_')]).value_counts(); m = 100 * m / m.sum()
        L += [(p, GROUP[p], 'count', 'own', prey, c, v) for c, v in m.items()]
        I.append(dict(phylum=p, group=GROUP[p], weight='count', fill='own', prey_type=prey, units=2 * len(s), top_chain=m.idxmax(), top_pct=m.max(), **index(m)))
pd.DataFrame(L, columns=['phylum', 'group', 'weight', 'fill', 'prey_type', 'chain', 'pct']).round(3).to_csv(f'{out}/chain_profiles.csv', index=False)
IX = pd.DataFrame(I).rename(columns={'units': 'units_or_chains'}); IX.round(2).to_csv(f'{out}/chain_indices.csv', index=False)

C = []                                                           # item 2: per class, own chains, without prey-type
for (p, c), d in E['own'][~E['own'].prey].groupby(['phylum', 'cls']):
    n = 2 * len({(CLN.get(a, a), q) for a, q in nonprey(p, SP[p]) if CLN.get(a, a) == c})
    if n < 6:
        continue
    m = unit_profile(d).mean(); t = m.sort_values(ascending=False)
    C += [dict(phylum=p, group=GROUP[p], lipid_class=c, chains=n, units=d.unit.nunique(), chain=k, pct=v) for k, v in t.items() if v >= 1]
pd.DataFrame(C).round(2).to_csv(f'{out}/class_chains.csv', index=False)

SETS = {'13:0+15:0+17:0+19:0': (lambda n, d: n in (13, 15, 17, 19) and d == 0, ['Actinomycetota', 'Bacillota']),
        '17:1+19:1': (lambda n, d: n in (17, 19) and d == 1, ['Pseudomonadota']),
        'C20+, >=2 db': (lambda n, d: n >= 20 and d >= 2, ['Discosea', 'Evosea', 'Arthropoda', 'Mollusca', 'Nematoda', 'Chlorophyta']),
        '16:1': (lambda n, d: (n, d) == (16, 1), ['Streptophyta', 'Chlorophyta']), '18:3': (lambda n, d: (n, d) == (18, 3), ['Streptophyta', 'Chlorophyta']),
        '18:2': (lambda n, d: (n, d) == (18, 2), ['Ascomycota', 'Basidiomycota', 'Mucoromycota'])}
SETS['C20+, >=3 db (beside)'] = (lambda n, d: n >= 20 and d >= 3, SETS['C20+, >=2 db'][1])
Y, TS = [], []
for prey in ('without', 'with'):
    M = UP[('own', prey)].groupby(level=0).mean()
    for s, (f, ex) in SETS.items():
        v = M[[c for c in M.columns if f(*key(c))]].sum(axis=1); r = v.drop('Heterolobosea'); rk = r.rank(ascending=False)
        Y += [dict(prey_type=prey, set=s, phylum=p, group=GROUP[p], pct=x, expected=int(p in ex)) for p, x in v.items()]
        a, b = r[ex], r.drop(ex)
        TS.append(dict(prey_type=prey, set=s, expected=';'.join(ex), ranks=';'.join(str(int(rk[p])) for p in ex), phyla=len(r), mean_expected=a.mean(),
                       mean_other=b.mean(), highest_other=f'{b.idxmax()} {b.max():.1f}', p=mannwhitneyu(a, b, method='exact').pvalue))
T = pd.DataFrame(TS); T['q'] = np.nan
for prey in ('without', 'with'):
    k = (T.prey_type == prey) & ~T.set.str.contains('beside'); p = T.p[k].sort_values(); n = len(p)
    T.loc[p.index, 'q'] = np.minimum.accumulate((p.to_numpy() * n / np.arange(1, n + 1))[::-1])[::-1]
pd.DataFrame(Y).round(3).to_csv(f'{out}/typical_chains.csv', index=False); T.round(4).to_csv(f'{out}/typical_tests.csv', index=False)

# item 4
X = E['own'].copy(); X['g'] = X.phylum.map(GROUP)
nu = pd.read_csv(SC + 'negchains_units/out/units.csv').phylum.value_counts()
ut = X.groupby(['row', 'unit']).value.sum(); X['f'] = X.value / [ut[k] for k in zip(X.row, X.unit)]
nun = X.groupby(['row', 'g']).unit.nunique()
mf = X.groupby(['row', 'cls', 'g', 'pair']).agg(f=('f', 'sum'), v=('value', 'sum')).reset_index()
mf['units'] = [nun[k] for k in zip(mf.row, mf.g)]; mf['mean_share'] = 100 * mf.f / mf.units
mf['signal_share'] = 100 * mf.v / mf.groupby(['row', 'g']).v.transform('sum')
gs = UV[UV.phylum.isin(PHY)].assign(v=lambda d: d.per_mg / d.phylum.map(nu), g=lambda d: d.phylum.map(GROUP)).groupby(['row', 'g']).v.sum()
mf['group_signal'] = [gs[k] for k in zip(mf.row, mf.g)]
ok = mf[mf.units >= 2]; top = ok.sort_values('mean_share').groupby(['row', 'g']).tail(1)
k = top.groupby('row').agg(groups=('g', 'size'), pairs=('pair', 'nunique')); D = set(k[k.pairs >= 2].index)
S = ok.set_index(['row', 'g', 'pair']).signal_share.to_dict(); ex = []
for r, d in top[top.row.isin(D)].groupby('row'):
    for a, b in itertools.combinations(d.itertuples(), 2):
        if a.pair != b.pair and min(a.signal_share, b.signal_share) >= 60 and max(S.get((r, b.g, a.pair), 0), S.get((r, a.g, b.pair), 0)) <= 20:
            ex.append((min(a.group_signal, b.group_signal), r, a.cls, total(a.pair), a.g, a.pair, b.g, b.pair))
ex.sort(reverse=True); pick, seen, nc = [], set(), {}
for e in ex:
    if e[1] in seen or nc.get(e[2], 0) >= 3 or len(pick) == 10:
        continue
    seen.add(e[1]); nc[e[2]] = nc.get(e[2], 0) + 1; pick.append(e)
tg = mf[(mf.cls == 'PG') & (mf.pair.map(total) == '34:1')].drop_duplicates(['row', 'g']).groupby('row').group_signal.sum().idxmax()
rows = [e[1] for e in pick] + ([tg] if tg not in seen else [])
nm = pd.read_csv(f'{out}/row_names.csv', dtype={'row': str}).set_index('row')
Z = mf[mf.row.isin(rows) & (mf.signal_share >= 1)].copy(); Z['lipid'] = [f'{c} {total(q)}' for c, q in zip(Z.cls, Z.pair)]
Z['mz'], Z['rt'] = Z.row.map(nm.mz), Z.row.map(nm.rt); Z['rank'] = Z.row.map({r: i + 1 for i, r in enumerate(rows)}); Z['rule'] = np.where(Z.row.isin(seen), 'selected by R9', 'named in the task')
Z['bacterial_type_in_consumer'] = [int(is_prey(q) and g in CONS) for q, g in zip(Z.pair, Z.g)]
Z.drop(columns=['f', 'v']).sort_values(['rank', 'g', 'signal_share'], ascending=[True, True, False]).round(3).to_csv(f'{out}/shared_examples.csv', index=False)

# panel d
O = expand(UV, UV, 'own'); t = O.groupby(['unit', 'phylum']).value.sum(); q = O[O.pair.map(is_prey)].groupby(['unit', 'phylum']).value.sum().reindex(t.index, fill_value=0)
B = (100 * q / t).rename('pct').reset_index(); B['group'] = B.phylum.map(GROUP); B.round(3).to_csv(f'{out}/bacterial_type_units.csv', index=False)
def kind(q):
    """Chain type of a bacterial-type pair: C17/C19 monoene mass, odd saturated, or both."""
    c = q.split('_'); sat, mono = any(x in ('15:0', '17:0', '19:0') for x in c), any(x in ('17:1', '19:1') for x in c)
    return 'none' if not is_prey(q) else 'both' if sat and mono else 'odd_saturated' if sat else 'c17_c19_monoene'


O['kind'] = O.pair.map(kind)
K = 100 * O.pivot_table(index=['phylum', 'unit'], columns='kind', values='value', aggfunc='sum', fill_value=0).div(O.groupby(['phylum', 'unit']).value.sum(), axis=0)
K.drop(columns='none').round(3).reset_index().to_csv(f'{out}/bacterial_type_split.csv', index=False)
W = led(UV)[0]
json.dump(dict(commit=commit, led_by_different_groups=len(W), rows_two_groups=int((k.groups >= 2).sum()), direct_definition=len(D), clear_pairs=len({e[1] for e in ex}),
               pg341_row=tg), open(f'{out}/profiles.json', 'w'), indent=1)
pd.set_option('display.width', 250, 'display.max_columns', 30, 'display.max_rows', 300)
print(open(f'{out}/profiles.json').read()); print(IX[(IX.fill == 'own')].round(1).to_string()); print(T.round(3).to_string())
print(Z[['rank', 'row', 'lipid', 'g', 'units', 'pair', 'signal_share', 'mean_share', 'group_signal', 'rule', 'bacterial_type_in_consumer']][Z.signal_share >= 10].sort_values(['rank', 'g']).round(1).to_string())
print(B[B.unit.str.contains('LHKa|ECOLI')].to_string())
