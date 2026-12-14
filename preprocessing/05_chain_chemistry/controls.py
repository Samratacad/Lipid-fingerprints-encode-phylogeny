"""Gate, coverage and controls of step 13 (DECISIONS.md R1-R6, R10-R12, R15). Usage: controls.py OUT COMMIT ATLAS_NEG.csv"""
import json, re, sys
from collections import Counter, defaultdict
import numpy as np
import pandas as pd
from common import *                                             # noqa: F401,F403

out, commit, atlas = sys.argv[1:4]
res = dict(commit=commit)
# ---- gate: the unfiltered hand-over reproduces the recorded counts (phylum fill)
res['gate'] = gate()
assert res['gate'] == dict(rows=3045, isomer_columns=9103, led_by_different_groups=255), res['gate']
UV = load()
res['contaminant_rows_among_handover_rows'] = int(load(False).row.isin(EXCL).sum())
res['rows_with_own_pairs'] = int(UV.row.nunique())            # the other rows have pairs only in units where the row is not called present
SP, support = species(UV)                                        # phylum -> {(class, pair)}
T = pd.read_csv(f'{out}/unit_totals.csv').set_index('unit')
RP = pd.read_csv(f'{out}/row_phylum.csv', dtype={'row': str})
DI = [c for c in DIACYL if c in T.columns]
read = UV[UV.frac.map(len) > 0].groupby('unit').per_mg.sum().reindex(T.index).fillna(0)
mem = T[DI].sum(axis=1)
at = pd.read_csv(atlas, dtype={'feature_id': str})
at = at[~at.feature_id.isin(EXCL)]
pr_rows = UV[UV.frac.map(len) > 0].groupby('phylum').row.agg(set)
cov = []
for p in ORDER:
    u = T.index[T.phylum == p]; b = sorted(set(T.batch[u])); s = SP.get(p, set()); a = at[at.phylum == p].feature_id
    nm = nonprey(p, s)
    rr = pr_rows.get(p, set())
    cov.append(dict(phylum=p, group=GROUP[p], units=len(u), batches=len(b), single_batch=int(p in SINGLE), units_with_pairs=int((read[u] > 0).sum()),
        membrane_rows=int(RP[(RP.phylum == p) & RP.lipid_class.isin(DI)].row.nunique()), rows_with_pair=len(rr), species=len(s), chains=2 * len(s),
        distinct_chains=len({c for _, q in s for c in q.split('_')}), chains_without_prey_type=2 * len(nm),
        pct_all_signal=100 * (read[u] / T.all_signal[u]).mean(), pct_all_signal_pooled=100 * read[u].sum() / T.all_signal[u].sum(),
        pct_membrane_signal=100 * (read[u] / mem[u]).mean(), pct_membrane_signal_pooled=100 * read[u].sum() / mem[u].sum(),
        membrane_pct_of_all=100 * (mem[u] / T.all_signal[u]).mean(), CL_pct_of_all=100 * (T.CL[u] / T.all_signal[u]).mean(),
        CL_rows=int(RP[(RP.phylum == p) & (RP.lipid_class == 'CL')].row.nunique()),
        biomarkers=len(a), biomarkers_with_pair=len(set(a) & rr)))
COV = pd.DataFrame(cov)
COV['biomarker_pct'] = 100 * COV.biomarkers_with_pair / COV.biomarkers
COV.round(2).to_csv(f'{out}/coverage.csv', index=False)
ok = COV[(COV.chains >= 15) & (COV.group != 'Archaea')].phylum.tolist()
res['phyla_15_chains'] = ok

# ---- Gold names
NM = pd.read_csv(f'{out}/row_names.csv', dtype={'row': str}, keep_default_na=False).set_index('row')
W = defaultdict(Counter)
for r in UV.itertuples():
    W[r.row].update(r.raw)
main = {r: c.most_common(1)[0][0] for r, c in W.items() if c}
big = {r: {p for p, v in c.items() if v >= 0.15 * sum(c.values())} for r, c in W.items() if c}


def named(s, cls):
    m = re.match(r'^([A-Za-z0-9\-]+)[ (]+([^)]*)\)?', s or '')
    if not m or m.group(1) != cls:
        return None
    ch = [c.strip() for c in re.split(r'[_/]', m.group(2))]
    if len(ch) != 2 or not all(re.match(r'^([A-Za-z]+-?)?\d+:\d+', c) for c in ch):
        return None
    pl = all(re.match(r'^\d+:\d+$', c) for c in ch)
    if pl:
        ch = sorted(ch, key=key)
    return '_'.join(ch), int(pl and all(10 <= key(c)[0] <= 26 for c in ch))


G = []
for r in main:
    n = NM.loc[r]
    for s in (n.ls_molecule, n.mzmine_name, n['name']):
        q = named(s, n.lipid_class)
        if q and n.tier in ('Gold', 'Silver'):
            G.append(dict(row=r, lipid_class=n.lipid_class, tier=n.tier, source=n.source, named=q[0], readable=q[1], main=main[r], n_pairs=len(W[r]),
                          match=int(q[0] == main[r]), among15=int(q[0] in big[r]), among_any=int(q[0] in W[r]), sum=total(main[r])))
            break
G = pd.DataFrame(G)
G.to_csv(f'{out}/gold_names.csv', index=False)
rng = np.random.default_rng(20261207)


def chance(d, by):
    v = np.zeros(1000)
    for _, g in d.groupby(by):
        a, b = g.named.to_numpy(), g.main.to_numpy()
        v += [(rng.permutation(a) == b).sum() for _ in range(1000)]
    return dict(mean_pct=100 * v.mean() / len(d), max_pct=100 * v.max() / len(d))


def agree(d):
    return dict(n=len(d), match_pct=100 * d.match.mean(), among15_pct=100 * d.among15.mean(), among_any_pct=100 * d.among_any.mean(),
                shuffled_in_class=chance(d, ['lipid_class']), shuffled_in_class_and_sum=chance(d, ['lipid_class', 'sum'])) if len(d) else dict(n=0)


gold = G[G.tier == 'Gold']
res['gold_primary'] = agree(gold)
# added after the first result: without strata that hold one name only, where a shuffle changes nothing
k = gold.groupby(['lipid_class', 'sum']).named.transform('nunique') >= 2
res['gold_strata_with_2_names'] = agree(gold[k])
res['gold_wrong_sum'] = int(sum(total(n) != s if re.match(r'^\d+:\d+_\d+:\d+$', n) else 1 for n, s in zip(gold.named[gold["match"] == 0], gold['sum'][gold["match"] == 0])))
res['gold_readable_names'] = agree(gold[gold.readable == 1])
res['silver'] = agree(G[G.tier == 'Silver'])
res['gold_by_class'] = {c: dict(n=len(d), match_pct=100 * d.match.mean(), among15_pct=100 * d.among15.mean()) for c, d in gold.groupby('lipid_class')}
res['gold_by_source'] = {c: dict(n=len(d), match_pct=100 * d.match.mean()) for c, d in gold.groupby('source')}
res['gold_same_sum_rows'] = {str(k): dict(n=len(d), match_pct=100 * d.match.mean()) for k, d in gold.groupby(gold.n_pairs.clip(upper=4))}

# ---- prey flag
P = []
for p in ORDER:
    if GROUP[p] not in ('Protists', 'Animalia'):
        continue
    for fill in ('own', 'phylum'):
        sh = []
        for u, d in expand(UV[UV.phylum == p], UV, fill).groupby('unit'):
            sh.append(d[d.pair.map(is_prey)].value.sum() / d.value.sum())
        P.append(dict(phylum=p, fill=fill, units=len(sh), prey_signal_pct=100 * np.mean(sh), prey_signal_min=100 * min(sh), prey_signal_max=100 * max(sh),
                      chains=2 * len(SP[p]), prey_chains=2 * (len(SP[p]) - len(nonprey(p, SP[p]))),
                      prey_chain_pct=100 * (1 - len(nonprey(p, SP[p])) / len(SP[p])) if SP[p] else np.nan))
PREY = pd.DataFrame(P)
PREY.round(2).to_csv(f'{out}/prey.csv', index=False)
own = PREY[(PREY.fill == 'own') & PREY.phylum.map(GROUP).eq('Protists')]
res['stops'] = dict(fewer_than_8_phyla=len(ok) < 8, gold_below_70=bool(res['gold_primary']['match_pct'] < 70),
                    prey_over_half=own[(own.prey_signal_pct > 50) | (own.prey_chain_pct > 50)].phylum.tolist())
json.dump(res, open(f'{out}/controls.json', 'w'), indent=1, default=float)
pd.set_option('display.width', 250, 'display.max_columns', 40)
print(COV.round(1).to_string()); print(PREY.round(1).to_string()); print(json.dumps(res, indent=1, default=float))
