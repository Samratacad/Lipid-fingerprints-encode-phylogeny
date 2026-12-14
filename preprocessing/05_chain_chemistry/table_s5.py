"""Supplementary Table S5 of step 13: Table_S5.xlsx from results/ (source of every sheet: last field of SH). Run: python table_s5.py"""
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
R = 'results/'; GL = {}                                              # group names as in the paper
SINGLE = 'Arthropoda Chlorophyta Evosea Mollusca Nematoda Thermoproteota'.split()
yes = lambda s: s.map({0: 'no', 1: 'yes'})                         # noqa: E731
c = pd.read_csv(R + 'coverage.csv'); c['single_batch'] = [int(p in SINGLE) for p in c.phylum]
A = pd.DataFrame({'Phylum': c.phylum, 'Group': c.group.replace(GL), 'Cultures': c.units, 'One batch': yes(c.single_batch), 'Membrane features detected': c.membrane_rows,
                  'Features with chain pair': c.rows_with_pair, 'Species (class and pair)': c.species, 'Chains': c.chains, 'Chains without bacterial-type lipids': c.chains_without_prey_type,
                  'Signal with chain pair, % of all lipids': c.pct_all_signal, 'Signal with chain pair, % of membrane lipids': c.pct_membrane_signal, 'Enriched features (negative mode)': c.biomarkers,
                  'Enriched features with chain pair': c.biomarkers_with_pair})
p = pd.read_csv(R + 'chain_profiles.csv', dtype={'chain': str}); p = p[p.fill == 'own']; p['carbons'] = p.chain.str.split(':').str[0].astype(int); p['double'] = p.chain.str.split(':').str[1].astype(int)
B = p.pivot_table(index=['phylum', 'group', 'prey_type', 'chain', 'carbons', 'double'], columns='weight', values='pct', fill_value=0).reset_index()
B = B[(B.signal >= .1) | (B['count'] >= .1)]; B['o'] = B.phylum.map({q: i for i, q in enumerate(c.phylum)}); cons = B.group.isin(['Protists', 'Animalia'])
B = B[cons | (B.prey_type == 'with')].sort_values(['o', 'prey_type', 'signal'], ascending=[True, False, False])
inc = B.prey_type.map({'with': 'included', 'without': 'excluded'}).where(B.group.isin(['Protists', 'Animalia']), 'not applicable')
B = pd.DataFrame({'Phylum': B.phylum, 'Group': B.group.replace(GL), 'Bacterial-type lipids': inc, 'Chain': B.chain, 'Carbons': B.carbons, 'Double bonds': B.double, '% of chain signal': B.signal, '% of chains counted': B['count']})
i = pd.read_csv(R + 'chain_indices.csv'); i = i[i.fill == 'own']; cons = i.group.isin(['Protists', 'Animalia']); i = i[cons | (i.prey_type == 'with')].copy(); i['o'] = i.phylum.map({q: k for k, q in enumerate(c.phylum)}); i = i.sort_values(['o', 'weight', 'prey_type'], ascending=[True, False, False])
I = pd.DataFrame({'Phylum': i.phylum, 'Group': i.group.replace(GL), 'Weighted by': i.weight, 'Bacterial-type lipids': i.prey_type.map({'with': 'included', 'without': 'excluded'}).where(i.group.isin(['Protists', 'Animalia']), 'not applicable'),
                  'Top chain': i.top_chain, 'Top chain, %': i.top_pct, 'Saturated, %': i.saturated, 'Odd-numbered, %': i.odd, 'Three or more double bonds, %': i.three_or_more_db})
k = pd.read_csv(R + 'class_chains.csv', dtype={'chain': str}); k['o'] = k.phylum.map({q: j for j, q in enumerate(c.phylum)}); k = k.sort_values(['lipid_class', 'o', 'pct'], ascending=[True, True, False])
C = pd.DataFrame({'Lipid class': k.lipid_class, 'Phylum': k.phylum, 'Group': k.group.replace(GL), 'Cultures': k.units, 'Chains counted': k.chains, 'Chain': k.chain, '% of chain signal in class': k.pct})
u = pd.read_csv(R + 'lyso_units.csv', dtype={'row': str}); u = u[u.chain_weights.notna() & ~u.phylum.isin(['Methanobacteriota', 'Thermoproteota'])]; y = []
for m in u.itertuples():                                           # per culture: feature signal x share of each chain
    h = dict(b.split('=') for b in m.chain_weights.split(';')); y += [(m.lipid_class, m.phylum, m.unit, m.row, n, m.per_mg * float(b) / sum(map(float, h.values()))) for n, b in h.items()]
y = pd.DataFrame(y, columns=['cls', 'phylum', 'unit', 'row', 'chain', 'v']); y['f'] = y.v / y.groupby(['cls', 'unit']).v.transform('sum'); nc = y.groupby(['cls', 'phylum']).agg(units=('unit', 'nunique'), rows=('row', 'nunique'))
y = (100 * y.groupby(['cls', 'phylum', 'chain']).f.sum() / nc.units).rename('pct').reset_index().join(nc, on=['cls', 'phylum']); y = y[(y.rows >= 3) & (y.pct >= 1)]; y['o'] = y.phylum.map({q_: j for j, q_ in enumerate(c.phylum)})
y = y.sort_values(['cls', 'o', 'pct'], ascending=[True, True, False]); L = pd.DataFrame({'Lipid class': y.cls, 'Phylum': y.phylum, 'Group': y.phylum.map(dict(zip(c.phylum, c.group))).replace(GL), 'Cultures': y.units, 'Features': y.rows, 'Chain': y.chain, '% of chain signal in class': y.pct})
t = pd.read_csv(R + 'typical_tests.csv'); t = t[~t.set.str.contains('beside')]
D = pd.DataFrame({'Chains': t.set.str.replace('>=', '≥').str.replace(' db', ' double bonds'), 'Bacterial-type lipids of protists and animals': t.prey_type.map({'with': 'included', 'without': 'excluded'}), 'Phyla expected high': t.expected.str.replace(';', ', '),
                  'Their ranks among 13 phyla': t.ranks.str.replace(';', ', '), 'Mean of expected phyla, %': t.mean_expected, 'Mean of other phyla, %': t.mean_other, 'Highest other phylum, %': t.highest_other, 'p (exact Mann-Whitney)': t.p, 'q (Benjamini-Hochberg)': t.q})
s = pd.read_csv(R + 'bacterial_type_split.csv'); G = dict(zip(c.phylum, c.group))
E = pd.DataFrame({'Phylum': s.phylum, 'Group': s.phylum.map(G).replace(GL), 'Culture': s.unit.str.replace(r'NEG$', '', regex=True), 'Pairs with 17:1 or 19:1, %': s.c17_c19_monoene, 'Pairs with 15:0, 17:0 or 19:0, %': s.odd_saturated,
                  'Pairs with one of each, %': s.both, 'All bacterial-type, %': s.c17_c19_monoene + s.odd_saturated + s.both}); E = E[E.Group != 'Archaea']
x = pd.read_csv(R + 'shared_examples.csv', dtype={'row': str, 'pair': str}).sort_values(['rank', 'g', 'signal_share'], ascending=[True, True, False])
F = pd.DataFrame({'Rank': x['rank'].where(x.rule == 'selected by R9', None), 'Feature': x.row, 'Lipid': x.lipid, 'm/z': x.mz, 'Retention time (min)': x.rt, 'Group': x.g.replace(GL), 'Cultures with chain pair': x.units, 'Chain pair': x.pair.str.replace('_', '/'),
                  "% of group's signal": x.signal_share, 'Mean % over cultures': x.mean_share, 'Feature signal of the group (per mg)': x.group_signal})
q = pd.read_csv(R + 'sphingoid_rows.csv', dtype={'row': str}); q = q[q.resolved == 1].drop_duplicates(['set', 'phylum', 'kind', 'base', 'acyl']); q['n'] = q.base.str.extract(r'(\d+):').astype(int)
q['cat'] = pd.cut(q.n, [0, 16, 17, 19], labels=['C14-C16', 'C17', 'C18-C19']).astype(str); z = q[q.set == 'target'].groupby(['phylum', 'cat']).size().unstack(fill_value=0).reindex(c.phylum).fillna(0).astype(int)
dm = {d: q[q.set == d].groupby('phylum').size().reindex(c.phylum).fillna(0).astype(int) for d in ('decoy+0.03', 'decoy-0.03')}
S = pd.DataFrame({'Phylum': c.phylum, 'Group': c.group.replace(GL), 'C14-C16 bases': z['C14-C16'].values, 'C17 bases': z['C17'].values, 'C18-C19 bases': z['C18-C19'].values, 'All species': z.sum(axis=1).values, 'Decoy species, ions +0.03 Da': dm['decoy+0.03'].values, 'Decoy species, ions -0.03 Da': dm['decoy-0.03'].values})
v = q[q.set == 'target'].copy(); v['o'] = v.phylum.map({a: j for j, a in enumerate(c.phylum)}); v = v.sort_values(['o', 'kind', 'n', 'base', 'acyl'])
V = pd.DataFrame({'Phylum': v.phylum, 'Class': v.kind, 'Sphingoid base': v.base, 'N-acyl chain': v.acyl, 'Spectra': v.scans_with_base, 'Annotation tier of class': v.tier})
a = pd.read_csv(R + 'archaeal_rows.csv', dtype={'row': str}); a = a[a.level == 'confirmed']
H = pd.DataFrame({'Phylum': a.phylum, 'Feature': a.row, 'm/z': a.mz, 'Retention time (min)': a.rt, 'Lipid': a['name'], 'Injections confirmed': a.confirmed, 'Cultures confirmed': a.units_confirmed})
SH = [('a Coverage', A, 'Cultures, features and signal with a readable chain pair per phylum', 'coverage.csv'), ('b Chains by phylum', B, 'Chains of membrane lipids per phylum; chains of 0.1 % or more', 'chain_profiles.csv'),
      ('c Indices', I, 'Saturated, odd-numbered and polyunsaturated chains per phylum, weighted by signal and by count', 'chain_indices.csv'), ('d Chains by class', C, 'Chains per lipid class and phylum; cells with at least six chains, chains of 1 % or more; bacterial-type lipids of protists and animals excluded', 'class_chains.csv'),
      ('e Lyso lipids', L, 'Chains of lyso lipids per class and phylum; cells with at least three features, chains of 1 % or more', 'lyso_units.csv'), ('f Typical chains', D, 'Chains expected to be high in given phyla, 13 phyla', 'typical_tests.csv'),
      ('g Bacterial-type lipids', E, 'Share of membrane lipid signal in bacterial-type lipids per culture', 'bacterial_type_split.csv'), ('h Shared features', F, 'Features whose main chain pair differs between organism groups: the ten highest-ranked, and PG 34:1', 'shared_examples.csv'),
      ('i Sphingoid bases', S, 'Sphingolipid species by length of the sphingoid base', 'sphingoid_rows.csv'), ('j Sphingolipid species', V, 'Sphingolipid species with a resolved base', 'sphingoid_rows.csv'), ('k Archaeols', H, 'Archaeol features confirmed by diagnostic ions in at least two injections', 'archaeal_rows.csv')]
w = Workbook(); r = w.active; r.title = 'README'; r.append(['Supplementary Table S5. Lipid chemistry of phyla']); r.append([]); r.append(['Sheet', 'Content']); [r.append([n, d]) for n, _, d, f in SH]; r.append([])
for m in ('Joint-aligned feature table. Chain pairs: negative mode, 124 cultures with dry mass. Sphingoid bases and archaeols: positive mode, 161 cultures.', 'Chains are assigned by mass: 13:0, 15:0, 17:0 and 19:0 may be straight or branched; 17:1 and 19:1 may carry a double bond or a cyclopropane ring.',
          'Bacterial-type lipid: at least one 15:0, 17:0, 17:1, 19:0 or 19:1 chain and no chain of 18 or more carbons with two or more double bonds.', 'Archaeal phyla have no acyl chain profile, because their membrane lipids are ethers.'):
    r.append([m])
r['A1'].font = Font(bold=True, size=13); [setattr(x_, 'font', Font(bold=True)) for x_ in r[3]]; r.column_dimensions['A'].width = 26; r.column_dimensions['B'].width = 110
for n, d, t_, _ in SH:
    h = w.create_sheet(n); h.append([t_]); h['A1'].font = Font(bold=True); h.append(list(d.columns))
    for row in d.itertuples(index=False):
        h.append([None if pd.isna(x_) else round(float(x_), 4 if 'm/z' == cn or cn[:2] in ('p ', 'q ') else 2) if isinstance(x_, float) else x_.item() if hasattr(x_, 'item') else x_ for cn, x_ in zip(d.columns, row)])
    for j, cn in enumerate(d.columns, 1):
        e = h.cell(2, j); e.font = Font(bold=True); e.fill = PatternFill('solid', fgColor='E8EDF2'); e.alignment = Alignment(wrap_text=True, vertical='top'); h.column_dimensions[get_column_letter(j)].width = min(max(12, d[cn].astype(str).str.len().max() + 2), 46)
    h.freeze_panes = 'A3'
open('TABLE_S5_SOURCES.md', 'w').write('# Sources of Table_S5.xlsx (built by table_s5.py)\n\n| Sheet | Source |\n|---|---|\n' + ''.join(f'| {n} | `results/{f}` |\n' for n, _, _, f in SH))
w.save('Table_S5.xlsx'); print({n: len(d) for n, d, _, _ in SH})
