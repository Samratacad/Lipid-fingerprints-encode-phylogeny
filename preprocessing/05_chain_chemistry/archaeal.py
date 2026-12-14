"""Archaeol and hydroxyarchaeol rows per phylum from the per-injection ArchLips levels of T12 (DECISIONS.md R14).
Usage: archaeal.py OUT COMMIT   (map_rows.py of T12 beside this file)"""
import csv, json, os, sys
from collections import Counter, defaultdict
from map_rows import match_file
out, commit = sys.argv[1:3]
T = '<WORK_DIR>/sla_reprocess/t3/'; SC = '<SCRATCH_DIR>/t12_archlips/scores/'
RANK = {'': 0, 'probable': 1, 'confirmed': 2}
EX = set(open(T + 'analysis_pos/surfactant_scan/exclude_rows.txt').read().split())
pos = {r['feature_id']: (float(r['mz']), float(r['rt'])) for r in csv.DictReader(open(T + 'step3r2/step3r_rows.csv')) if r['feature_id'] not in EX}
PH = {i: (r['phylum'], r['unit']) for r in csv.DictReader(open(T + 'analysis_pos/units.csv')) for i in r['injections'].split(';')}
pres = defaultdict(list)
for r in csv.DictReader(open(T + 'step3r2/step3r_presence_long.csv')):
    if r['injection'] in PH and r['feature_id'] in pos:
        pres[r['injection']].append((r['feature_id'], *pos[r['feature_id']]))
per = defaultdict(dict)
for i in PH:
    sp = [dict(mz=float(r['mz']), rt=float(r['rt']), msms_matched=True, level=r['level'], name=r['name'], cls=r['cls'],
               key=(RANK[r['level']], int(r['n_diag']), float(r['explained']))) for r in csv.DictReader(open(f'{SC}{i}.tsv'), delimiter='\t')]
    for f, p in match_file(sp, pres[i], drt=0.15):
        o = per[(f, PH[i][0])].get(i)
        if o is None or p['key'] > o['key']:
            per[(f, PH[i][0])][i] = p
w = csv.writer(open(f'{out}/archaeal_rows.csv', 'w'), lineterminator='\n')
w.writerow(['row', 'mz', 'rt', 'phylum', 'kind', 'class', 'name', 'injections_tested', 'confirmed', 'probable', 'units_confirmed', 'level'])
S = defaultdict(Counter)
for (f, p), d in sorted(per.items()):
    got = [(i, h) for i, h in d.items() if h['level']]
    if not got:
        continue
    c, k = Counter(h['cls'] for _, h in got).most_common(1)[0]
    if 'rchaeol' not in c or k / len(got) <= 0.5:
        continue
    mine = [(i, h) for i, h in got if h['cls'] == c]
    nm = Counter(h['name'] for _, h in mine).most_common(1)[0][0]
    nc = sum(h['level'] == 'confirmed' for _, h in mine); kind = 'hydroxyarchaeol' if '(OH)' in nm else 'archaeol'
    lev = 'confirmed' if nc >= 2 else 'one confirmed injection' if nc == 1 else 'probable only'
    w.writerow([f, *pos[f], p, kind, c, nm, len(d), nc, len(mine) - nc, len({PH[i][1] for i, h in mine if h['level'] == 'confirmed'}), lev])
    S[p][f'{kind}, {lev}'] += 1
json.dump(dict(commit=commit, phyla=S), open(f'{out}/archaeal.json', 'w'), indent=1)
print(json.dumps(S, indent=1))
