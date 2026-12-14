#!/usr/bin/env python3
"""Map MS-DIAL identifications onto the step-3 rows of the joint-aligned table and build one name per row (T12, Task 3).

Matching: the corrected mzML already sit on the joint RT and m/z axes, so each MS/MS-matched identification of an injection goes to
the nearest step-3 row present in that injection within 5 ppm and 0.3 min (nearest by ppm, then RT); without such a row, to the nearest
step-3 row in the window that MZmine did not record in that injection (gap-filled; flag 'gap'). Row ids stay strings ('L'-prefixed
linked rows). Changed on 6 November from 0.15 min and present rows only (the rule of t3_map_lipidsearch.py): check_matching.py found
that rule lost 35 % (positive) / 20 % (negative) of the identifications, half to MZmine gaps, most of the rest within 0.3 min.
Consensus per row over its matched files, each level needing a strict majority (> 50 % of the files):
  Gold   the most frequent molecular species (the part after '|' of 'sum|species' names, or a one-chain lipid);
  Silver otherwise the most frequent species key (sum composition);
  Bronze otherwise the most frequent class; rows with no majority class get no name.
Usage (on LiSC, PYTHONPATH holding t3lib.py and t3pol.py):
  map_rows.py MODE STEP3_ROWS PRESENCE_LONG FILES_TSV EXPORT_DIR OUT.csv
"""
import bisect, csv, os, sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse import lipid_level, read_msdial_peaks  # noqa: E402

PPM, DRT = 5.0, 0.3


def match_file(peaks, present, ppm=PPM, drt=DRT, all_rows=None):
    """[(row id, peak)] for the MS/MS-matched peaks of one injection; present = [(row id, mz, rt)] of rows present in it. With all_rows
    (every step-3 row), a peak without a present row in the window falls back to the nearest row of all_rows; peak['gap'] says which."""
    def index(rs):
        rs = sorted(rs, key=lambda r: r[1]); return rs, [r[1] for r in rs]
    pres = index(present); every = index(all_rows) if all_rows is not None else None
    def nearest(p, idx):
        rows, mzs = idx; tol = p['mz'] * ppm * 1e-6
        lo, hi = bisect.bisect_left(mzs, p['mz'] - tol), bisect.bisect_right(mzs, p['mz'] + tol)
        cand = [r for r in rows[lo:hi] if abs(r[2] - p['rt']) <= drt]
        return min(cand, key=lambda r: (abs(r[1] - p['mz']) / p['mz'], abs(r[2] - p['rt']))) if cand else None
    out = []
    for p in peaks:
        if not p['msms_matched']:
            continue
        best = nearest(p, pres); gap = False
        if best is None and every is not None:
            best = nearest(p, every); gap = True
        if best is not None:
            p['gap'] = gap; out.append((best[0], p))
    return out


def _species_name(name):
    """Molecular-species name of an MS-DIAL name, or '' when it gives only the sum composition."""
    cls, key, tier = lipid_level(name)
    if tier != 'Gold':
        return ''
    return name.partition('|')[2] or name


def _majority(values, n):
    c = Counter(v for v in values if v)
    if not c:
        return '', 0.0
    v, k = c.most_common(1)[0]
    return (v, k / n) if k / n > 0.5 else ('', k / n)


def row_consensus(hits):
    """{row id: {name, lipid_class, tier, n_files, agreement}} from {row id: [MS/MS-matched peaks, one per file]}."""
    out = {}
    for rid, ps in hits.items():
        n = len(ps); lv = [lipid_level(p['name']) for p in ps]
        for tier, vals in (('Gold', [_species_name(p['name']) for p in ps]), ('Silver', [l[1] for l in lv]), ('Bronze', [l[0] for l in lv])):
            name, agr = _majority(vals, n)
            if name:
                cls = lipid_level(name)[0] if tier != 'Bronze' else name
                out[rid] = dict(name=name, lipid_class=cls, tier=tier, n_files=n, agreement=round(agr, 3))
                break
    return out


def main():
    mode, rows_p, pres_p, files_p, exp_dir, out_p = sys.argv[1:7]
    pos = {r['feature_id']: (float(r['mz']), float(r['rt'])) for r in csv.DictReader(open(rows_p))}
    batch = {l.split('\t')[0]: l.split('\t')[1] for l in open(files_p) if '\t' in l}
    present = defaultdict(list)
    for r in csv.DictReader(open(pres_p)):
        f = r['feature_id']
        if f in pos:
            present[r['injection']].append((f, *pos[f]))
    every = [(f, *v) for f, v in pos.items()]
    hits, hit_batches, n_inj, n_gap = defaultdict(list), defaultdict(set), 0, 0
    for inj in sorted(os.listdir(exp_dir)):
        peaks = read_msdial_peaks(os.path.join(exp_dir, inj, f'{inj}.msdial'))
        if not peaks or inj not in present:
            continue
        n_inj += 1
        for rid, p in match_file(peaks, present[inj], all_rows=every):
            hits[rid].append(p); hit_batches[rid].add(batch.get(inj, '')); n_gap += p['gap']
    cons = row_consensus(hits)
    with open(out_p, 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['feature_id', 'name', 'lipid_class', 'tier', 'n_files', 'agreement', 'batches'])
        for rid in sorted(cons):
            c = cons[rid]
            w.writerow([rid, c['name'], c['lipid_class'], c['tier'], c['n_files'], c['agreement'], ';'.join(sorted(b for b in hit_batches[rid] if b))])
    print(mode, f'{n_inj} injections mapped; {sum(map(len, hits.values())):,} identifications on rows ({n_gap:,} gap-filled); '
          f'rows named {len(cons):,}:', dict(Counter(c['tier'] for c in cons.values())))


if __name__ == '__main__':
    main()
