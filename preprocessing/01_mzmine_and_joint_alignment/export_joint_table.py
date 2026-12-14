"""Pack the jointly aligned feature tables (SLA task T12) into compact files for MS2_paper/data.

Run on LiSC (Python 3 standard library only), from <WORK_DIR>/sla_reprocess:
    python3 export_joint_table.py t3/step3r2 POS out/
    python3 export_joint_table.py t3neg/step3r NEG out/

Writes, per mode:
  joint_<MODE>_calls.csv.gz   one line per present call: feature_id, injection, height, area (re-integrated, raw), log2_factor
                              (response correction, varies with retention time within an injection;
                              height_norm = height * 2**(-log2_factor), the same for area)
  joint_<MODE>_injections.csv injection, batch, group
  joint_<MODE>_rows.csv.gz    step3r_rows.csv unchanged (row columns, re-integration and QC flags)
  joint_<MODE>_tiers.csv.gz   tiers.csv unchanged
  joint_<MODE>_SOURCES.tsv    size and sha256 of every source file, and the check that the calls round-trip
The packed calls are read back and compared with the source; the script exits with an error if any call differs.
"""
import csv, gzip, hashlib, os, sys
from itertools import zip_longest

src, mode, out = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


log = [('file', 'bytes', 'sha256')]
for name in ('step3r_presence_long.csv', 'step3r_rows.csv', 'tiers.csv'):
    p = f'{src}/{name}'
    if os.path.exists(p):
        log.append((p, os.path.getsize(p), sha(p)))

# calls: keep raw height and area with the per-call factor; batch and group go to a small table
calls = f'{out}/joint_{mode}_calls.csv.gz'
KEEP = ['feature_id', 'injection', 'height', 'area', 'log2_factor']
inj, n, bad = {}, 0, 0
with open(f'{src}/step3r_presence_long.csv', newline='') as f, \
        gzip.open(calls, 'wt', newline='', compresslevel=9) as g:
    r = csv.DictReader(f)
    print('presence columns:', r.fieldnames)
    w = csv.writer(g, lineterminator='\n')
    w.writerow(KEEP)
    for row in r:
        v = (row['batch'], row['group'])
        if inj.setdefault(row['injection'], v) != v:
            bad += 1
        w.writerow([row[c] for c in KEEP])
        n += 1
with open(f'{out}/joint_{mode}_injections.csv', 'w', newline='') as f:
    w = csv.writer(f, lineterminator='\n')
    w.writerow(['injection', 'batch', 'group'])
    for i, v in sorted(inj.items()):
        w.writerow([i, *v])

# round trip: the packed calls must give back the source columns and the normalised height and area
# (tolerance 0.1 %: log2_factor is stored to 3 decimals, which alone allows 0.035 %)
differ, worst = 0, 0.0
with open(f'{src}/step3r_presence_long.csv', newline='') as f, gzip.open(calls, 'rt', newline='') as g:
    for a, b in zip_longest(csv.DictReader(f), csv.DictReader(g)):
        if a is None or b is None or any(a[c] != b[c] for c in KEEP):
            differ += 1
            continue
        k = 2 ** -float(b['log2_factor'])
        dev = 0.0
        for c in ('height', 'area'):
            want, got = float(a[c + '_norm']), float(b[c]) * k
            if want != got:
                dev = max(dev, abs(got - want) / max(abs(want), abs(got)))
        worst = max(worst, dev)
        differ += not dev <= 1e-3

for name, dest in (('step3r_rows.csv', 'rows'), ('tiers.csv', 'tiers')):
    p = f'{src}/{name}'
    if os.path.exists(p):
        with open(p, 'rb') as f, gzip.open(f'{out}/joint_{mode}_{dest}.csv.gz', 'wb', compresslevel=9) as g:
            g.write(f.read())

log.append(('calls', n, f'injections {len(inj)}; calls with a conflicting batch or group: {bad}'))
log.append(('round trip', n - differ, f'calls that differ: {differ}; largest relative deviation of height_norm or area_norm: {worst:.2e}'))
for name in sorted(os.listdir(out)):
    if name.startswith(f'joint_{mode}') and not name.endswith('SOURCES.tsv'):
        p = f'{out}/{name}'
        log.append((p, os.path.getsize(p), sha(p)))
with open(f'{out}/joint_{mode}_SOURCES.tsv', 'w') as f:
    for row in log:
        f.write('\t'.join(map(str, row)) + '\n')
print(mode, n, 'calls,', len(inj), 'injections; batch/group conflicts:', bad, '; round trip differs:', differ, f'(largest deviation {worst:.2e})')
if bad or differ:
    sys.exit('CHECK FAILED: do not use these files')
