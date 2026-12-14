"""Size and sha256 of every input of step 13 (DECISIONS.md). Usage: pins.py OUT.tsv"""
import csv, glob, hashlib, os, sys
from multiprocessing import Pool
W = '<WORK_DIR>/'; S = '<SCRATCH_DIR>/'; N = W + 'sla_reprocess/t3neg/'; P = W + 'sla_reprocess/t3/'
L = [('handover', W + f'soil_community/{d}/out/{f}') for d, f in (('negchains_units', 'unit_values.csv'), ('negchains_units', 'units.csv'),
     ('negchains_units', 'summary.json'), ('negchains_pairs', 'atlas_pairs.csv'), ('negchains_pairs', 'summary.json'))]
L += [('table_neg', N + f) for f in ('annot/merged/annotations_neg.csv', 'step3r/step3r_rows.csv', 'step3r/step3r_presence_long.csv',
      'analysis_neg/units.csv', 'analysis_neg/enrichment_v2/units_used.csv', 'analysis_neg/surfactant_scan/exclude_rows_with_section13.txt')]
L += [('table_pos', P + f) for f in ('annot/merged/annotations_pos.csv', 'step3r2/step3r_rows.csv', 'step3r2/step3r_presence_long.csv',
      'analysis_pos/units.csv', 'analysis_pos/surfactant_scan/exclude_rows.txt')]
inj = lambda p: [i for r in csv.DictReader(open(p)) for i in r['injections'].split(';')]  # noqa: E731
L += [('ms2_neg', f'{N}chainms2/npz/{i}.npz') for i in inj(N + 'analysis_neg/units.csv')]
mz = {os.path.basename(p)[:-5]: p for p in glob.glob(S + 'sla_reprocess/mzml_corrected_full/POS/**/*.mzML', recursive=True)}
for i in inj(P + 'analysis_pos/units.csv'):
    L += [('mzml_pos', mz[i]), ('archlips_score', f'{S}t12_archlips/scores/{i}.tsv')]


def h(x):
    d = hashlib.sha256()
    with open(x[1], 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            d.update(b)
    return x[0], os.path.getsize(x[1]), d.hexdigest(), x[1]


with Pool(16) as p, open(sys.argv[1], 'w') as f:
    f.write('role\tbytes\tsha256\tLiSC path (read only)\n')
    for r in p.imap(h, L):
        f.write('\t'.join(map(str, r)) + '\n')
print(len(L), 'inputs pinned')
