"""Shared helpers for T3 (joint alignment): trace reading (as in T2) and monotone RT maps."""
import json, os, re, statistics as st, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

MIN_APEX = 1e4
GAP = 0.15
EDGE = 0.05
OFF_WIN, OFF_MIN_INT, READ_WIN = 20.0, 3e5, 8.0


def load_targets(path):
    return {t['name']: t for t in json.load(open(path))}


def file_offset(d, T):
    pts = []
    for name, t in T.items():
        best = None
        for rt, cents in d['traces'][name]:
            for m, i in cents:
                ppm = (m - t['mz']) / t['mz'] * 1e6
                if abs(ppm) <= OFF_WIN and (best is None or i > best[1]):
                    best = (ppm, i)
        if best and best[1] >= OFF_MIN_INT:
            pts.append(best)
    if not pts:
        return None
    pts.sort(); tot = sum(i for _, i in pts); acc = 0
    for ppm, i in pts:
        acc += i
        if acc >= tot / 2:
            return ppm


from t3pol import IS_STEP1, NEG as _NEG, NO_MS1 as _NO_MS1, qc_outliers as _qc_outliers   # polarity (SLA_POL)


def is_offset(d, T, anc, prior, rt_win=2.0, ppm_win=8.0, min_int=1e5, agree=3.0, min_n=3):
    """Mass offset of one injection from its deuterated standards only (joint alignment).
    Each standard: most intense centroid within rt_win of its batch anchor and within ppm_win of the
    batch prior offset. The offset is the median of the largest group of standards agreeing within
    `agree` ppm, if it has at least min_n members. Returns (offset or None, n agreeing, n read)."""
    vals = []
    for name, s1 in IS_STEP1.items():
        a = anc.get(s1)
        if a is None or name not in d['traces']:
            continue
        mz0 = T[name]['mz']; best = None
        for rt, cents in d['traces'][name]:
            if abs(rt - a) > rt_win:
                continue
            for m, i in cents:
                ppm = (m - mz0) / mz0 * 1e6
                if abs(ppm - prior) <= ppm_win and (best is None or i > best[1]):
                    best = (ppm, i)
        if best and best[1] >= min_int:
            vals.append(best[0])
    vals.sort()
    grp = []
    for k, v in enumerate(vals):
        c = [x for x in vals[k:] if x - v <= agree]
        if len(c) > len(grp):
            grp = c
    if len(grp) >= min_n:
        return st.median(grp), len(grp), len(vals)
    return None, len(grp), len(vals)


def trace_for(d, T, name, off):
    t = T[name]; centre = t['mz'] * (1 + (off or 0) / 1e6); tol = t['mz'] * READ_WIN * 1e-6
    out = []
    for rt, cents in d['traces'][name]:
        c = [(abs(m - centre), m, i) for m, i in cents if abs(m - centre) <= tol]
        if c:
            _, m, i = min(c); out.append((rt, i, m))
    return out


def peaks(tr):
    tr = sorted(tr)
    if not tr:
        return []
    segs, cur = [], [tr[0]]
    for p in tr[1:]:
        if p[0] - cur[-1][0] > GAP:
            segs.append(cur); cur = [p]
        else:
            cur.append(p)
    segs.append(cur)
    out = []
    for seg in segs:
        it = [p[1] for p in seg]
        sm = [(it[max(0, k - 1)] + it[k] + it[min(len(it) - 1, k + 1)]) / 3 for k in range(len(it))]
        maxima = sorted([k for k in range(len(sm)) if (k == 0 or sm[k] >= sm[k - 1]) and (k == len(sm) - 1 or sm[k] >= sm[k + 1])],
                        key=lambda k: -sm[k])
        used = [False] * len(seg)
        for k in maxima:
            if used[k] or it[k] < MIN_APEX:
                continue
            ap = it[k]; lo = hi = k
            while lo > 0 and it[lo - 1] >= EDGE * ap and not used[lo - 1] and sm[lo - 1] <= sm[lo] * 1.05:
                lo -= 1
            while hi < len(seg) - 1 and it[hi + 1] >= EDGE * ap and not used[hi + 1] and sm[hi + 1] <= sm[hi] * 1.05:
                hi += 1
            if hi - lo < 2:
                continue
            for j in range(lo, hi + 1):
                used[j] = True
            pts = seg[lo:hi + 1]
            area = sum((pts[j + 1][0] - pts[j][0]) * (pts[j][1] + pts[j + 1][1]) / 2 for j in range(len(pts) - 1)) * 60
            top = [p for p in pts if p[1] >= ap / 2]
            mz = sum(p[1] * p[2] for p in top) / sum(p[1] for p in top)
            out.append(dict(apex_rt=seg[k][0], apex_int=ap, area=area, obs_mz=mz))
    return sorted(out, key=lambda p: -p['apex_int'])


class RTMap:
    """Monotone piecewise-linear map x -> y through knots; constant shift beyond the end knots."""

    def __init__(self, knots):
        self.k = sorted(knots)

    def __call__(self, x):
        k = self.k
        if not k:
            return x
        if len(k) == 1 or x <= k[0][0]:
            return x + (k[0][1] - k[0][0])
        if x >= k[-1][0]:
            return x + (k[-1][1] - k[-1][0])
        for (x0, y0), (x1, y1) in zip(k, k[1:]):
            if x0 <= x <= x1:
                return y0 + (y1 - y0) * (x - x0) / (x1 - x0) if x1 > x0 else y0
        return x

    def text(self):
        return ';'.join(f'{x:.3f}:{y:.3f}' for x, y in self.k)

    @staticmethod
    def parse(s):
        return RTMap([tuple(map(float, p.split(':'))) for p in s.split(';') if p])


def fit_monotone(points, max_loo=0.3, min_keep=2):
    """points: [(x, y, label)]. Iteratively drop the point with the largest leave-one-out residual
    if it exceeds max_loo; then drop points that break monotonicity. Returns (RTMap, kept, dropped)."""
    pts = sorted(points)
    dropped = []

    def loo(i, P):
        others = [(x, y) for j, (x, y, _) in enumerate(P) if j != i]
        return abs(RTMap(others)(P[i][0]) - P[i][1]) if others else 0.0

    while len(pts) > min_keep:
        res = [loo(i, pts) for i in range(len(pts))]
        i = max(range(len(pts)), key=res.__getitem__)
        if res[i] <= max_loo:
            break
        dropped.append((pts[i], f'LOO residual {res[i]:.2f} min'))
        pts.pop(i)
    changed = True
    while changed and len(pts) > min_keep:
        changed = False
        for i in range(1, len(pts)):
            if pts[i][1] <= pts[i - 1][1] or pts[i][0] <= pts[i - 1][0]:
                a, b = loo(i - 1, pts), loo(i, pts)
                j = i - 1 if a > b else i
                dropped.append((pts[j], 'breaks monotonicity'))
                pts.pop(j); changed = True
                break
    return RTMap([(x, y) for x, y, _ in pts]), pts, dropped


CLASS_ALIAS = {'Hex1Cer': 'HexCer', 'ChE': 'CE', 'AcCa': 'CAR', 'SPH': 'SPB', 'So': 'SPB'}


def lipid_species(name):
    """Species-level key for lipid names of LipidSearch ('PC(16:0_18:1)', 'PE(P-16:0_20:4)') and MZmine
    ('PC 34:1', 'SM 34:1;O2'): class, ether flag, summed carbons and double bonds ('PC 34:1',
    'PE O-36:5'). P- counts as O- with one more double bond; sphingoid d/t/m prefixes and ';O2'
    suffixes are dropped. Returns '' when the name cannot be parsed (e.g. modified species)."""
    if not name:
        return ''
    name = name.strip().split(';O')[0]
    m = re.match(r'^([A-Za-z0-9]+)\s*\((.*)\)\s*$', name) or re.match(r'^([A-Za-z0-9]+)\s+(.*)$', name)
    if not m:
        return ''
    cls, body = CLASS_ALIAS.get(m.group(1), m.group(1)), re.sub(r'\+.*$', '', m.group(2))
    c = db = 0; ether = ''
    for ch in re.split(r'[_/]', body):
        ch = ch.strip()
        mm = re.match(r'^([OP])-', ch)
        if mm:
            ether = 'O-'
            db += mm.group(1) == 'P'
            ch = ch[2:]
        ch = re.sub(r'^[dtm](?=\d)', '', ch)
        mm = re.match(r'^(\d+):(\d+)', ch)
        if not mm:
            return ''
        c += int(mm.group(1)); db += int(mm.group(2))
    return f'{cls} {ether}{c}:{db}'


# Pooled-QC series (T2, CALIBRATION.md section 3 and qc_outliers.json): each QC material is its own series,
# and the outlier injections T2 found (> 2-fold from the series median in >= 50 % of analytes) are left out.
QC_OUTLIERS = {'OE11-3POOL-QC4POS', 'OE21-2-QC2POS', 'OE21-2-QC7POS', 'OE21-4-POOL2POS', 'OE21-4-QC1POS', 'POOL4-3POS'}
if _NEG:
    QC_OUTLIERS = None          # read from qc_outliers_NEG.json on first use (written by T2, after t2_neg_anchors.py)


def qc_series(injection, batch):
    """Series key of a pooled-QC injection, or None when it is an outlier (T2) or has no MS1."""
    global QC_OUTLIERS
    if QC_OUTLIERS is None:
        QC_OUTLIERS = _qc_outliers()
    if injection in QC_OUTLIERS or injection in _NO_MS1:
        return None
    if injection.startswith('OE21-2-QCPOOL'):
        return 'OE21-2 QCPOOL'
    if injection.startswith('OE21-2-QC'):
        return 'OE21-2 QC'
    if injection.startswith('OE21-4-POOL'):
        return 'OE21-4 POOL'
    if injection.startswith('OE21-4-QC'):
        return 'OE21-4 QC'
    return batch


# Genus labels for the genus hold-outs. The metadata column 'genus' holds species and strain names for some
# samples ('Dictyostelium discoideum QS68_sym', 'Acantamoeba castelanii 1BU'), which made strains of one genus
# count as different genera; the label is the first word, lower case, with the one known misspelling fixed.
# SLA_GENUS_RAW=1 gives the raw labels (the behaviour before 2026-10-15), for comparison.
GENUS_FIX = {'acantamoeba': 'acanthamoeba'}


def genus_of(tax, names, fallback):
    """Genus of an analysis unit from its metadata names (';'-separated); fallback when none has one."""
    g = next((x for x in (tax.get('sample:' + n, {}).get('genus', '') for n in names.split(';')) if x.strip()), '')
    if not g:
        return fallback
    if os.environ.get('SLA_GENUS_RAW') == '1':
        return g
    w = g.split()[0].lower()
    return GENUS_FIX.get(w, w)
