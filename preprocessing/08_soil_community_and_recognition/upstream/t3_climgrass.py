#!/usr/bin/env python3
"""ClimGrass on the reprocessed positive-mode table: the manuscript's estimator and the quantitative mixing
model, compared on the same data .

Data
  references  tier-C2 lipids (internal standards out) in the 140 organism units with a dry mass;
              H = SRM-corrected re-integrated height, mean over the unit's injections where present.
  soils       the 12 design soils (2 x 2: climate x drought), calibrated soil layer (section 25).
Two value spaces
  norm    the manuscript's: H x 100 / PC-d7 (SRM-corrected height of the standard; missing -> pooled
          median), divided by the class/adduct response factor where calibrated (rule A, Table S10).
  per mg  references H / standard factor / dry mass (section 19); soils H / soil standard factor
          (PC-d7 and SM-d9 relative to their median over the 12 soils). A mixture of b_j mg of organisms
          then reads sum_j b_j x_j, so the mixing coefficients are biomasses.
Substrate
  S_fp    the manuscript's: lipids in the union of the 16 phyla's top-3000 centroid-SIMPER lists (norm
          space) that are present in >= 1 design soil. (The manuscript matched them to the soil by MS/MS;
          here soil and organisms share the row.)
  S_all   every tier-C2 lipid present in >= 1 design soil (quantitative model only).
Estimators (manuscript code as re-implemented and verified in methods/10_quantitative_mixing)
  E1 fc_weighted   fold-change-weighted Bray-Curtis similarity to phylum centroids, closed to 100 %
                   (manuscript primary); weights: fold change in the phyla where the lipid is an enriched
                   SIMPER lipid, else 0.01, split over those phyla (rule C); norm space, S_fp.
  E2 marker_panel  sum of min(soil, centroid) over lipids enriched in one phylum only (manuscript
                   secondary); norm space, S_fp.
  E3 cone_signal   reference cone, Poisson/KL fit with unit-sum reference columns (step 10); norm, S_fp.
  E4 cone_biomass  reference cone, KL fit with per-mg reference columns: biomass shares; per mg, S_fp.
  E5 cone_biomass_all  as E4 on S_all.
  E1-E3 give signal shares; biomass shares follow the manuscript's conversion by group lipid content
  (Table S6: Bacteria 7 %, Fungi 10 %, Viridiplantae 2.5 %, Animalia 18 %, Protists 10 %, Archaea 6 %).
Tests
  T1 genus hold-out mixtures (step 10 test B design): 5-fold stratified group CV by genus; per fold 60
     mixtures of k = 1, 2, 4, 6 test-fold organisms with Dirichlet biomass weights, plus a soil background
     of beta = 0, 0.3, 0.6 of the signal; only training-fold references; SIMPER weights fixed from all
     units (favours E1/E2). Error = total variation distance to the true biomass shares (phylum, group).
  T2 isolates: every unit decomposed with its whole genus withheld; correct dominant organism group.
  T3 soils: composition (signal and biomass shares), 95 % CI from 100 reference bootstraps (units
     resampled within phylum), explained signal (E3-E5).
  T4 treatments: CLR of phylum biomass shares, exact stratified permutations (drought within climate,
     climate within drought), BH over 16 phyla; Pseudomonadota under drought (one-sided decrease; the
     manuscript's qSIP-replication test).

Usage: t3_climgrass.py analysis_pos/ units_used.csv step3r_presence_long.csv step3r_rows.csv tiers.csv
       soil_presence_long.csv climgrass_meta.csv sample_metadata_POS.csv phyla.csv annotations_pos.csv
       rie_table_s10.csv OUTDIR
"""
import csv, itertools, json, os, sys
from collections import defaultdict
import numpy as np
from scipy.optimize import nnls as scipy_nnls
from sklearn.model_selection import StratifiedGroupKFold
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from t3pol import POL, NEG, MAIN_STD
from t3lib import genus_of

(ind, used_p, pres_p, rows_p, tiers_p, soil_p, meta_p, tax_p, phyla_p, ann_p, rie_p, outd) = sys.argv[1:13]
os.makedirs(outd, exist_ok=True)
SEED = 20261013
NBOOT = 100
rng = np.random.default_rng(SEED)
PCD7, SMD9 = MAIN_STD['PC-d7'], MAIN_STD['SM-d9']          # main standard rows of this polarity (t3pol)
CONTENT = {'Bacteria': 0.07, 'Fungi': 0.10, 'Viridiplantae': 0.025, 'Animalia': 0.18, 'Protists': 0.10, 'Archaea': 0.06}
GROUPS = ['Bacteria', 'Archaea', 'Fungi', 'Viridiplantae', 'Animalia', 'Protists']
EPS = 1e-12


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ data
U = {r['unit']: r for r in csv.DictReader(open(f'{ind}/units.csv'))}
inj_unit = {i: u for u, r in U.items() for i in r['injections'].split(';')}
USED = {r['unit']: r for r in csv.DictReader(open(used_p))}
units = sorted(USED); uix = {u: k for k, u in enumerate(units)}
TAX = {(r.get('original_header') or r.get('sample_col')): r for r in csv.DictReader(open(tax_p))}   # NEG: twin taxa (t3_neg_twin_inputs.py)
genus = {u: genus_of(TAX, U[u]['metadata_names'], u) for u in units}
ROWS = {r['feature_id']: r for r in csv.DictReader(open(rows_p))}
EXCL = set(open(os.environ['CG_EXCLUDE']).read().split()) if os.environ.get('CG_EXCLUDE') else set()   # optional: rows to leave out ()
C2 = [r['feature_id'] for r in csv.DictReader(open(tiers_p)) if r['tier_C2'] == '1' and not ROWS[r['feature_id']]['identity'].startswith('IS ') and r['feature_id'] not in EXCL]
cix = {f: k for k, f in enumerate(C2)}
V = defaultdict(list); STDV = defaultdict(lambda: defaultdict(list))
for r in csv.DictReader(open(pres_p)):
    u = inj_unit.get(r['injection'])
    if u not in uix:
        continue
    f = r['feature_id']
    if f in cix:
        V[(cix[f], uix[u])].append(float(r['height_norm']))
    elif f in (PCD7, SMD9):
        STDV[u][f].append(float(r['height_norm']))
H = np.zeros((len(C2), len(units)))
for (i, k), v in V.items():
    H[i, k] = np.mean(v)
META = {f"OE12-3-{r['sample_id']}{POL}": r for r in csv.DictReader(open(meta_p))}
soils = sorted(META, key=lambda s: (META[s]['treatment'], s))
six = {s: k for k, s in enumerate(soils)}
HS = np.zeros((len(C2), len(soils))); SSTD = defaultdict(dict)
for r in csv.DictReader(open(soil_p)):
    s = r['injection']
    if s not in six:
        continue
    f = r['feature_id']
    if f in cix:
        HS[cix[f], six[s]] = float(r['height_norm'])
    elif f in (PCD7, SMD9):
        SSTD[s][f] = float(r['height_norm'])
lab = np.array([U[u]['phylum'] for u in units])
GRP = {r['phylum']: r['display_group'] for r in csv.DictReader(open(phyla_p))}
phyla = [r['phylum'] for r in csv.DictReader(open(phyla_p))]
P = len(phyla); pix = {p: i for i, p in enumerate(phyla)}
gmat = np.array([[1.0 if GRP[p] == g else 0.0 for p in phyla] for g in GROUPS])
content_p = np.array([CONTENT[GRP[p]] for p in phyla])
log(f'references {len(units)} units x {len(C2):,} C2 lipids; soils {len(soils)}; genera {len(set(genus.values()))}')

# ------------------------------------------------------------------ value spaces
pc_ref = np.array([np.mean(STDV[u][PCD7]) if STDV[u].get(PCD7) else np.nan for u in units])
pc_soil = np.array([SSTD[s].get(PCD7, np.nan) for s in soils])
gmed = float(np.nanmedian(np.concatenate([pc_ref, pc_soil])))
pc_ref = np.where(np.isnan(pc_ref), gmed, pc_ref); pc_soil = np.where(np.isnan(pc_soil), gmed, pc_soil)
# response factors (rule A): class from section 23, adduct from the row, default M+NH4 for TG/DG/MG/CE
ANN = {r['feature_id']: r for r in csv.DictReader(open(ann_p))}
rie_key = defaultdict(list)
for r in csv.DictReader(open(rie_p)):
    if r['RIE_LPE']:
        rie_key[(r['class'].upper(), r['adduct'].strip())].append(float(r['RIE_LPE']))
rie_key = {k: float(np.mean(v)) for k, v in rie_key.items()}
rie = np.ones(len(C2)); n_rie = 0
for f, k in cix.items():
    c = (ANN.get(f, {}).get('lipid_class') or '').upper()
    if not c or ANN[f]['tier'] in ('Unidentified', 'Bronze'):
        continue
    a = (ROWS[f].get('adduct') or '').replace('[', '').replace(']', '').strip().rstrip('+')
    if NEG:                                       # negative ions of Table S10: [M-H]-, [M+HCOO]- (formate default for PC, LPC, SM, Cer)
        a = {'M-H': 'M-H', 'M-H+HCOO': 'M+HCOO'}.get(a.rstrip('-'), '')
        if not a:
            a = 'M+HCOO' if c in ('PC', 'LPC', 'SM', 'CER') else 'M-H'
    elif a not in ('M+H', 'M+NH4', 'M+Na'):
        a = 'M+NH4' if c in ('TG', 'DG', 'MG', 'CE') else 'M+H'
    v = rie_key.get((c, a))
    if v is not None and 0.2 <= v <= 100:
        rie[k] = v; n_rie += 1
XN = H * 100 / pc_ref[None, :] / rie[:, None]
YN = HS * 100 / pc_soil[None, :] / rie[:, None]
fstd_ref = np.array([float(USED[u]['standard_factor']) for u in units]); mg = np.array([float(USED[u]['dry_mass_mg']) for u in units])
XM = H / (fstd_ref * mg)[None, :]
fs = []
for s in soils:
    v = [SSTD[s][f] / np.median([SSTD[t][f] for t in soils if f in SSTD[t]]) for f in (PCD7, SMD9) if f in SSTD[s]]
    fs.append(float(np.exp(np.mean(np.log(v)))) if v else 1.0)
fstd_soil = np.array(fs)
YM = HS / fstd_soil[None, :]
log(f'PC-d7 missing: {int(np.isnan([np.nan if not STDV[u].get(PCD7) else 0 for u in units]).sum())} units, '
    f'{int(sum(PCD7 not in SSTD[s] for s in soils))} soils; response factor applied to {n_rie} lipids')

# ------------------------------------------------------------------ SIMPER weights (norm space)
present_soil = (HS > 0).any(1)
Wfull = np.full((P, len(C2)), 0.01); Mfull = np.zeros((P, len(C2)), bool); fp = np.zeros(len(C2), bool)
for p in phyla:
    t = lab == p; mt, mb = XN[:, t].mean(1), XN[:, ~t].mean(1)
    con = np.abs(mt - mb); top = np.argsort(-con)[:3000]; fp[top] = True
    enr = top[mt[top] >= mb[top]]
    Wfull[pix[p], enr] = (mt[enr] + 1e-9) / (mb[enr] + 1e-9); Mfull[pix[p], enr] = True
n_enr_full = Mfull.sum(0).astype(float)
Wfull = np.where(Mfull, Wfull / np.maximum(n_enr_full, 1), Wfull)                      # rule C
S_fp = np.nonzero(fp & present_soil)[0]; S_all = np.nonzero(present_soil & (H > 0).any(1))[0]
log(f'substrates: S_fp {len(S_fp):,} lipids (SIMPER union {int(fp.sum()):,}, in soils); S_all {len(S_all):,}')


# ------------------------------------------------------------------ estimators
def wbc(a, b, w):
    wn = w / (w.sum() + 1e-10); num = np.sum(wn * np.abs(a - b)); den = np.sum(wn * (a + b))
    return num / (den + 1e-10) if den > 0 else 1.0


def centroids(X, cols):
    ref = np.zeros((P, X.shape[0])); has = np.zeros(P, bool)
    for p in phyla:
        c = [k for k in cols if lab[k] == p]
        if c:
            ref[pix[p]] = X[:, c].mean(1); has[pix[p]] = ref[pix[p]].sum() > 0
    return ref, has


def est_fc(ref, has, y, W):
    s = np.array([max(0.0, 1 - wbc(y, ref[i], W[i])) if has[i] else 0.0 for i in range(P)])
    return s / s.sum() if s.sum() > 0 else s


def est_marker(ref, has, y, M, n_enr):
    spec = n_enr == 1; sc = np.zeros(P)
    for i in range(P):
        m = M[i] & spec
        if has[i] and m.any() and ref[i][m].sum() > 0:
            sc[i] = np.minimum(y[m], ref[i][m]).sum()
    return sc / sc.sum() if sc.sum() > 0 else sc


def fit_kl(X, Y, iters=2000, tol=1e-10):
    """Poisson/KL mixing by EM; X features x bases (any column scale), Y features x queries.
    Returns B (bases x queries) with X @ B ~ Y."""
    Y = Y.reshape(-1, 1) if Y.ndim == 1 else Y
    cs = X.sum(0); ok = cs > 0
    Xn = np.zeros_like(X); Xn[:, ok] = X[:, ok] / cs[ok]
    cov = Xn.sum(1) > 0; Xc, Yc = Xn[cov], Y[cov]
    tot = np.maximum(Yc.sum(0, keepdims=True), EPS); Yn = Yc / tot
    B = np.full((X.shape[1], Y.shape[1]), 1.0 / max(ok.sum(), 1)) * ok[:, None]
    prev = None
    for it in range(iters):
        B *= Xc.T @ (Yn / np.maximum(Xc @ B, EPS))
        if it % 100 == 0:
            ll = np.sum(Yn * np.log(np.maximum(Xc @ B, EPS)))
            if prev is not None and abs(ll - prev) < tol * max(abs(prev), 1.0):
                break
            prev = ll
    Bs = B * tot                                     # coefficients on the unit-sum columns (signal)
    Braw = np.zeros_like(Bs); Braw[ok] = Bs[ok] / cs[ok, None]   # on the original columns (biomass when per mg)
    return Bs, Braw


def shares(B, cols):
    out = np.zeros((P, B.shape[1]))
    for j, c in enumerate(cols):
        out[pix[lab[c]]] += B[j]
    s = out.sum(0, keepdims=True)
    return out / np.where(s > 0, s, 1.0)


def explained(X, B, Y):
    F = X @ B
    return np.minimum(F, Y).sum(0) / np.maximum(Y.sum(0), EPS)


def to_biomass(sig):
    b = sig / content_p[:, None] if sig.ndim == 2 else sig / content_p
    s = b.sum(0, keepdims=True) if b.ndim == 2 else b.sum()
    return b / np.where(s > 0, s, 1.0)


def run_all(cols, YNq, YMq, which=('E1', 'E2', 'E3', 'E4', 'E5')):
    """Signal and biomass phylum shares (P x queries) for each estimator, references = cols."""
    out = {}
    if {'E1', 'E2'} & set(which):
        ref, has = centroids(XN[S_fp], cols)
        W, M = Wfull[:, S_fp], Mfull[:, S_fp]; ne = M.sum(0).astype(float)
        for e, fn in (('E1', lambda y: est_fc(ref, has, y, W)), ('E2', lambda y: est_marker(ref, has, y, M, ne))):
            if e in which:
                sig = np.stack([fn(YNq[S_fp, q]) for q in range(YNq.shape[1])], 1)
                out[e] = (sig, to_biomass(sig), None)
    if 'E3' in which:
        Bs, _ = fit_kl(XN[S_fp][:, cols], YNq[S_fp]); sig = shares(Bs, cols)
        out['E3'] = (sig, to_biomass(sig), explained(XN[S_fp][:, cols] / np.maximum(XN[S_fp][:, cols].sum(0), EPS), Bs, YNq[S_fp]))
    for e, S in (('E4', S_fp), ('E5', S_all)):
        if e in which:
            Bs, Braw = fit_kl(XM[S][:, cols], YMq[S])
            out[e] = (shares(Bs, cols), shares(Braw, cols), explained(XM[S][:, cols], Braw, YMq[S]), Braw)
    return out


EST = ['E1', 'E2', 'E3', 'E4', 'E5']
NAME = {'E1': 'fc-weighted BC (manuscript)', 'E2': 'marker panel (manuscript)', 'E3': 'cone, signal (step 10)',
        'E4': 'cone, per mg (S_fp)', 'E5': 'cone, per mg (all soil lipids)'}

# ------------------------------------------------------------------ T1 genus hold-out mixtures
allc = np.arange(len(units))
sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
folds = [(set(tr), set(te)) for tr, te in sgkf.split(allc, lab, [genus[u] for u in units])]
bg_h = HS.mean(1)                                    # soil background (height units)
pc_typ = float(np.median(pc_ref))
rows_t1 = []
for f, (tr, te) in enumerate(folds):
    trc = sorted(tr)
    avail = {lab[c] for c in trc}
    test_by = defaultdict(list)
    for c in te:
        if lab[c] in avail and H[:, c].sum() > 0:
            test_by[lab[c]].append(c)
    cand = sorted(test_by)
    for m in range(60):
        k = min((1, 2, 4, 6)[m % 4], len(cand)); beta = (0.0, 0.3, 0.6)[(m // 4) % 3]
        chosen = rng.choice(cand, size=k, replace=False); w = rng.dirichlet(np.ones(k))
        cs = [int(rng.choice(test_by[p])) for p in chosen]
        y = np.zeros(len(C2)); tb = np.zeros(P); ts = np.zeros(P)
        for p, wi, c in zip(chosen, w, cs):
            comp = wi * 10.0 * XM[:, c]                 # 10 mg in total; height units (standard factor 1)
            y += comp; tb[pix[p]] += wi; ts[pix[p]] += comp.sum()
        ts = ts / ts.sum()
        if beta > 0:
            y = y + beta / (1 - beta) * y.sum() * bg_h / bg_h.sum()
        yn = (y * 100 / pc_typ / rie)[:, None]; ym = y[:, None]
        res = run_all(trc, yn, ym)
        for e in EST:
            sig, bio = res[e][0][:, 0], res[e][1][:, 0]
            rows_t1.append(dict(fold=f, mix=m, k=k, beta=beta, estimator=e,
                                tv_bio_phylum=0.5 * np.abs(bio - tb).sum(), tv_bio_group=0.5 * np.abs(gmat @ bio - gmat @ tb).sum(),
                                tv_sig_phylum=0.5 * np.abs(sig - ts).sum(), tv_sig_group=0.5 * np.abs(gmat @ sig - gmat @ ts).sum(),
                                top_group_ok=float(np.argmax(gmat @ bio) == np.argmax(gmat @ tb))))
    log(f'T1 fold {f} done ({len(trc)} training units)')
with open(f'{outd}/T1_mixtures.csv', 'w', newline='') as fo:
    w_ = csv.DictWriter(fo, list(rows_t1[0].keys())); w_.writeheader(); w_.writerows(rows_t1)
t1 = []
for e in EST:
    r = [x for x in rows_t1 if x['estimator'] == e]; r0 = [x for x in r if x['beta'] == 0]
    t1.append(dict(estimator=e, name=NAME[e], tv_bio_phylum_b0=np.median([x['tv_bio_phylum'] for x in r0]),
                   tv_bio_group_b0=np.median([x['tv_bio_group'] for x in r0]),
                   tv_sig_phylum_b0=np.median([x['tv_sig_phylum'] for x in r0]), tv_sig_group_b0=np.median([x['tv_sig_group'] for x in r0]),
                   tv_bio_group_all=np.median([x['tv_bio_group'] for x in r]),
                   pure_top_group=np.mean([x['top_group_ok'] for x in r if x['k'] == 1])))
with open(f'{outd}/T1_summary.csv', 'w', newline='') as fo:
    w_ = csv.DictWriter(fo, list(t1[0].keys())); w_.writeheader(); w_.writerows([{k: (round(v, 4) if isinstance(v, float) else v) for k, v in x.items()} for x in t1])
for x in t1:
    log('T1', x)

# ------------------------------------------------------------------ T2 isolates, genus withheld
rows_t2 = []
for c in range(len(units)):
    cols = [k for k in range(len(units)) if genus[units[k]] != genus[units[c]]]
    y = H[:, c] / fstd_ref[c]                                    # the isolate as a sample, height units
    if y[S_fp].sum() <= 0:
        rows_t2.append(dict(unit=units[c], phylum=lab[c], group=GRP[lab[c]], **{f'{e}_group': 'no signal' for e in EST},
                            **{f'{e}_own_group_share': '' for e in EST})); continue
    res = run_all(cols, (y * 100 / pc_typ / rie)[:, None], y[:, None])
    row = dict(unit=units[c], phylum=lab[c], group=GRP[lab[c]])
    for e in EST:
        g = gmat @ res[e][1][:, 0]
        row[f'{e}_group'] = GROUPS[int(np.argmax(g))] if g.sum() > 0 else 'none'
        row[f'{e}_own_group_share'] = round(float(g[GROUPS.index(GRP[lab[c]])]), 4)
    rows_t2.append(row)
with open(f'{outd}/T2_isolates.csv', 'w', newline='') as fo:
    w_ = csv.DictWriter(fo, list(rows_t2[0].keys())); w_.writeheader(); w_.writerows(rows_t2)
t2 = {e: dict(correct_group=sum(r[f'{e}_group'] == r['group'] for r in rows_t2), n=len(rows_t2),
              no_signal=sum(r[f'{e}_group'] == 'no signal' for r in rows_t2),
              mean_own_group_share=round(float(np.mean([r[f'{e}_own_group_share'] for r in rows_t2 if r[f'{e}_own_group_share'] != ''])), 4))
      for e in EST}
log('T2', t2)

# ------------------------------------------------------------------ T3 soils
allcols = list(range(len(units)))
soil_res = run_all(allcols, YN, YM)
boot = {e: [] for e in EST}
for b in range(NBOOT):
    rs = [int(c) for p in phyla for c in rng.choice(np.nonzero(lab == p)[0], size=int((lab == p).sum()), replace=True)]
    # duplicated columns are fine for the cone; centroids use the resampled set
    r_ = run_all(rs, YN, YM)
    for e in EST:
        boot[e].append((gmat @ r_[e][1]).mean(1))
comp_rows, per_soil = [], []
for e in EST:
    sig, bio = soil_res[e][0], soil_res[e][1]
    bt = np.array(boot[e])
    for g, gname in enumerate(GROUPS):
        comp_rows.append(dict(estimator=e, name=NAME[e], level='group', taxon=gname, signal_pct=round(100 * float((gmat @ sig)[g].mean()), 2),
                              biomass_pct=round(100 * float((gmat @ bio)[g].mean()), 2),
                              biomass_ci_lo=round(100 * float(np.percentile(bt[:, g], 2.5)), 2), biomass_ci_hi=round(100 * float(np.percentile(bt[:, g], 97.5)), 2)))
    for p in phyla:
        comp_rows.append(dict(estimator=e, name=NAME[e], level='phylum', taxon=p, signal_pct=round(100 * float(sig[pix[p]].mean()), 2),
                              biomass_pct=round(100 * float(bio[pix[p]].mean()), 2), biomass_ci_lo='', biomass_ci_hi=''))
    for j, s in enumerate(soils):
        row = dict(estimator=e, soil=s, treatment=META[s]['treatment'], climate=META[s]['climate'], drought=META[s]['drought'],
                   explained_signal=round(float(soil_res[e][2][j]), 4) if soil_res[e][2] is not None else '')
        if e in ('E4', 'E5'):
            row['organism_mg_equiv_per_g_soil'] = round(float(soil_res[e][3][:, j].sum() / float(META[s]['weight_g'])), 4)
        row.update({p: round(float(bio[pix[p], j]), 5) for p in phyla})
        per_soil.append(row)
with open(f'{outd}/T3_soil_composition.csv', 'w', newline='') as fo:
    w_ = csv.DictWriter(fo, list(comp_rows[0].keys())); w_.writeheader(); w_.writerows(comp_rows)
keys = list(dict.fromkeys(k for r in per_soil for k in r))
with open(f'{outd}/T3_soil_per_sample_biomass.csv', 'w', newline='') as fo:
    w_ = csv.DictWriter(fo, keys); w_.writeheader(); w_.writerows(per_soil)
for r in comp_rows:
    if r['level'] == 'group':
        log('T3', r)

# ------------------------------------------------------------------ T4 treatments
clim = np.array([META[s]['climate'] for s in soils]); dro = np.array([META[s]['drought'] for s in soils])
eff_rows = []
HASREF = np.array([(lab == p).any() for p in phyla])          # phyla without reference units (negative mode: Evosea) are not tested
phyla_t = [p for p, h in zip(phyla, HASREF) if h]; Pt = len(phyla_t)
for e in EST:
    bio = soil_res[e][1].T[:, HASREF]                                        # soils x phyla with references
    clr = np.log(bio + 1e-4); clr = clr - clr.mean(1, keepdims=True)
    for factor, f_, pos, block in (('drought', dro, 'Drought', clim), ('climate', clim, 'Future', dro)):
        obs = clr[f_ == pos].mean(0) - clr[f_ != pos].mean(0)
        l2 = np.log2((bio[f_ == pos].mean(0) + 1e-6) / (bio[f_ != pos].mean(0) + 1e-6))
        members = {b: np.nonzero(block == b)[0] for b in sorted(set(block))}
        perms = []
        for combo in itertools.product(*[list(itertools.combinations(m, len(m) // 2)) for m in members.values()]):
            mask = np.zeros(len(soils), bool); mask[np.concatenate(combo)] = True
            perms.append(clr[mask].mean(0) - clr[~mask].mean(0))
        perms = np.array(perms)
        pv = np.array([(np.abs(perms[:, i]) >= abs(obs[i]) - 1e-12).mean() for i in range(Pt)])
        pdec = np.array([(perms[:, i] <= obs[i] + 1e-12).mean() for i in range(Pt)])
        o = np.argsort(pv); q = pv[o] * Pt / np.arange(1, Pt + 1); q = np.minimum.accumulate(q[::-1])[::-1]; qq = np.empty(Pt); qq[o] = np.clip(q, 0, 1)
        for i, p in enumerate(phyla_t):
            eff_rows.append(dict(estimator=e, factor=factor, phylum=p, group=GRP[p], mean_biomass_share=round(float(bio[:, i].mean()), 5),
                                 log2fc=round(float(l2[i]), 4), clr_effect=round(float(obs[i]), 4), p_perm=round(float(pv[i]), 4),
                                 q_bh=round(float(qq[i]), 4), p_one_sided_decrease=round(float(pdec[i]), 4)))
with open(f'{outd}/T4_treatment_effects.csv', 'w', newline='') as fo:
    w_ = csv.DictWriter(fo, list(eff_rows[0].keys())); w_.writeheader(); w_.writerows(eff_rows)
for r in eff_rows:
    if r['p_perm'] < 0.1 or r['phylum'] == 'Pseudomonadota' and r['factor'] == 'drought':
        log('T4', r)
summ = dict(n_units=len(units), n_soils=len(soils), n_lipids_C2=len(C2), S_fp=int(len(S_fp)), S_all=int(len(S_all)),
            simper_union=int(fp.sum()), rie_lipids=n_rie, T1=t1, T2=t2,
            T3_explained={e: [round(float(x), 4) for x in soil_res[e][2]] for e in ('E3', 'E4', 'E5')})
json.dump(summ, open(f'{outd}/summary.json', 'w'), indent=1, default=float)
log('done')
