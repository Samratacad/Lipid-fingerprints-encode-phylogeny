import hashlib
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
MODES = ("POS", "NEG")


def verify_data():
    """Data files whose sha256 differs from data/SHA256SUMS (empty list = all unchanged)."""
    bad = []
    for line in (DATA / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        h = hashlib.sha256()
        with open(DATA / name, "rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                h.update(block)
        if h.hexdigest() != digest:
            bad.append(name)
    return bad


@lru_cache(maxsize=None)
def sheet(name):
    """One sheet of atlas.xlsx (cached)."""
    index_col = 0 if name == "phylo_ssu" else None
    return pd.read_excel(DATA / "atlas.xlsx", sheet_name=name, index_col=index_col)


def samples(mode=None, analysis=True):
    """Reference samples, optionally one mode and only the 16-phylum analysis set."""
    s = sheet("samples")
    if mode:
        s = s[s["mode"] == mode]
    if analysis:
        s = s[s.in_analysis]
    return s.reset_index(drop=True)


JOINT = DATA / "joint"


@lru_cache(maxsize=None)
def joint_calls(mode="POS"):

    c = pd.read_csv(JOINT / f"joint_{mode}_calls.csv.xz", dtype={"feature_id": str})
    inj = pd.read_csv(JOINT / f"joint_{mode}_injections.csv")
    c["injection"] = pd.Categorical.from_codes(c.pop("inj"), inj.injection)
    f = 2.0 ** (-c.log2_factor)
    return c.assign(height_norm=c.height * f, area_norm=c.area * f)


@lru_cache(maxsize=None)
def joint_rows(mode="POS"):
    """Row table of the jointly aligned table: m/z, RT, identity, ion-identity links, satellites, QC and re-injection flags."""
    return pd.read_csv(JOINT / f"joint_{mode}_rows.csv.gz", dtype={"feature_id": str}, low_memory=False)


@lru_cache(maxsize=None)
def joint_annotations(mode="POS"):

    return pd.read_csv(JOINT / f"joint_{mode}_annotations.csv.xz", dtype=str, keep_default_na=False)


@lru_cache(maxsize=None)
def joint_tiers(mode="POS"):
    """Analysis tiers A, B, C, C2, D of the jointly aligned rows."""
    return pd.read_csv(JOINT / f"joint_{mode}_tiers.csv.gz", dtype={"feature_id": str}, low_memory=False)


@lru_cache(maxsize=None)
def joint_unit_presence(mode="POS"):

    u = units(mode)
    inj_unit = {i: r.unit for r in u.itertuples() for i in r.injections.split(";")}
    c = joint_calls(mode)
    c = c.assign(unit=c.injection.astype(str).map(inj_unit)).dropna(subset=["unit"])
    p = c.groupby(["feature_id", "unit"], sort=False).height_norm.mean().reset_index()
    info = u.set_index("unit")
    return p.assign(phylum=p.unit.map(info.phylum), batch=p.unit.map(info.batch))


def joint_neighbours(rows, ids, candidates, ppm=5.0, rt_window=0.75):
    """For each id: the candidate rows within ppm and rt_window of it (itself included), as a list of index arrays into
    `candidates` (a frame with mz and rt sorted by mz). The neighbourhood rule of PILOT section 13."""
    mz, rt = candidates.mz.to_numpy(), candidates.rt.to_numpy()
    q = rows.loc[ids]
    lo = np.searchsorted(mz, q.mz.to_numpy() * (1 - ppm * 1e-6), "left")
    hi = np.searchsorted(mz, q.mz.to_numpy() * (1 + ppm * 1e-6), "right")
    out = []
    for a, b, r in zip(lo, hi, q.rt.to_numpy()):
        k = np.arange(a, b)
        out.append(k[np.abs(rt[a:b] - r) <= rt_window])
    return out


def units(mode="POS"):

    u = sheet("units")
    return u[u["mode"] == mode].reset_index(drop=True)


def phyla(analysis=True):
    p = sheet("phyla")
    return p[p.in_analysis].reset_index(drop=True) if analysis else p


def phylum_order():
    """The 16 analysis phyla in display order (by organism group)."""
    return phyla().sort_values("display_rank").phylum.tolist()


def phylum_group():
    return sheet("phyla").set_index("phylum").ecological_group.to_dict()


def upper(m):
    """Upper-triangle values of a square matrix, in a fixed order."""
    m = np.asarray(m)
    return m[np.triu_indices_from(m, k=1)]


def mantel(a, b, permutations=9999, seed=1, exact_below=8):
    """Pearson Mantel test (one-sided, greater). Exact over all permutations when n < exact_below."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    n = len(a)
    r_obs = np.corrcoef(upper(a), upper(b))[0, 1]
    if n < exact_below:
        from itertools import permutations as perms

        rs = [np.corrcoef(upper(a), upper(b[np.ix_(p, p)]))[0, 1] for p in perms(range(n))]
        return r_obs, float(np.mean(np.array(rs) >= r_obs - 1e-12))
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        p = rng.permutation(n)
        hits += np.corrcoef(upper(a), upper(b[np.ix_(p, p)]))[0, 1] >= r_obs - 1e-12
    return r_obs, (hits + 1) / (permutations + 1)


def pcoa(dist, k=2):
    """Classical PCoA; returns coordinates and % variance explained per axis."""
    d = np.asarray(dist, float)
    n = len(d)
    j = np.eye(n) - 1 / n
    b = -0.5 * j @ (d**2) @ j
    w, v = np.linalg.eigh(b)
    order = np.argsort(w)[::-1]
    w, v = w[order], v[:, order]
    coords = v[:, :k] * np.sqrt(np.maximum(w[:k], 0))
    explained = 100 * w[:k] / w[w > 0].sum()
    return pd.DataFrame(
        coords, index=getattr(dist, "index", None), columns=[f"PCo{i + 1}" for i in range(k)]
    ), explained


def genus(s):
    """Genus used for counts and genus hold-outs: first word of the label; a sample without a genus is its own."""
    return s.genus.str.strip().str.split().str[0].fillna(s.sample_name)


class Results:
    """Collects one table per item (keyed by the stable item id) and the numbers quoted in the text."""

    def __init__(self):
        self.tables, self.numbers = {}, []

    def table(self, item_id, df, index=False):
        self.tables[item_id] = df.reset_index() if index else df
        return df

    def number(self, item_id, key, value, note=""):
        self.numbers.append({"item_id": item_id, "key": key, "value": value, "note": note})

    def write(self, path, stamp=""):
        """Write every table and the numbers; `stamp` (the code version) goes on the numbers sheet."""
        with pd.ExcelWriter(path, engine="openpyxl") as xw:
            numbers = pd.DataFrame(self.numbers).assign(code_version=stamp)
            numbers.to_excel(xw, sheet_name="numbers", index=False)
            for item_id, df in self.tables.items():
                df.to_excel(xw, sheet_name=item_id[:31], index=False)


def recognition_inputs():

    d = DATA / "recognition"
    m = np.load(d / "matrix_both.npz", allow_pickle=False)
    f = pd.read_csv(d / "features.csv.gz", dtype={"row": str})
    return dict(
        cultures=pd.read_csv(d / "cultures.csv"),
        features=f[f.matrix == "both"].reset_index(drop=True),
        responses=pd.read_csv(d / "responses.csv"),
        X=m["Xref"].astype(float),
        Y=m["Y"].astype(float),
        ether=m["ether"].astype(bool),
        mrf=pd.read_csv(d / "class_mrf_summary_clean.csv"),
        duplicates=pd.read_csv(d / "adduct_duplicate_pairs.csv", dtype={"prim_row": str, "sec_row": str}),
        conflicts=pd.read_csv(d / "annotation_conflicts.csv", dtype={"row": str}),
        nist_by_class=pd.read_csv(d / "nist_srm1950_by_class.csv"),
        nist_sums=pd.read_csv(d / "nist_srm1950_class_sums.csv"),
    )


def climgrass():

    d = DATA / "climgrass"
    return dict(
        features=pd.read_csv(d / "features.tsv.gz", sep="\t", dtype={"feature_id": str}),
        per_soil=pd.read_csv(d / "per_soil.csv", dtype={"soil_id": str}),
        reference_pools=pd.read_csv(d / "reference_pools_by_tier.csv"),
        reference_tests=pd.read_csv(d / "reference_pool_tests.csv"),
        reference_tiers=pd.read_csv(d / "reference_tier_summary.csv"),
        class_per_soil=pd.read_csv(d / "class_per_soil.csv", dtype={"soil_id": str}),
        reference_class_tests=pd.read_csv(d / "reference_class_tests.csv"),
        biomass_per_plot=pd.read_csv(d / "per_soil_estimates.csv", dtype={"soil": str}),
        biomass_tests=pd.read_csv(d / "istd_robustness.csv"),
        stress_soils=pd.read_csv(d / "stress_soils.csv"),
        fauna_soils=pd.read_csv(d / "fauna_sums_soils.csv"),
        plfa_markers=pd.read_csv(d / "plfa_markers.csv"),
        tg_family=pd.read_csv(d / "tg_family_per_plot.csv"),
        network_numbers=pd.read_csv(d / "network_numbers.csv"),
        tg_nodes=pd.read_csv(d / "tg_network_nodes.csv", dtype={"feature_id": str}),
        tg_edges=pd.read_csv(d / "tg_network_edges.csv"),
        core_families=pd.read_csv(d / "core_families.csv"),
        soil_atlas_families=pd.read_csv(d / "soil_atlas_families.csv"),
        estimator_benchmark=pd.read_csv(d / "estimator_benchmark.csv"),
    )


def stratified_perm(values, factor, other):
    """Exact permutation test of a two-level factor within the levels of another (ClimGrass 2 x 2 design, 3 soils per cell:
    C(6,3)^2 = 400 labellings). Statistic = mean of the within-stratum differences (level 1 - level 0); two-sided P = share of
    labellings with |statistic| >= |observed|. Returns (observed difference, P)."""
    import itertools

    v, f, o = (np.asarray(x) for x in (values, factor, other))
    strata = [(v[o == k], f[o == k]) for k in np.unique(o)]
    obs = np.mean([x[g == 1].mean() - x[g == 0].mean() for x, g in strata])
    labellings = [list(itertools.combinations(range(len(x)), int(g.sum()))) for x, g in strata]
    ge = n = 0
    for combo in itertools.product(*labellings):
        stat = 0.0
        for (x, _), idx in zip(strata, combo):
            m = np.zeros(len(x), bool)
            m[list(idx)] = True
            stat += x[m].mean() - x[~m].mean()
        ge += abs(stat / len(strata)) >= abs(obs) - 1e-12
        n += 1
    return float(obs), ge / n
