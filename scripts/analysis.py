TIERS = ["Gold", "Silver", "Bronze", "Unidentified"]


import collections
import itertools
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from sklearn.metrics import silhouette_score

import ms2

TABLE_GROUP_ORDER = ["Bacteria", "Archaea", "Fungi", "Viridiplantae", "Animalia", "Protists"]


def collection(mode="POS"):
    """All reference samples of the 19 collection phyla (core NCBI phylum), with group and batch number."""
    s = ms2.samples(mode, analysis=False)
    s = s[s.taxonomy_scope == "core_candidate"].copy()

    s["genus1"] = ms2.genus(s)
    s["batch_no"] = s.batch.str.extract(r"batch_(\d+)")[0]
    return s


def phylum_table_order():
    """19 collection phyla grouped by organism group (table order), alphabetical within group."""
    p = ms2.phyla(analysis=False)
    p["g"] = p.ecological_group.map(TABLE_GROUP_ORDER.index)
    return p.sort_values(["g", "phylum"]).drop(columns="g")


def reference_trace_peaks(mode="POS"):

    a = ms2.joint_annotations(mode)
    rows = ms2.joint_rows(mode).set_index("feature_id")
    excl = set(ms2.sheet("joint_exclude_pos").feature_id.astype(str))
    named = a[
        a.tier.isin(["Gold", "Silver"]) & a.source.isin(["MZmine", "LipidSearch"]) & ~a.feature_id.isin(excl)
    ]
    named = named[~named.feature_id.map(rows.identity.fillna("")).str.startswith("IS ")].set_index("feature_id")
    pr = ms2.joint_unit_presence(mode)
    pn = pr[pr.feature_id.isin(set(named.index))]
    u, g = ms2.units(mode), ms2.phylum_group()
    out = []
    for p, us in u.groupby("phylum", sort=False):
        big = collections.Counter(us.batch).most_common(1)[0][0]
        cnt = pn[pn.unit.isin(set(us[us.batch == big].unit))].groupby("unit").size()
        rep = max(cnt.index, key=lambda x: (cnt[x], x))
        d = pn[pn.unit == rep]
        out.append(
            d.assign(
                group=g[p],
                units_in_phylum=len(us),
                mz=d.feature_id.map(rows.mz),
                rt=d.feature_id.map(rows.rt),
                name=d.feature_id.map(named.name),
                lipid_class=d.feature_id.map(named.lipid_class),
            )
        )
    return pd.concat(out, ignore_index=True)


def run_reference(R):
    s, ph = collection(), phylum_table_order()
    group = ph.set_index("phylum").ecological_group
    g = s.groupby("ncbi_phylum")
    summ = ph[["ecological_group", "phylum", "ncbi_taxid", "in_analysis"]].set_index("phylum")
    summ["samples"] = g.size()

    u = ms2.units("POS")
    n_units = u.groupby("phylum").size()
    counts = summ[["ecological_group", "in_analysis", "samples"]].join(n_units.rename("units"))
    assert set(n_units.index) == set(counts.index[counts.in_analysis])
    counts["n_shown"] = counts.units.fillna(counts.samples).astype(int)
    R.table("ref-unit-counts", counts.reset_index())
    R.number("ref-unit-counts", "analysis units, positive mode", len(u))
    R.number("ref-unit-counts", "analysis units, negative mode", len(ms2.units("NEG")))
    R.number("ref-unit-counts", "units in per-mg analyses, positive mode", int((u.per_mg_analyses == "yes").sum()))

    pk = reference_trace_peaks()
    assert (pk.groupby("phylum").units_in_phylum.first() == n_units).all()
    benchmark = ms2.sheet("ref_peaks")
    key = lambda d: d.unit + "|" + d.mz.round(4).astype(str) + "|" + d.rt.round(3).astype(str)
    hm = benchmark.assign(k=key(benchmark)).merge(
        pk.assign(k=key(pk))[["k", "height_norm"]], on="k", how="outer", validate="one_to_one"
    )
    assert hm.height.notna().all() and hm.height_norm.notna().all()
    assert ((hm.height_norm - hm.height).abs() / hm.height).max() < 1e-3
    pk = pk.rename(columns={"height_norm": "height"})
    R.table(
        "ref-trace-peaks",
        pk[["phylum", "group", "unit", "feature_id", "mz", "rt", "height", "name", "lipid_class"]],
    )
    per_unit = pk.groupby("phylum").size()
    R.number("ref-trace-peaks", "peaks per representative unit, min", int(per_unit.min()))
    R.number("ref-trace-peaks", "peaks per representative unit, max", int(per_unit.max()))

    d = ms2.sheet("diagnostic_ions")
    rule = {
        "fragment": "Fragment ion",
        "neutral_loss": "Neutral loss",
        "terpenoid_fragment": "Fragment ion (terpenoid)",
    }
    R.table(
        "chem-diagnostic-ion-rules",
        pd.DataFrame(
            {
                "lipid_class": d.lipid_class.str.replace("_", " "),
                "rule_type": d.type.map(rule),
                "ion_or_loss": d.ion_name.str.replace("_", " "),
                "mz_or_loss_da": d.m_z_or_neutral_loss,
            }
        ),
    )


def public_recurrence(R):

    T = ms2.sheet("public_totals").set_index("key").value.astype(float)
    ids = ms2.sheet("public_atlas_ids").astype({"feature_id": str})
    for mode in ("POS", "NEG"):
        atl = set(ms2.sheet(f"joint_atlas_{mode.lower()}").feature_id.astype(str)) - set(
            ms2.sheet(f"joint_exclude_{mode.lower()}").feature_id.astype(str)
        )
        listed = set(ids[ids["mode"] == mode].feature_id)
        assert listed == atl, (mode, len(listed), len(atl))
        assert T[f"by_mode.{mode}"] <= len(atl)
    a = ms2.sheet("public_reach")
    bm = ms2.sheet("public_reach_by_mode")
    assert a.n.sum() == T.searched and bm.groupby("mode").n.sum().to_dict() == {
        "NEG": T["by_mode.NEG"],
        "POS": T["by_mode.POS"],
    }
    for c in ("public", "environmental"):
        assert round((a[c] * a.n / 100).sum()) == T[c]
        w = bm.assign(v=bm[c] * bm.n).groupby("kingdom")[["v", "n"]].sum()
        assert (100 * w.v / w.n - a.set_index("kingdom")[c]).abs().max() < 0.06
    b = ms2.sheet("public_own_type")
    cl = ms2.sheet("public_class")
    assert np.allclose(cl.pct, 100 * cl.n_found / cl.n, atol=0.006)
    R.table("pub6-reach", a)

    R.table("pub6-own-type", b)
    R.table("pub6-class", cl)

    n = T.searched
    R.number(
        "pub6-reach",
        "enriched features searched",
        int(n),
        f"positive {int(T['by_mode.POS']):,}, negative {int(T['by_mode.NEG']):,}",
    )
    for k, lab in (
        ("public", "in any public file"),
        ("environmental", "in environmental samples"),
        ("true_soil", "in bulk soil or soil DOM"),
    ):
        R.number("pub6-reach", f"{lab} (%)", round(100 * T[k] / n, 1), f"{int(T[k]):,} features")
    for r in a.itertuples():
        R.number("pub6-reach", f"{r.kingdom}: any public (%)", round(r.public), f"{r.n:,} features")
        R.number("pub6-reach", f"{r.kingdom}: environmental (%)", round(r.environmental))
    for r in b[b.own].itertuples():
        R.number(
            "pub6-own-type",
            f"{r.group} features in {r.sample_type.lower()} samples (%)",
            round(r.pct, 1),
            f"OR {r.odds_ratio}, P {float(r.p):.0e}, n = {r.n_typed:,}",
        )
    mem = cl[
        (cl.family == "Membrane")
        & cl.sample_type.isin(["bulk_soil", "soil_extract_DOM"])
        & ~cl.lipid_class.str.contains("All|all")
    ]
    R.number(
        "pub6-class",
        "intact membrane classes found in bulk soil or soil DOM",
        int(mem.n_found.sum()),
        f"{mem.lipid_class.nunique()} Gold classes",
    )
    ly = cl[cl.lipid_class == "Lyso-PL"].set_index("sample_type").pct
    R.number("pub6-class", "Lyso-PL in bulk soil (%)", round(ly["bulk_soil"]))
    R.number("pub6-class", "Lyso-PL in soil DOM (%)", round(ly["soil_extract_DOM"]))


def joint_masks(mode="POS"):
    """Phylum and batch bit masks and unit counts per row of the jointly aligned table (present in >= 1 unit)."""
    pr = ms2.joint_unit_presence(mode)
    phyla = ms2.phylum_order()
    pbit = {p: 1 << i for i, p in enumerate(phyla)}
    bbit = {b: 1 << i for i, b in enumerate(sorted(pr.batch.unique()))}
    m = (
        pr.assign(pm=pr.phylum.map(pbit), bm=pr.batch.map(bbit))
        .groupby("feature_id")
        .agg(
            pm=("pm", lambda x: np.bitwise_or.reduce(x.unique())),
            bm=("bm", lambda x: np.bitwise_or.reduce(x.unique())),
            n_units=("unit", "size"),
        )
    )
    return m, pbit


def joint_sharing(mode="POS"):

    m, pbit = joint_masks(mode)
    excl = set(ms2.sheet(f"joint_exclude_{mode.lower()}").feature_id.astype(str))
    t = ms2.joint_tiers(mode).set_index("feature_id")
    c2 = set(t.index[t.tier_C2 == 1]) - excl
    nb = m.bm.map(lambda v: bin(v).count("1"))
    F = sorted(f for f in c2 if f in m.index and m.n_units[f] >= 2 and nb[f] >= 2)
    rows = ms2.joint_rows(mode).set_index("feature_id")
    cand = rows.loc[rows.index.isin(m.index), ["mz", "rt"]].sort_values("mz", kind="stable")
    cpm = m.pm.reindex(cand.index).to_numpy()
    nm = np.array([np.bitwise_or.reduce(cpm[k]) for k in ms2.joint_neighbours(rows, F, cand)])
    pm = m.pm.loc[F].to_numpy()
    g = ms2.phylum_group()
    out = []
    for a, b in itertools.combinations(ms2.phylum_order(), 2):
        da, db = (pm & pbit[a]) > 0, (pm & pbit[b]) > 0
        na, nb_, sh = int(da.sum()), int(db.sum()), int((da & db).sum())
        small, other = (da, b) if na <= nb_ else (db, a)
        sh_nb = int((small & ((nm & pbit[other]) > 0)).sum())
        out.append(
            {
                "phylum_1": a,
                "phylum_2": b,
                "group_1": g[a],
                "group_2": g[b],
                "n_detected_1": na,
                "n_detected_2": nb_,
                "n_shared": sh,
                "frac_of_smaller": round(sh / min(na, nb_), 4),
                "frac_of_smaller_neighbourhood": round(sh_nb / min(na, nb_), 4),
                "jaccard": round(sh / (na + nb_ - sh), 4),
            }
        )
    return pd.DataFrame(out), len(F)


def joint_enriched_signal(mode="POS"):

    excl = set(ms2.sheet("joint_exclude_pos").feature_id.astype(str))
    atlas = ms2.sheet("joint_atlas_pos").astype({"feature_id": str})
    atlas = atlas[(atlas.method == "IndVal") & ~atlas.feature_id.isin(excl)]
    pr = ms2.joint_unit_presence(mode)
    m, pbit = joint_masks(mode)
    u = ms2.units(mode)
    nunits = u.groupby("phylum").size()
    want = pr[pr.feature_id.isin(set(atlas.feature_id))]
    cent = want.groupby(["feature_id", "phylum"]).height_norm.sum().unstack(fill_value=0) / nunits
    cent = cent.reindex(columns=ms2.phylum_order(), fill_value=0)
    share = (
        np.array([cent.at[f, p] for f, p in zip(atlas.feature_id, atlas.phylum)])
        / cent.loc[atlas.feature_id].sum(axis=1).to_numpy()
    )
    rows = ms2.joint_rows(mode).set_index("feature_id")
    cand = rows.loc[rows.index.isin(m.index) & ~rows.index.isin(excl), ["mz", "rt"]].sort_values(
        "mz", kind="stable"
    )
    cpm = m.pm.reindex(cand.index).to_numpy()
    nm = np.array(
        [
            np.bitwise_or.reduce(cpm[k]) if len(k) else 0
            for k in ms2.joint_neighbours(rows, list(atlas.feature_id), cand)
        ]
    )
    own = atlas.phylum.map(pbit).to_numpy()
    pm = m.pm.reindex(atlas.feature_id).fillna(0).astype(np.int64).to_numpy()
    nm = nm | pm
    A = ms2.sheet("joint_indval_pairs_pos").astype({"feature_id": str}).set_index(["feature_id", "phylum"]).mean_A
    return pd.DataFrame(
        {
            "feature_id": atlas.feature_id.to_numpy(),
            "phylum": atlas.phylum.to_numpy(),
            "group": atlas.group.to_numpy(),
            "indval_batches": atlas.indval_batches.to_numpy(),
            "share_enriched": share.round(5),
            "share_within_batch": [A[(f, p)] for f, p in zip(atlas.feature_id, atlas.phylum)],
            "exclusive_row": ((pm & ~own) == 0).astype(int),
            "exclusive_neighbourhood": ((nm & ~own) == 0).astype(int),
        }
    )


def run_sharing(R):

    pos, n_quality = joint_sharing("POS")
    js = ms2.sheet("joint_sharing_pos")
    chk = pos.merge(js, on=["phylum_1", "phylum_2"], suffixes=("", "_reference"), validate="one_to_one")
    assert (chk.n_shared == chk.n_shared_reference).all() and (
        chk.n_detected_1 == chk.n_detected_1_reference
    ).all()
    assert (abs(100 * chk.frac_of_smaller - chk.pct_of_smaller) <= 0.051).all()
    assert (abs(100 * chk.frac_of_smaller_neighbourhood - chk.pct_of_smaller_neighbourhood) <= 0.051).all()
    R.number("share-heatmap-pos", "quality set features", n_quality)
    R.table("share-heatmap-pos", pos)
    R.number("share-heatmap-pos", "median_pct_of_smaller", round(100 * pos.frac_of_smaller.median(), 1), "41.6%")
    R.number("share-heatmap-pos", "median_pct_of_union", round(100 * pos.jaccard.median(), 1), "16.0%")
    for label, row in (
        ("max_pair_pct", pos.loc[pos.frac_of_smaller.idxmax()]),
        ("min_pair_pct", pos.loc[pos.frac_of_smaller.idxmin()]),
    ):
        R.number("share-heatmap-pos", label, round(100 * row.frac_of_smaller, 1), f"{row.phylum_1}-{row.phylum_2}")
    tp = pos[(pos.phylum_1 == "Thermoproteota") & (pos.phylum_2 == "Streptophyta")].iloc[0]
    R.number("share-heatmap-pos", "Thermoproteota_in_Streptophyta_pct", round(100 * tp.frac_of_smaller, 1))

    j = joint_enriched_signal("POS")
    benchmark = (
        ms2.sheet("joint_enriched_pos").astype({"feature_id": str}).set_index("feature_id").loc[j.feature_id]
    )
    assert (benchmark.exclusive_row.to_numpy() == j.exclusive_row.to_numpy()).all()
    assert (benchmark.exclusive_neighbourhood.to_numpy() == j.exclusive_neighbourhood.to_numpy()).all()
    assert np.abs(benchmark.share_enriched.to_numpy() - j.share_enriched.to_numpy()).max() < 5e-4
    e = pd.DataFrame(
        {
            "feature_id": j.feature_id,
            "biomarker_phylum": j.phylum,
            "biomarker_group": j.group,
            "indicator_batches": j.indval_batches,
            "signal_share": j.share_within_batch,
            "signal_share_all_units": j.share_enriched,
            "exclusive": j.exclusive_row == 1,
            "exclusive_neighbourhood": j.exclusive_neighbourhood == 1,
        }
    )
    R.table("share-exclusivity-by-filter", e)
    R.number("share-exclusivity-by-filter", "n_features", len(e), "enriched across >=2 batches")
    R.number("share-exclusivity-by-filter", "n_phyla", e.biomarker_phylum.nunique())
    R.number("share-exclusivity-by-filter", "median_signal_share_pct", round(100 * e.signal_share.median(), 1))
    R.number(
        "share-exclusivity-by-filter",
        "n_exclusive",
        int(e.exclusive.sum()),
        "no unit of another phylum detects it",
    )
    R.number(
        "share-exclusivity-by-filter",
        "n_exclusive_neighbourhood",
        int(e.exclusive_neighbourhood.sum()),
        "also no row within 5 ppm, 0.75 min",
    )
    R.number(
        "share-exclusivity-by-filter",
        "exclusive_Methanobacteriota",
        int(e[e.exclusive].biomarker_phylum.eq("Methanobacteriota").sum()),
    )

    excl = set(ms2.sheet("joint_exclude_pos").feature_id.astype(str))
    atl = ms2.sheet("joint_atlas_pos").astype({"feature_id": str})
    n = atl[~atl.feature_id.isin(excl)].groupby("phylum").size().reindex(ms2.phylum_order())
    b = ms2.sheet("joint_enriched_by_phylum").set_index("phylum").loc[ms2.phylum_order()]
    assert (n == b.biomarkers).all()
    tier = atl.feature_id.map(ms2.joint_annotations("POS").set_index("feature_id").tier)
    ann = (
        atl[~atl.feature_id.isin(excl) & tier.isin(["Gold", "Silver", "Bronze"])]
        .groupby("phylum")
        .size()
        .reindex(ms2.phylum_order(), fill_value=0)
    )
    assert (ann == b.annotated).all()
    t = pd.DataFrame({"organism_group": b.group, "Total": n, "Annotated (any tier)": ann})
    R.table("share-biomarker-tiers-pos", t, index=True)
    R.number("share-biomarker-tiers-pos", "total", int(t.Total.sum()))
    R.number(
        "share-biomarker-tiers-pos",
        "Streptophyta_share_pct",
        round(100 * t.Total["Streptophyta"] / t.Total.sum(), 1),
    )
    R.number("share-biomarker-tiers-pos", "Ascomycota", int(t.Total["Ascomycota"]))
    R.number(
        "share-biomarker-tiers-pos",
        "annotated_class_pct",
        round(100 * t["Annotated (any tier)"].sum() / t.Total.sum(), 1),
    )
    public_recurrence(R)


CHEM_GROUPS = {
    "Archaeal lipids": "Archaeol GDGT Archaeal",
    "Galactolipids": "MGDG DGDG MGMG DGMG",
    "Sulfolipids": "SQDG SQMG",
    "Betaine lipids": "DGTS LDGTS DGTA DGCC",
    "Terpenoids": "Terpenoid Prenol Hopanoid",
    "Sterols": "Sterol ST SE CE ZyE",
    "Quinones": "Co Quinone Ubiquinone",
    "Sphingolipids": "Cer Ceramide HexCer GlcCer SPB SPH CerP SHexCer AcHexCer Sphingolipid Sphingolipids PE-Cer",
    "TG": "TG OxTG",
    "DG, MG": "DG MG",
    "Wax esters": "WE",
    "Free fatty acids": "FA",
    "OAHFA": "OAHFA",
    "PC, SM and related": "PC SM PC/SM MePC LPC PC-O LPC-O",
    "PE": "PE LPE PEt LPEt PMe PMt LPMt BisMePE",
    "PG, CL": "PG LPG CL MLCL DLCL LCL BMP HBMP",
    "PI, PS, PA": "PI LPI PS LPS PA LPA cPA PIP BisMePA BisMeLPA",
    "Unresolved phospholipids": "Glycerophospholipid Glycerophospholipids",
}
CHEM_GROUP_OF = {c: g for g, cs in CHEM_GROUPS.items() for c in cs.split()}
CHEM_FAMILIES = [
    "C20–C20 archaeols",
    "C20–C25 archaeols",
    "Hydroxyarchaeols",
    "Galactolipids",
    "SQDG",
    "DGTS",
    "CoQ6–CoQ8",
    "OAHFA",
]


def chem_chains(mol):
    m = re.match(r"^[^(]+\(([^)]*)\)", mol or "")
    if not m:
        return []
    parts = re.split(r"[_/]", m.group(1))
    return parts if all(re.match(r"^[A-Za-z]*-?\d+:\d+", p) for p in parts) else []


def chem_family(name, cls):
    n = name or ""
    if cls == "Archaeol":
        if re.search(r"OH|[Hh]ydroxy", n):
            return "Hydroxyarchaeols"
        ch = sorted(int(c.split(":")[0]) for c in chem_chains(n))
        return {(20, 20): "C20–C20 archaeols", (20, 25): "C20–C25 archaeols"}.get(
            tuple(ch), "Other archaeal lipids"
        )
    if cls in ("MGDG", "DGDG"):
        return "Galactolipids"
    if cls in ("SQDG", "DGTS", "OAHFA"):
        return cls
    if cls in ("Co", "Quinone", "Ubiquinone") and re.search(r"(Q|UQ)\(?\s*([678])\b", n):
        return "CoQ6–CoQ8"
    return ""


def chem_annotated_enriched():

    out = []
    for mode in ("POS", "NEG"):
        ann = ms2.joint_annotations(mode).set_index("feature_id")
        if mode == "POS":
            ov = ms2.sheet("joint_archlips_overlay_pos").astype({"feature_id": str})
            ov = ov[ov["apply"].astype(str) == "1"].set_index("feature_id")
            ann.loc[ov.index, ["tier", "name", "lipid_class", "ls_molecule"]] = (
                ov[["tier", "name", "lipid_class"]].assign(ls_molecule="").values
            )
        ex = set(ms2.sheet(f"joint_exclude_{mode.lower()}").feature_id.astype(str))
        atl = ms2.sheet(f"joint_atlas_{mode.lower()}").astype({"feature_id": str})
        atl = atl[~atl.feature_id.isin(ex)]
        a = ann.reindex(atl.feature_id).fillna("")
        keep = a.tier.isin(["Gold", "Silver", "Bronze"]).to_numpy() & (a.lipid_class != "").to_numpy()
        a, atl = a[keep], atl[keep]
        mol = [m or (n if "(" in n else "") for m, n in zip(a.ls_molecule, a.name)]
        out.append(
            pd.DataFrame(
                {
                    "mode": mode,
                    "feature_id": atl.feature_id.to_numpy(),
                    "phylum": atl.phylum.to_numpy(),
                    "tier": a.tier.to_numpy(),
                    "lipid_class": a.lipid_class.to_numpy(),
                    "group_row": [CHEM_GROUP_OF.get(c, "Other") for c in a.lipid_class],
                    "family": [chem_family(n or m, c) for n, m, c in zip(a.name, mol, a.lipid_class)],
                    "molecule": mol,
                }
            )
        )
    return pd.concat(out, ignore_index=True)


def run_lipid_chemistry(R):
    order, g = ms2.phylum_order(), ms2.phylum_group()
    rows = chem_annotated_enriched()
    n_ann = rows.groupby("phylum").size().reindex(order, fill_value=0)
    cnt = rows.groupby(["phylum", "group_row"]).size()
    grp = pd.DataFrame(
        [
            {
                "phylum": p,
                "group": g[p],
                "annotated": int(n_ann[p]),
                "group_row": k,
                "n": int(cnt.get((p, k), 0)),
                "pct": round(100 * cnt.get((p, k), 0) / n_ann[p], 1) if n_ann[p] else 0,
            }
            for p in order
            for k in CHEM_GROUPS
        ]
    )
    benchmark = ms2.sheet("chem_reference_groups")
    chk = grp.merge(benchmark, on=["phylum", "group_row"], suffixes=("", "_reference"), validate="one_to_one")
    assert (
        len(chk) == len(benchmark)
        and (chk.n == chk.n_reference).all()
        and (chk.annotated == chk.annotated_reference).all()
    )
    R.table("chem3-lipid-groups", grp)
    fam = rows[rows.family != ""].groupby(["family", "phylum"]).size()
    fams = pd.DataFrame(
        [
            {"family": f, "phylum": p, "group": g[p], "n": int(fam.get((f, p), 0))}
            for f in CHEM_FAMILIES
            for p in order
        ]
    )
    slaf = ms2.sheet("chem_reference_families")
    chk = fams.merge(slaf, on=["family", "phylum"], suffixes=("", "_reference"), validate="one_to_one")
    assert len(chk) == len(slaf) and (chk.n == chk.n_reference).all()
    R.table("chem3-families", fams)
    for k in (
        "archaeal_rows",
        "chain_profiles",
        "chain_indices",
        "bacterial_type_units",
        "bacterial_type_split",
        "shared_examples",
        "coverage",
        "class_chains",
        "lyso_units",
        "typical_chains",
        "typical_tests",
        "sphingoid_rows",
    ):
        R.table("chem3-" + k.replace("_", "-"), ms2.sheet("chem_" + k))
    js = {
        k: dict(zip(ms2.sheet(f"chem_{k}_json").key, ms2.sheet(f"chem_{k}_json").value))
        for k in ("controls", "profiles")
    }

    N = lambda item, key, v, note="": R.number(item, key, v, note)
    f = fams.pivot(index="family", columns="phylum", values="n")
    N("chem3-lipid-groups", "annotated enriched features, both modes", int(n_ann.sum()))
    N(
        "chem3-families",
        "galactolipids in Streptophyta",
        int(f.loc["Galactolipids", "Streptophyta"]),
        f"of {int(f.loc['Galactolipids'].sum())}",
    )
    N(
        "chem3-families",
        "SQDG in Streptophyta",
        int(f.loc["SQDG", "Streptophyta"]),
        f"of {int(f.loc['SQDG'].sum())}",
    )
    N(
        "chem3-families",
        "OAHFA in Ascomycota and Streptophyta",
        int(f.loc["OAHFA", ["Ascomycota", "Streptophyta"]].sum()),
        f"of {int(f.loc['OAHFA'].sum())}",
    )
    a = ms2.sheet("chem_archaeal_rows")
    a = a[a.level == "confirmed"]
    N(
        "chem3-archaeal-rows",
        "archaeols confirmed by diagnostic ions",
        len(a),
        "all in " + ", ".join(sorted(a.phylum.unique())),
    )
    c = ms2.sheet("chem_coverage")
    n = c[c.group != "Archaea"]
    N("chem3-coverage", "membrane signal with a chain pair, min %", round(n.pct_membrane_signal.min()))
    N("chem3-coverage", "membrane signal with a chain pair, max %", round(n.pct_membrane_signal.max()))
    i = ms2.sheet("chem_chain_indices")
    i = i[(i.weight == "signal") & (i.fill == "own") & (i.prey_type == "without") & (i.phylum != "Heterolobosea")]
    gm = i.groupby("group")[["saturated", "odd", "three_or_more_db"]].mean()
    N("chem3-chain-indices", "odd-numbered chains, Bacteria %", round(gm.odd["Bacteria"]))
    N("chem3-chain-indices", "odd-numbered chains, other groups max %", round(gm.odd.drop("Bacteria").max()))
    for k in ("Viridiplantae", "Animalia", "Fungi"):
        N("chem3-chain-indices", f"chains with >= 3 double bonds, {k} %", round(gm.three_or_more_db[k]))
    t = i.set_index("phylum")
    for p in ("Bacillota", "Actinomycetota", "Basidiomycota", "Ascomycota", "Streptophyta", "Evosea"):
        N("chem3-chain-indices", f"{p} top chain %", round(t.top_pct[p]), t.top_chain[p])
    b = ms2.sheet("chem_bacterial_type_split")
    b["t"] = b.both + b.c17_c19_monoene + b.odd_saturated
    m = b.groupby("phylum").t.mean()
    N(
        "chem3-bacterial-type-split",
        "E. coli and Klebsiella, bacterial-type %",
        round(b[b.unit.str.contains("LHKa|ECOLI")].t.mean()),
    )
    for p in ("Bacillota", "Actinomycetota", "Heterolobosea", "Evosea", "Nematoda"):
        N("chem3-bacterial-type-split", f"{p}, bacterial-type %", round(m[p]))
    N(
        "chem3-shared-examples",
        "membrane features compared between groups",
        int(float(js["profiles"]["rows_two_groups"])),
    )
    N(
        "chem3-shared-examples",
        "with a different main chain pair",
        int(float(js["profiles"]["direct_definition"])),
        f"{100 * float(js['profiles']['direct_definition']) / float(js['profiles']['rows_two_groups']):.0f}%",
    )
    N(
        "chem3-shared-examples",
        "Gold names matching the MS/MS pair %",
        round(float(js["controls"]["gold_primary.match_pct"])),
    )


PERMUTATIONS = 9999


def joint_braycurtis(mode="POS"):

    u = ms2.units(mode)
    q = u[u.per_mg_analyses == "yes"].set_index("unit")
    rows = ms2.joint_rows(mode).set_index("feature_id")
    t = ms2.joint_tiers(mode).set_index("feature_id")
    excl = set(ms2.sheet(f"joint_exclude_{mode.lower()}").feature_id.astype(str))
    c2 = t.index[
        (t.tier_C2 == 1) & ~t.index.isin(excl) & ~rows.identity.reindex(t.index).fillna("").str.startswith("IS ")
    ]
    pr = ms2.joint_unit_presence(mode)
    pr = pr[pr.unit.isin(q.index) & pr.feature_id.isin(set(c2))]
    v = pr.height_norm / (q.standard_factor * q.dry_mass_mg).reindex(pr.unit).to_numpy()
    phyla = sorted(u.phylum.unique())
    n = q.groupby("phylum").size()
    cent = (pr.assign(v=v.to_numpy()).groupby(["feature_id", "phylum"]).v.sum().unstack(fill_value=0) / n).reindex(
        columns=phyla, fill_value=0
    )
    X = cent.to_numpy().T
    D = np.zeros((len(phyla), len(phyla)))
    for a, b in itertools.combinations(range(len(phyla)), 2):
        D[a, b] = D[b, a] = np.abs(X[a] - X[b]).sum() / (X[a] + X[b]).sum()
    return pd.DataFrame(D, index=phyla, columns=phyla)


def mantel_r1(D, mode="POS", nperm=9999, seed=20261012):

    from scipy.cluster.hierarchy import cophenet, linkage

    rng = np.random.default_rng(seed)
    phyla = list(D.index)
    P = len(phyla)
    ev = ms2.sheet("evo_reference_pairs")
    ev = ev[ev["mode"] == {"POS": "Positive", "NEG": "Negative"}[mode]]
    EVO = {frozenset((a, b)): d for a, b, d in zip(ev.phylum_1, ev.phylum_2, ev.ssu_distance)}
    u = ms2.units(mode)
    bat = {p: set(u[u.phylum == p].batch) for p in phyla}
    E, BO = np.zeros((P, P)), np.zeros((P, P))
    for a, b in itertools.combinations(range(P), 2):
        E[a, b] = E[b, a] = EVO[frozenset((phyla[a], phyla[b]))]
        BO[a, b] = BO[b, a] = len(bat[phyla[a]] & bat[phyla[b]]) / len(bat[phyla[a]] | bat[phyla[b]])
    iu = np.triu_indices(P, 1)

    def resid(y, x):
        X = np.column_stack([np.ones_like(x), x])
        return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]

    def mantel(Dm, Em, partial=None):
        d = Dm[iu] if partial is None else resid(Dm[iu], partial[iu])
        r_of = lambda Ep: np.corrcoef(d, Ep[iu] if partial is None else resid(Ep[iu], partial[iu]))[0, 1]
        r0, ex = r_of(Em), 0
        for _ in range(nperm):
            pm = rng.permutation(P)
            ex += r_of(Em[np.ix_(pm, pm)]) >= r0
        return float(r0), (ex + 1) / (nperm + 1)

    Dm = D.to_numpy()
    r, p = mantel(Dm, E)
    rp, pp = mantel(Dm, E, BO)
    coph = cophenet(linkage(Dm[iu], "average"), Dm[iu])[0]
    pairs = pd.DataFrame(
        {
            "phylum_1": [phyla[a] for a in iu[0]],
            "phylum_2": [phyla[b] for b in iu[1]],
            "ssu_distance": E[iu],
            "braycurtis": Dm[iu],
            "batch_overlap": BO[iu].round(3),
        }
    )
    return {
        "mantel_r": round(r, 3),
        "p": round(p, 4),
        "partial_mantel_r": round(rp, 3),
        "partial_p": round(pp, 4),
        "cophenetic_r": round(float(coph), 3),
    }, pairs


def run_evolution(R):

    g = ms2.phylum_group()
    allpairs, mt = [], []
    for mode, label in (("POS", "Positive"), ("NEG", "Negative")):
        D = joint_braycurtis(mode)
        ref = ms2.sheet(f"evo_reference_r1_{mode.lower()}")
        ref.index = ref.columns
        assert np.abs(D.loc[ref.index, ref.columns].to_numpy() - ref.to_numpy()).max() < 1e-4
        res, pairs = mantel_r1(D, mode)
        benchmark = ms2.sheet("evo_reference_mantel").set_index("mode").loc[label]
        assert all(abs(res[k] - benchmark[k]) < 1e-9 for k in res), (res, benchmark.to_dict())
        if mode == "POS":
            R.table("evo4-braycurtis-pos", D, index=True)
        else:
            from scipy.cluster.hierarchy import linkage

            R.table("sup-braycurtis-neg", D, index=True)
            iu = np.triu_indices(len(D), 1)
            L = linkage(D.to_numpy()[iu], "average")
            R.table(
                "sup-upgma-neg",
                pd.DataFrame(L, columns=["a", "b", "height", "size"]).assign(leaf_order=pd.Series(list(D.index))),
            )
        mt.append({"mode": label, **res})
        allpairs.append(
            pairs.assign(
                mode=label,
                group_1=pairs.phylum_1.map(g),
                group_2=pairs.phylum_2.map(g),
                same_group=(pairs.phylum_1.map(g) == pairs.phylum_2.map(g)).astype(int),
            )
        )
        for k in ("mantel_r", "p", "partial_mantel_r", "partial_p", "cophenetic_r"):
            R.number("evo4-mantel", f"{label} {k}", res[k])
    R.table("evo4-mantel", pd.DataFrame(mt))
    pairs = pd.concat(allpairs, ignore_index=True)
    R.table(
        "evo4-pairs",
        pairs[
            [
                "mode",
                "phylum_1",
                "phylum_2",
                "group_1",
                "group_2",
                "same_group",
                "ssu_distance",
                "braycurtis",
                "batch_overlap",
            ]
        ],
    )
    pos = pairs[pairs["mode"] == "Positive"].assign(similarity=lambda d: 1 - d.braycurtis)
    for k, lab in ((1, "same organism group"), (0, "different groups")):
        d = pos[pos.same_group == k]
        R.number(
            "evo4-pairs",
            f"similarity, {lab}, mean",
            round(d.similarity.mean(), 2),
            f"{len(d)} pairs, positive mode",
        )
    top = pos[pos.same_group == 0].sort_values("similarity").iloc[-1]
    R.number(
        "evo4-pairs",
        "most similar pair of different groups",
        f"{top.phylum_1}–{top.phylum_2}",
        f"{top.similarity:.2f}",
    )
    for label in ("Positive", "Negative"):
        d = pairs[(pairs["mode"] == label) & (pairs.batch_overlap == 0)]
        R.number(
            "evo4-pairs",
            f"{label}: Pearson r, pairs sharing no batch",
            round(float(np.corrcoef(d.ssu_distance, d.braycurtis)[0, 1]), 2),
            f"{len(d)} pairs; no permutation test",
        )


FP_GROUPS = ["Bacteria", "Archaea", "Viridiplantae", "Protists", "Fungi", "Animalia"]
FP_ORDER = [
    "Actinomycetota",
    "Bacillota",
    "Pseudomonadota",
    "Methanobacteriota",
    "Thermoproteota",
    "Chlorophyta",
    "Streptophyta",
    "Discosea",
    "Evosea",
    "Heterolobosea",
    "Ascomycota",
    "Basidiomycota",
    "Mucoromycota",
    "Arthropoda",
    "Mollusca",
    "Nematoda",
]


def joint_permg(mode="POS"):

    u = ms2.units(mode)
    q = u[u.per_mg_analyses == "yes"].set_index("unit").sort_index()
    rows = ms2.joint_rows(mode).set_index("feature_id")
    t = ms2.joint_tiers(mode)
    excl = set(ms2.sheet(f"joint_exclude_{mode.lower()}").feature_id.astype(str))
    ident = rows.identity.reindex(t.feature_id).fillna("").to_numpy()
    c2 = t.feature_id[
        (t.tier_C2 == 1).to_numpy()
        & ~t.feature_id.isin(excl).to_numpy()
        & ~pd.Series(ident).str.startswith("IS ").to_numpy()
    ].to_numpy()
    cix = pd.Series(np.arange(len(c2)), index=c2)
    pr = ms2.joint_unit_presence(mode)
    pr = pr[pr.unit.isin(q.index) & pr.feature_id.isin(cix.index)]
    H = np.zeros((len(q), len(c2)))
    H[q.index.get_indexer(pr.unit), cix.reindex(pr.feature_id).to_numpy()] = pr.height_norm.to_numpy()
    keep = H.sum(0) > 0
    X = H[:, keep] / (q.standard_factor * q.dry_mass_mg).to_numpy()[:, None]
    return X, c2[keep], q.phylum.to_numpy()


def fp_ssu(phyla, mode="POS"):
    ev = ms2.sheet("evo_reference_pairs")
    ev = ev[ev["mode"] == {"POS": "Positive", "NEG": "Negative"}[mode]]
    E = {frozenset((a, b)): d for a, b, d in zip(ev.phylum_1, ev.phylum_2, ev.ssu_distance)}
    P = len(phyla)
    M = np.zeros((P, P))
    for a, b in itertools.combinations(range(P), 2):
        M[a, b] = M[b, a] = E[frozenset((phyla[a], phyla[b]))]
    return M


def fp_simper(X, lab):

    out = []
    for p in sorted(set(lab)):
        t = lab == p
        con = np.abs(X[t].mean(0) - X[~t].mean(0))
        pct = con / con.sum() * 100
        cum = np.cumsum(np.sort(pct)[::-1])
        out.append(
            dict(
                phylum=p,
                n_units=int(t.sum()),
                n_lipids=X.shape[1],
                n50=int(np.searchsorted(cum, 50, side="left") + 1),
                max_single_pct=round(float(pct.max()), 4),
            )
        )
    return pd.DataFrame(out)


def fp_subsampling(X, seed=20261012, nsub=100, block=600):

    from scipy.spatial.distance import pdist

    rng = np.random.default_rng(seed)
    n, p = X.shape
    fracs = [0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
    ks = [max(1, int(round(fr * p))) for fr in fracs]
    draws = [[rng.choice(p, size=k, replace=False) for _ in range(nsub)] for k in ks]
    Ms = []
    for dr in draws:
        M = np.zeros((p, nsub))
        for c, idx in enumerate(dr):
            M[idx, c] = 1.0
        Ms.append(M)
    I, J = np.triu_indices(n, 1)
    full = pdist(X, "braycurtis")
    num = [np.zeros((len(I), nsub)) for _ in fracs]
    for b in range(0, len(I), block):
        Dabs = np.abs(X[I[b : b + block]] - X[J[b : b + block]])
        for f, M in enumerate(Ms):
            num[f][b : b + block] = Dabs @ M
    out = []
    for f, (fr, k, M) in enumerate(zip(fracs, ks, Ms)):
        S = X @ M
        rs = []
        for c in range(nsub):
            ok = S[:, c] > 0
            with np.errstate(invalid="ignore", divide="ignore"):
                d = num[f][:, c] / (S[I, c] + S[J, c])
            mm = ok[I] & ok[J]
            rs.append(np.corrcoef(d[mm], full[mm])[0, 1])
        rs = np.array(rs)
        out.append(
            dict(
                fraction=fr,
                n_lipids=k,
                mean_r=round(float(rs.mean()), 5),
                p5_r=round(float(np.quantile(rs, 0.05)), 5),
                p95_r=round(float(np.quantile(rs, 0.95)), 5),
                std_r=round(float(rs.std()), 5),
            )
        )
    out.append(dict(fraction=1.0, n_lipids=p, mean_r=1.0, p5_r=1.0, p95_r=1.0, std_r=0.0))
    return pd.DataFrame(out)


def fp_removal(X, fids, lab, seed=20261015, nperm=9999, nrand=10, minphyla=(8, 12, 16)):

    from scipy.optimize import nnls
    from scipy.spatial.distance import pdist

    rng = np.random.default_rng(seed)
    phyla = sorted(set(lab))
    P = len(phyla)
    EVM = fp_ssu(phyla)
    iu = np.triu_indices(P, 1)
    ev = EVM[iu]
    li = np.array([phyla.index(x) for x in lab])
    nph = np.bincount(li, minlength=P)
    atlas = np.isin(fids, ms2.sheet("joint_atlas_pos").feature_id.astype(str))
    det_phyla = np.array([(X[lab == p] > 0).any(0) for p in phyla]).sum(0)
    sets = {"full": np.arange(len(fids)), "no_atlas": np.nonzero(~atlas)[0]}
    for m in minphyla:
        sets[f"shared_{m}"] = np.nonzero(~atlas & (det_phyla >= m))[0]

    def Z(cols, rep):
        return (X[:, cols] > 0).astype(float) if rep == "detection" else X[:, cols]

    def cdist(cols, rep):
        Zc = Z(cols, rep)
        C = np.array([Zc[li == a].mean(0) for a in range(P)])
        return pdist(C, "braycurtis") if (C.sum(1) > 0).all() else None

    def mantel(d):
        r0 = np.corrcoef(d, ev)[0, 1]
        perms = [rng.permutation(P) for _ in range(nperm)]
        ex = sum(np.corrcoef(d, EVM[np.ix_(pm, pm)][iu])[0, 1] >= r0 for pm in perms)
        return float(r0), (ex + 1) / (nperm + 1)

    def loo(Zc):
        S = np.array([Zc[li == a].sum(0) for a in range(P)])
        okp = okg = 0
        g = ms2.phylum_group()
        for i in range(len(lab)):
            C = S.copy()
            C[li[i]] -= Zc[i]
            n = nph.copy()
            n[li[i]] -= 1
            keep = n > 0
            A = (C[keep] / n[keep][:, None]).T
            na = np.linalg.norm(A, axis=0)
            na[na == 0] = 1
            y = Zc[i]
            coef, _ = nnls(A / na, y / (np.linalg.norm(y) or 1))
            pred = np.array(phyla)[keep][int(np.argmax(coef))] if coef.max() > 0 else ""
            okp += pred == lab[i]
            okg += bool(pred) and g[pred] == g[lab[i]]
        return okp, okg

    res = {}
    for s, cols in sets.items():
        for rep in ("abundance", "detection"):
            d = cdist(cols, rep)
            res[(s, rep, "mantel")] = mantel(d) if d is not None else (np.nan, np.nan)
    rnd = []
    for s in [k for k in sets if k != "full"]:
        k = len(sets[s])
        for draw in range(nrand):
            cols = np.sort(rng.choice(len(fids), size=k, replace=False))
            row = dict(set=s, draw=draw, n_lipids=k)
            for rep in ("abundance", "detection"):
                d = cdist(cols, rep)
                row[f"mantel_r_{rep}"] = round(float(np.corrcoef(d, ev)[0, 1]), 4) if d is not None else np.nan
                row[f"loo_phylum_{rep}"], row[f"loo_group_{rep}"] = loo(Z(cols, rep))
            rnd.append(row)
    rnd = pd.DataFrame(rnd)
    out = []
    n = len(lab)
    for s, cols in sets.items():
        (ra, pa), (rd, pd_) = res[(s, "abundance", "mantel")], res[(s, "detection", "mantel")]
        la, ga = loo(Z(cols, "abundance"))
        ld, _ = loo(Z(cols, "detection"))
        rr = rnd[rnd.set == s]
        rl, rm = 100 * rr.loo_phylum_abundance / n, rr.mantel_r_abundance.dropna()
        out.append(
            dict(
                set=s,
                n_lipids=len(cols),
                mantel_abundance=round(ra, 4),
                p_abundance=pa,
                mantel_detection=round(rd, 4),
                p_detection=pd_,
                loo_abundance_pct=round(100 * round(la / n, 4), 1),
                loo_detection_pct=round(100 * round(ld / n, 4), 1),
                loo_group_abundance_pct=round(100 * round(ga / n, 4), 1),
                random_loo_min=round(rl.min(), 1) if len(rr) else np.nan,
                random_loo_max=round(rl.max(), 1) if len(rr) else np.nan,
                random_mantel_min=round(rm.min(), 3) if len(rm) else np.nan,
                random_mantel_max=round(rm.max(), 3) if len(rm) else np.nan,
                random_mantel_undefined=int(len(rr) - len(rm)),
            )
        )
    shared = sets["shared_12"]
    cent = pd.DataFrame([X[lab == p][:, shared].mean(0) for p in phyla], index=phyla, columns=fids[shared])
    return pd.DataFrame(out), rnd, cent, int(atlas.sum())


def fp_heatmap(cent, ntop=60):

    g = ms2.phylum_group()
    C = cent.map(lambda v: float(f"{v:.6g}"))
    Zs = C / C.max(0)
    var = Zs.var(0, ddof=0).to_numpy()
    top = sorted(range(C.shape[1]), key=lambda j: -var[j])[:ntop]
    ph = list(C.index)
    gm = {(gr, j): Zs.iloc[[i for i, p in enumerate(ph) if g[p] == gr], j].mean() for gr in FP_GROUPS for j in top}
    best = {j: max(FP_GROUPS, key=lambda gr: gm[(gr, j)]) for j in top}
    order = sorted(top, key=lambda j: (FP_GROUPS.index(best[j]), -gm[(best[j], j)]))
    return pd.DataFrame(
        [
            dict(
                feature_id=C.columns[j],
                column=k + 1,
                top_group=best[j],
                phylum=p,
                scaled=round(Zs.iloc[i, j], 4),
                detected=int(C.iloc[i, j] > 0),
            )
            for k, j in enumerate(order)
            for i, p in enumerate(ph)
        ]
    )


def run_patterns(R):

    g = ms2.phylum_group()
    X, fids, lab = joint_permg("POS")
    n50 = fp_simper(X, lab).assign(
        group=lambda d: d.phylum.map(g), order=lambda d: d.phylum.map({p: i + 1 for i, p in enumerate(FP_ORDER)})
    )
    ref = ms2.sheet("fig5_reference_n50").set_index("phylum")
    assert (n50.set_index("phylum").n50 == ref.n50).all() and np.allclose(
        n50.set_index("phylum").max_single_pct, ref.max_single_pct, atol=5e-3
    )
    R.table("fp5-n50", n50)
    R.number(
        "fp5-n50",
        "features for 50% of a fingerprint, median",
        int(n50.n50.median()),
        "positive mode, per mg, 44,640 features",
    )
    R.number("fp5-n50", "features for 50% of a fingerprint, min", int(n50.n50.min()))
    R.number("fp5-n50", "features for 50% of a fingerprint, max", int(n50.n50.max()))
    R.number("fp5-n50", "largest single-feature contribution (%)", round(n50.max_single_pct.max(), 1))
    rem, rnd, cent, natlas = fp_removal(X, fids, lab)
    ref = ms2.sheet("fig5_reference_removal").set_index("set")
    chk = rem.set_index("set")
    for c in [
        "n_lipids",
        "mantel_abundance",
        "p_abundance",
        "mantel_detection",
        "p_detection",
        "loo_abundance_pct",
        "loo_detection_pct",
        "loo_group_abundance_pct",
        "random_loo_min",
        "random_loo_max",
        "random_mantel_min",
        "random_mantel_max",
        "random_mantel_undefined",
    ]:
        a, b = chk[c].astype(float), ref[c].astype(float)
        tol = 2e-4 if c.startswith("mantel") else 1e-9
        assert np.allclose(a, b, atol=tol, equal_nan=True), (c, a.to_dict(), b.to_dict())
    R.table("fp5-removal", rem)
    R.table("fp5-removal-random", rnd)
    R.number(
        "fp5-removal",
        "phylum-enriched features among the quality-filtered features",
        natlas,
        "section-18 atlas, positive mode",
    )
    lab_ = {
        "full": "all features",
        "no_atlas": "enriched features removed",
        "shared_8": "removed, in >=8 phyla",
        "shared_12": "removed, in >=12 phyla",
        "shared_16": "removed, in all 16 phyla",
    }
    for r in rem.itertuples():
        L = lab_[r.set]
        R.number("fp5-removal", f"{L}: features", r.n_lipids)
        R.number("fp5-removal", f"{L}: Mantel r, abundance", r.mantel_abundance, f"P = {r.p_abundance:.4f}")
        R.number("fp5-removal", f"{L}: Mantel r, detection", r.mantel_detection, f"P = {r.p_detection:.4f}")
        R.number(
            "fp5-removal",
            f"{L}: assigned to phylum (%), abundance",
            r.loo_abundance_pct,
            "140 units, leave one out",
        )
        R.number("fp5-removal", f"{L}: assigned to phylum (%), detection", r.loo_detection_pct)
    hm = fp_heatmap(cent)
    ref = ms2.sheet("fig5_reference_heatmap")
    ref["feature_id"] = ref.feature_id.astype(str)
    m = hm.merge(ref, on=["column", "phylum"], suffixes=("", "_reference"))
    assert (
        len(m) == len(ref) == len(hm)
        and (m.feature_id == m.feature_id_reference).all()
        and (m.top_group == m.top_group_reference).all()
        and (m.detected == m.detected_reference).all()
        and np.allclose(m.scaled, m.scaled_reference, atol=1e-3)
    )
    R.table("fp5-shared-heatmap", hm)
    R.number("fp5-shared-heatmap", "features in >=12 phyla after removal", cent.shape[1])
    sub = []
    for mode, label in (("POS", "Positive"), ("NEG", "Negative")):
        Xm = X if mode == "POS" else joint_permg("NEG")[0]
        sub.append(fp_subsampling(Xm).assign(mode=label))
    sub = pd.concat(sub, ignore_index=True)[["mode", "fraction", "n_lipids", "mean_r", "p5_r", "p95_r", "std_r"]]
    ref = ms2.sheet("fig5_reference_subsampling")
    assert np.allclose(
        sub[["n_lipids", "mean_r", "p5_r", "p95_r", "std_r"]].to_numpy(float),
        ref[["n_lipids", "mean_r", "p5_r", "p95_r", "std_r"]].to_numpy(float),
        atol=2e-5,
    )
    R.table("fp5-subsampling", sub)
    for r in sub[sub.fraction == 0.05].itertuples():
        R.number(
            "fp5-subsampling",
            f"{r.mode}: r with all features, 5% random features",
            round(r.mean_r, 2),
            f"{r.n_lipids:,} features; 100 subsets",
        )


REC_GROUPS = ["Bacteria", "Archaea", "Viridiplantae", "Fungi", "Protists", "Animalia"]


def rec_norm(M):
    s = M.sum(0, keepdims=True)
    return np.where(s > 0, M / np.where(s > 0, s, 1), 0.0)


def rec_em(A, y, bg=None, iters=220, tol=1e-6):

    yn = y / y.sum()
    if bg is not None:
        A = np.column_stack([A, bg / bg.sum()])
    nz = yn > 0
    A, yn = A[nz], yn[nz]
    w = np.full(A.shape[1], 1 / A.shape[1])
    for _ in range(iters):
        wn = w * (A.T @ (yn / np.maximum(A @ w, 1e-300)))
        wn /= wn.sum()
        if np.abs(wn - w).max() < tol:
            w = wn
            break
        w = wn
    return w[:-1] if bg is not None else w


def rec_matrix():

    d = ms2.recognition_inputs()
    cult, feat, X0, Y0 = d["cultures"], d["features"], d["X"], d["Y"]
    mrf = d["mrf"]
    dom = mrf[mrf.is_dominant_adduct == "YES"].set_index(["polarity", "class"]).gmean_mrrf.to_dict()
    pos = lambda c, m=0.02: 13.711 * max(dom[("POS", c)] / dom[("POS", "PC")], m)
    neg = lambda c, m=0.05: 2.299 * max(dom[("NEG", c)] / dom[("NEG", "PE")], m)
    clean = {
        ("POS", "PC"): pos("PC"),
        ("POS", "PC/SM"): pos("PC"),
        ("POS", "SM"): pos("SM"),
        ("POS", "CerPE"): pos("SM"),
        ("POS", "PE"): pos("PE"),
        ("POS", "PG"): pos("PG"),
        ("POS", "CL"): pos("PG"),
        ("POS", "BMP"): pos("PG"),
        ("POS", "PI"): pos("PI"),
        ("POS", "PS"): pos("PS"),
        ("POS", "DGTS"): pos("DGTS"),
        ("POS", "HexCer"): pos("HexCer"),
        ("POS", "Hex2Cer"): pos("HexCer"),
        ("POS", "Hex3Cer"): pos("HexCer"),
        ("POS", "MGDG"): pos("MGDG"),
        ("POS", "DGDG"): pos("DGDG"),
        ("POS", "SQDG"): pos("SQDG"),
        ("POS", "PA"): 13.711 * dom[("POS", "PA")] / 10.5 / dom[("POS", "PC")],
        ("NEG", "PE"): neg("PE"),
        ("NEG", "PG"): neg("PG"),
        ("NEG", "CL"): neg("PG"),
        ("NEG", "BMP"): neg("PG"),
        ("NEG", "PI"): neg("PI"),
        ("NEG", "PS"): neg("PS"),
        ("NEG", "PC"): neg("PC"),
        ("NEG", "SM"): neg("SM"),
        ("NEG", "SQDG"): neg("SQDG"),
        ("NEG", "PA"): 2.299 * dom[("NEG", "PA")] / 10.5 / dom[("NEG", "PE")],
    }
    old = {(r.mode, r.lipid_class): r.used for r in d["responses"].itertuples()}
    keys = list(zip(feat["mode"], feat.lipid_class))
    ratio = np.array([old.get(k, 1.0) for k in keys]) / np.array([clean.get(k, old.get(k, 1.0)) for k in keys])
    dd, dp = d["conflicts"], d["duplicates"]
    groups, phyla = cult.group.to_numpy(), cult.phylum.to_numpy()
    d_dgdg = ((feat.lipid_class == "DGDG") & (feat.rt > 17.0)).to_numpy()
    mis = {(m, r) for m, r, v in zip(dd["mode"], dd.row, dd.verdict) if "MISANNOT" in str(v)} | {("POS", "728224")}
    dup = {(m, b) for m, a, b in zip(dp["mode"], dp.prim_row, dp.sec_row) if a != b}
    key = list(zip(feat["mode"], feat.row))
    d_mis = np.array([k in mis for k in key])
    d_dup = np.array([k in dup for k in key]) & ~d_mis & ~d["ether"]
    ms2c = (
        feat.row.map(ms2.joint_annotations("POS").set_index("feature_id").ms2_class)
        .fillna("")
        .where(feat["mode"] == "POS", "")
    )
    d_mgdg = ((feat.lipid_class == "MGDG") & ms2c.str.startswith("Phospholipid/PC")).to_numpy()
    drop = d_mis | d_dup | d_dgdg | d_mgdg
    counts = {
        "initial membrane lipids": len(feat),
        "misannotated": int(d_mis.sum()),
        "cross-adduct duplicates": int(d_dup.sum()),
        "DGDG after 17 min": int((d_dgdg & ~d_mis & ~d_dup).sum()),
        "MGDG with a PC head group": int((d_mgdg & ~d_mis & ~d_dup & ~d_dgdg).sum()),
        "lipids kept": int((~drop).sum()),
    }
    Xq, Y = (X0 * ratio[:, None])[~drop], (Y0 * ratio[:, None])[~drop]
    fk = feat[~drop].reset_index(drop=True)
    Xr = Xq.copy()
    odd = ((fk.lipid_class == "DGDG") & fk.name.astype(str).str.contains(r"15:0|17:0")).to_numpy()
    Xr[np.ix_(odd, np.isin(groups, ["Animalia", "Protists"]))] = 0.0
    return Xq, Xr, Y, counts, cult


def rec_holdouts(Xq, Xr, cult, designs, assignments=False):

    groups, phyla = cult.group.to_numpy(), cult.phylum.to_numpy()
    P = sorted(set(phyla))
    other = {
        "sample": None,
        "genus": cult.genus.to_numpy(),
        "fold": cult.fold.to_numpy(),
        "batch": ms2.units("POS").set_index("unit").batch.reindex(cult.unit).to_numpy(),
    }
    Xrn, sig = rec_norm(Xr), Xq.sum(0) > 0
    out, asg = [], []
    for design in designs:
        o = other[design]
        ng = og = npy = op = 0
        for j in np.nonzero(sig)[0]:
            keep = sig.copy()
            keep[j] = False
            if o is not None:
                keep &= o != o[j]
            if not (groups[keep] == groups[j]).any():
                continue
            w = rec_em(Xrn[:, keep], Xq[:, j])
            ng += 1
            pg = REC_GROUPS[int(np.argmax([w[groups[keep] == g].sum() for g in REC_GROUPS]))]
            pp = P[int(np.argmax([w[phyla[keep] == p].sum() for p in P]))]
            og += pg == groups[j]
            if (phyla[keep] == phyla[j]).any():
                npy += 1
                op += pp == phyla[j]
            asg.append(
                dict(
                    withheld=design,
                    unit=cult.unit.iloc[j] if hasattr(cult.unit, "iloc") else cult.unit[j],
                    phylum=phyla[j],
                    group=groups[j],
                    predicted_group=pg,
                    predicted_phylum=pp,
                    phylum_testable=bool((phyla[keep] == phyla[j]).any()),
                )
            )
        out.append(
            dict(
                withheld=design,
                n=ng,
                n_phylum=npy,
                correct_group=int(og),
                correct_phylum=int(op),
                group_pct=round(100 * og / ng, 2),
                phylum_pct=round(100 * op / npy, 2),
            )
        )
    return (pd.DataFrame(out), pd.DataFrame(asg)) if assignments else pd.DataFrame(out)


def rec_additions(Xq, Xr, Y, cult):
    """Each culture with signal added to each of the 12 soils at 5, 10, 20 and 40 % of the signal, its genus withheld from the
    references (cultures whose group keeps no reference are left out); expectation–maximisation with a uniform background column, before and after the
    addition. Recognised = the culture's group (phylum) has the largest rise; rise = change of its share in points.
    Averaged within phylum, then across phyla (phylum level: phyla that keep another genus)."""
    groups, phyla, genera = cult.group.to_numpy(), cult.phylum.to_numpy(), cult.genus.to_numpy()
    P = sorted(set(phyla))
    Xrn, Xqn, Yn, sig = rec_norm(Xr), rec_norm(Xq), rec_norm(Y), Xq.sum(0) > 0
    bg = np.ones(Xq.shape[0])
    rows = []
    for j in np.nonzero(sig)[0]:
        keep = sig & (genera != genera[j])
        if not (groups[keep] == groups[j]).any():
            continue
        canp = (phyla[keep] == phyla[j]).any()
        gi, pi = REC_GROUPS.index(groups[j]), P.index(phyla[j])
        gs = lambda w: np.array([w[groups[keep] == g].sum() for g in REC_GROUPS])
        ps = lambda w: np.array([w[phyla[keep] == p].sum() for p in P])
        for s in range(Y.shape[1]):
            w0 = rec_em(Xrn[:, keep], Yn[:, s], bg, 180)
            g0, p0 = gs(w0), ps(w0)
            for f in (0.05, 0.10, 0.20, 0.40):
                wf = rec_em(Xrn[:, keep], (1 - f) * Yn[:, s] + f * Xqn[:, j], bg, 180)
                dg, dpp = gs(wf) - g0, ps(wf) - p0
                rows.append(
                    dict(
                        unit=cult.unit[j],
                        phylum=phyla[j],
                        group=groups[j],
                        soil=s,
                        added_pct=int(round(100 * f)),
                        group_rec=int(np.argmax(dg) == gi),
                        phylum_rec=float(np.argmax(dpp) == pi) if canp else np.nan,
                        rise_group=100 * dg[gi],
                        rise_phylum=100 * dpp[pi] if canp else np.nan,
                    )
                )
    r = pd.DataFrame(rows)
    ph = (
        r.groupby(["phylum", "added_pct"])
        .agg(
            group=("group", "first"),
            units=("unit", "nunique"),
            tests=("unit", "size"),
            group_recognised_pct=("group_rec", lambda v: 100 * v.mean()),
            phylum_recognised_pct=("phylum_rec", lambda v: 100 * v.mean()),
            rise_group=("rise_group", "mean"),
            rise_phylum=("rise_phylum", "mean"),
        )
        .reset_index()
    )
    b = (
        ph.groupby("added_pct")
        .agg(
            phyla_group=("phylum", "size"),
            group_pct=("group_recognised_pct", "mean"),
            phyla_phylum=("phylum_recognised_pct", lambda v: int(v.notna().sum())),
            phylum_pct=("phylum_recognised_pct", "mean"),
            rise_points=("rise_group", "mean"),
            rise_phylum_points=("rise_phylum", "mean"),
        )
        .reset_index()
    )
    return b.round(3), ph.round(3)


def run_recognition(R):

    Xq, Xr, Y, counts, cult = rec_matrix()
    a, asg = rec_holdouts(Xq, Xr, cult, ["sample", "genus", "batch", "fold"], assignments=True)
    b, ph = rec_additions(Xq, Xr, Y, cult)
    R.table("rec7-holdouts", a)
    R.table("rec7-holdout-assignments", asg)
    for d in ("sample", "genus"):
        z = asg[(asg.withheld == d) & asg.phylum_testable]
        ac = z.assign(ok=z.predicted_phylum == z.phylum).groupby("phylum").ok.mean()
        R.number(
            "rec7-holdout-assignments",
            f"{d} withheld: phyla with every culture in its own phylum",
            int((ac == 1).sum()),
            f"of {len(ac)}",
        )
        R.number(
            "rec7-holdout-assignments",
            f"{d} withheld: lowest per-phylum accuracy (%)",
            round(100 * ac.min(), 1),
            ac.idxmin(),
        )
    R.table("rec7-additions", b)
    R.table("rec7-additions-by-phylum", ph)

    f7 = ms2.recognition_inputs()
    R.table("rec7-response-factors", f7["mrf"])
    nb = f7["nist_by_class"].copy()
    for c in ("T0_raw_w2x", "T1_classRF_w2x", "T2_13C_w2x", "T3_ether_w2x", "T4_chainDB_w2x"):
        nb[c] = nb[c].str.rstrip("%").astype(float)
    nist = nb.merge(
        f7["nist_sums"][
            ["polarity", "lipid_class", "consensus_sum_nmol_mL", "raw_sum_ratio", "rf_corrected_sum_ratio"]
        ],
        left_on=["polarity", "class"],
        right_on=["polarity", "lipid_class"],
        how="left",
    ).drop(columns="lipid_class")
    R.table("rec7-nist-check", nist)
    for pol, z in nist.groupby("polarity", sort=False):
        w = lambda c: round(float((z[c] * z.n).sum() / z.n.sum()), 1)
        R.number(
            "rec7-nist-check",
            f"{pol}: species within 2-fold of the certified value, raw / class factor / class factor with chain length and double bonds (%)",
            f"{w('T0_raw_w2x')} / {w('T1_classRF_w2x')} / {w('T4_chainDB_w2x')}",
            f"{int(z.n.sum())} species, {len(z)} classes",
        )
        ok = z.rf_corrected_sum_ratio.between(2 / 3, 1.5)
        R.number(
            "rec7-nist-check",
            f"{pol}: classes whose summed amount is within 1.5-fold after the class factor",
            int(ok.sum()),
            f"of {len(z)}; raw: {int(z.raw_sum_ratio.between(2 / 3, 1.5).sum())}",
        )
    R.table("rec7-lipids", pd.DataFrame(list(counts.items()), columns=["step", "lipids"]))
    for k, v in counts.items():
        R.number("rec7-lipids", k, v)
    R.number(
        "rec7-holdouts",
        "cultures with signal",
        int((Xq.sum(0) > 0).sum()),
        "of 123 (archaeal cultures keep the 6 ether lipids)",
    )
    for r in a.itertuples():
        R.number("rec7-holdouts", f"{r.withheld} withheld: correct group (%)", round(r.group_pct, 1), f"n = {r.n}")
        R.number(
            "rec7-holdouts",
            f"{r.withheld} withheld: correct phylum (%)",
            round(r.phylum_pct, 1),
            f"n = {r.n_phylum}",
        )
    for r in b.itertuples():
        R.number(
            "rec7-additions",
            f"{r.added_pct}% added: group recognised (%)",
            round(r.group_pct, 1),
            f"{r.phyla_group} phyla",
        )
        R.number(
            "rec7-additions",
            f"{r.added_pct}% added: phylum recognised (%)",
            round(r.phylum_pct, 1),
            f"{r.phyla_phylum} phyla",
        )
        R.number(
            "rec7-additions", f"{r.added_pct}% added: rise of the added group (points)", round(r.rise_points, 1)
        )


def benjamini_hochberg(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    q, prev = np.empty(len(p)), 1.0
    for i in range(len(p) - 1, -1, -1):
        prev = min(prev, p[order[i]] * len(p) / (i + 1))
        q[order[i]] = prev
    return q


CG_T1 = [
    "Blank / background (soil/blank < 3x)",
    "PEG / surfactant / salt cluster",
    "Iso / adduct of annotated lipid",
    "Poor / unfragmented MS2",
    "Plastic antioxidants (Irgafos/Irganox)",
]


def run_climgrass(R):

    d = ms2.climgrass()
    f = d["features"]
    f["bio"] = ~f.tier.str.startswith("T1")
    tot = f.groupby("polarity").mean_soil_area.transform("sum")
    btot = f[f.bio].groupby("polarity").mean_soil_area.sum()
    f["pct_total"] = 100 * f.mean_soil_area / tot
    f["pct_bio"] = np.where(f.bio, 100 * f.mean_soil_area / f.polarity.map(btot), np.nan)
    tiers = (
        f.groupby(["polarity", "tier", "subcategory", "pool"])
        .agg(n_features=("feature_id", "size"), pct_total=("pct_total", "sum"), pct_bio=("pct_bio", "sum"))
        .reset_index()
    )
    ref = d["reference_tiers"].merge(tiers, on=["polarity", "tier", "subcategory", "pool"])
    assert len(ref) == len(tiers) == len(d["reference_tiers"]) and (ref.n_features_x == ref.n_features_y).all()
    assert (ref.pct_total_signal - ref.pct_total).abs().max() < 1e-3 and (
        ref.pct_bio_signal - ref.pct_bio.fillna(0)
    ).abs().max() < 1e-3
    pools = (
        f[f.bio]
        .groupby(["polarity", "pool", "tier"])
        .agg(n_features=("feature_id", "size"), pct_bio=("pct_bio", "sum"))
        .reset_index()
    )
    ref = d["reference_pools"][d["reference_pools"].n_features > 0].merge(pools, on=["polarity", "pool", "tier"])
    assert (
        len(ref) == len(pools)
        and (ref.n_features_x == ref.n_features_y).all()
        and (ref.pct_of_bio - ref.pct_bio).abs().max() < 1e-3
    )
    tiers["pct_features"] = 100 * tiers.n_features / tiers.groupby("polarity").n_features.transform("sum")
    pools["pct_features_bio"] = 100 * pools.n_features / pools.groupby("polarity").n_features.transform("sum")
    R.table("cg-tiers", tiers)
    R.table("cg-pools", pools)
    R.table(
        "cg-features",
        f[["polarity", "feature_id", "mz", "rt", "mass_defect", "pct_total", "tier", "subcategory", "pool"]],
    )

    def wq(v, w, q):
        o = np.argsort(v)
        c = np.cumsum(w[o]) / w.sum()
        return float(v[o][np.searchsorted(c, q)])

    reg = []
    for (pol, pool), y in f[f.bio].groupby(["polarity", "pool"]):
        if len(y) < 20:
            continue
        w = y.mean_soil_area.to_numpy()
        reg.append(
            dict(
                polarity=pol,
                pool=pool,
                n_features=len(y),
                rt_lo=wq(y.rt.to_numpy(), w, 0.25),
                rt_hi=wq(y.rt.to_numpy(), w, 0.75),
                md_lo=wq(y.mass_defect.to_numpy(), w, 0.25),
                md_hi=wq(y.mass_defect.to_numpy(), w, 0.75),
            )
        )
    R.table("cg-pool-regions", pd.DataFrame(reg).round(3))
    for pol, x in tiers.groupby("polarity"):
        n = int(f[f.polarity == pol].shape[0])
        R.number("cg-tiers", f"{pol}: soil MS/MS features", n)
        R.number(
            "cg-tiers",
            f"{pol}: biological share of signal (%)",
            round(x[~x.tier.str.startswith("T1")].pct_total.sum(), 1),
        )
        for t, y in x.groupby("tier"):
            R.number(
                "cg-tiers",
                f"{pol}: {t} (% of signal)",
                round(y.pct_total.sum(), 1),
                f"{int(y.n_features.sum()):,} features",
            )
            R.number("cg-tiers", f"{pol}: {t} (% of features)", round(y.pct_features.sum(), 1))
        for sc in CG_T1:
            y = x[x.subcategory == sc]
            R.number(
                "cg-tiers",
                f"{pol}: {sc} (% of signal)",
                round(y.pct_total.sum(), 1),
                f"{int(y.n_features.sum()):,} features",
            )
    for (pol, pool), y in pools.groupby(["polarity", "pool"]):
        R.number(
            "cg-pools",
            f"{pol}: {pool} (% of biological signal)",
            round(y.pct_bio.sum(), 1),
            f"{int(y.n_features.sum()):,} features",
        )
        R.number("cg-pools", f"{pol}: {pool} (% of biological features)", round(y.pct_features_bio.sum(), 1))

    ps = d["per_soil"].assign(
        dr=lambda x: (x.drought == "drought").astype(int), fu=lambda x: (x.climate == "future").astype(int)
    )
    rows = []
    for (pol, pool), y in ps.groupby(["polarity", "pool"]):
        assert len(y) == 12
        r = dict(
            polarity=pol,
            pool=pool,
            n_features=int(pools[(pools.polarity == pol) & (pools.pool == pool)].n_features.sum()),
        )
        for k, fac, oth in (("drought", "dr", "fu"), ("future", "fu", "dr")):
            diff, p = ms2.stratified_perm(y.pct_of_bio, y[fac], y[oth])
            base = y[y[fac] == 0].pct_of_bio.mean()
            r.update(
                {
                    f"{k}_control_mean_pct": round(base, 3),
                    f"{k}_mean_pct": round(base + diff, 3),
                    f"{k}_change_pct": round(100 * diff / base, 2),
                    f"{k}_p": p,
                }
            )
        rows.append(r)
    tests = pd.DataFrame(rows)
    for k in ("drought", "future"):
        tests[f"{k}_q"] = tests.groupby("polarity")[f"{k}_p"].transform(lambda p: benjamini_hochberg(p.to_numpy()))
    ref = d["reference_tests"].merge(tests, on=["polarity", "pool"])
    assert (
        len(ref) == len(tests)
        and (ref.drought_p_x - ref.drought_p_y).abs().max() <= 0.0101
        and (ref.future_p_x - ref.future_p_y).abs().max() <= 0.0101
    )
    assert (ref.drought_pct_change - ref.drought_change_pct).abs().max() < 0.1
    R.table("cg-pool-tests", tests)
    # sensitivity of the pool tests: without soil 50 (negative mode; 0.178 g extracted against about 2 g) and per gram of soil
    sens = []
    for (pol, pool), y in ps.groupby(["polarity", "pool"]):
        z = y[y.soil_id != "50"]
        _, p50 = ms2.stratified_perm(z.pct_of_bio, z.dr, z.fu)
        da, pa = ms2.stratified_perm(y.raw_pool_area_per_g, y.dr, y.fu)
        b = y[y.dr == 0].raw_pool_area_per_g.mean()
        sens.append(
            dict(
                polarity=pol,
                pool=pool,
                soils_without_50=len(z),
                drought_p_without_50=p50,
                drought_change_per_g_pct=round(100 * da / b, 2),
                drought_p_per_g=pa,
            )
        )
    sens = pd.DataFrame(sens)
    R.table("cg-pool-tests-sensitivity", sens)
    for r in sens.itertuples():
        R.number(
            "cg-pool-tests-sensitivity",
            f"{r.polarity}: {r.pool}, drought change per g soil (%)",
            round(r.drought_change_per_g_pct, 1),
            f"P = {r.drought_p_per_g:.3f}",
        )
    for r in tests.itertuples():
        R.number(
            "cg-pool-tests",
            f"{r.polarity}: {r.pool}, drought change (%)",
            round(r.drought_change_pct, 1),
            f"P = {r.drought_p:.3f}, q = {r.drought_q:.3f}",
        )
        R.number(
            "cg-pool-tests",
            f"{r.polarity}: {r.pool}, future climate change (%)",
            round(r.future_change_pct, 1),
            f"P = {r.future_p:.3f}, q = {r.future_q:.3f}",
        )
    run_climgrass_classes(R, d)
    run_climgrass_community(R, d)


CG_NEG_CLASSES = {
    "PE",
    "PG",
    "PI",
    "PS",
    "PA",
    "CL",
    "BMP",
    "PG+BMP",
    "SQDG",
    "LPE",
    "LPG",
    "LPI",
    "LPS",
    "LPA",
    "FA",
}

CG_DESIGN_ORDER = ["19", "22", "36", "28", "44", "49", "35", "40", "52", "27", "43", "50"]
CG_DROUGHT, CG_FUTURE = {"28", "44", "49", "27", "43", "50"}, {"35", "40", "52", "27", "43", "50"}
CG_GROUPS = ["Bacteria", "Fungi", "Viridiplantae", "Consumers", "Archaea"]
CG_COMMUNITY_PANELS = [
    ("FB", "log"),
    ("Bacteria", "diff"),
    ("Fungi", "diff"),
    ("Viridiplantae", "diff"),
    ("Consumers", "diff"),
    ("pos Protists", "log"),
    ("neg Animalia", "log"),
    ("mean chain length", "diff"),
    ("saturated chains %", "diff"),
    ("double bonds per chain", "diff"),
]


def run_climgrass_community(R, d):

    bm = d["biomass_per_plot"]
    sel = bm[bm.regime.str.startswith("vi") & (bm.model == "Universal-Block Sparse-KL")].rename(
        columns={"soil": "sid"}
    )
    per = sel.set_index("sid")[CG_GROUPS + ["Unattributed"]].copy()
    per["FB"] = per.Fungi / per.Bacteria
    st = d["stress_soils"].assign(sid=lambda x: x.soil.str.extract(r"-(\d+)NEG")[0]).set_index("sid")
    per = per.join(st[["mean chain length", "saturated chains %", "double bonds per chain"]])
    fs = d["fauna_soils"].assign(sid=lambda x: x.soil.map(lambda i: CG_DESIGN_ORDER[int(i) - 1]))
    assert ((fs.sid.isin(CG_DROUGHT)) == fs.drought.astype(bool)).all() and (
        (fs.sid.isin(CG_FUTURE)) == fs.future.astype(bool)
    ).all()
    for m in ("pos Protists", "neg Animalia"):
        per[m] = fs[fs.measure == m].set_index("sid").pct
    per = per.reset_index()
    per["drought"], per["future"] = per.sid.isin(CG_DROUGHT).astype(int), per.sid.isin(CG_FUTURE).astype(int)
    assert len(per) == 12 and per.notna().all().all()

    ref = d["biomass_tests"]
    ref = ref[ref.regime.str.startswith("vi") & (ref.model == "Universal-Block Sparse-KL")]
    for sens, z in (("all", per), ("without_50", per[per.sid != "50"])):
        for g in CG_GROUPS + ["Unattributed"]:
            r = ref[(ref.sensitivity == sens) & (ref.group == g)].iloc[0]
            assert (
                abs(z[z.drought == 0][g].mean() - r.control_mean_pct) < 2e-3
                and abs(z[z.drought == 1][g].mean() - r.drought_mean_pct) < 2e-3
            )
    p11 = per[per.sid != "50"].reset_index(drop=True)
    rows = []
    for key, kind in CG_COMMUNITY_PANELS:
        v = p11[key].astype(float)
        z = np.log2(v) if kind == "log" else v
        out = dict(
            measure=key,
            scale=kind,
            n_plots=len(p11),
            control_mean=v[p11.drought == 0].mean(),
            drought_mean=v[p11.drought == 1].mean(),
        )
        for k, fac, oth in (("drought", "drought", "future"), ("future", "future", "drought")):
            diff, p = ms2.stratified_perm(z, p11[fac], p11[oth])
            base = v[p11[fac] == 0].mean()
            out[f"{k}_change_pct"] = 100 * (2**diff - 1) if kind == "log" else 100 * diff / base
            out[f"{k}_p"] = p
        rows.append(out)
    tests = pd.DataFrame(rows)

    b = ref[(ref.sensitivity == "without_50") & (ref.group == "Bacteria")].iloc[0]
    assert abs(tests.set_index("measure").loc["Bacteria", "drought_p"] - b.drought_p) < 0.0101

    rob = []
    for (reg, mod), z in bm[bm.soil != "50"].groupby(["regime", "model"]):
        z = z.assign(dr=z.soil.isin(CG_DROUGHT).astype(int), fu=z.soil.isin(CG_FUTURE).astype(int))
        diff, p = ms2.stratified_perm(z.Bacteria, z.dr, z.fu)
        rob.append(
            dict(
                regime=reg,
                model=mod,
                bacteria_control_pct=z[z.dr == 0].Bacteria.mean(),
                bacteria_drought_change_pct=100 * diff / z[z.dr == 0].Bacteria.mean(),
                drought_p=p,
            )
        )
    rob = pd.DataFrame(rob)
    R.table("cg-community-per-plot", per.round(5))
    R.table("cg-community-tests", tests.round(5))
    R.table("cg-community-robustness", rob.round(4))
    R.table("cg-plfa-markers", d["plfa_markers"])
    t = tests.set_index("measure")
    for key, name in (
        ("Bacteria", "bacterial share of biomass"),
        ("FB", "fungi:bacteria"),
        ("Fungi", "fungal share of biomass"),
        ("Viridiplantae", "plant-root share of biomass"),
        ("Consumers", "animal and protist share of biomass"),
        ("pos Protists", "protist marker lipids"),
        ("neg Animalia", "animal marker lipids"),
        ("mean chain length", "mean chain length"),
        ("saturated chains %", "saturated chains"),
        ("double bonds per chain", "double bonds per chain"),
    ):
        R.number(
            "cg-community-tests",
            f"{name}: drought change (%), 11 plots",
            round(t.loc[key, "drought_change_pct"], 1),
            f"P = {t.loc[key, 'drought_p']:.3f}",
        )
    R.number(
        "cg-community-tests",
        "bacterial share of biomass, control (%)",
        round(t.loc["Bacteria", "control_mean"], 1),
    )
    R.number(
        "cg-community-robustness",
        "bacterial drought change, range over 6 estimators x 6 normalisations (%)",
        f"{rob.bacteria_drought_change_pct.min():.0f} to {rob.bacteria_drought_change_pct.max():.0f}",
        f"P {rob.drought_p.min():.3f} to {rob.drought_p.max():.3f}",
    )

    tg = d["tg_family"].assign(sid=lambda x: x.soil.str.extract(r"-(\d+)POS")[0])
    tg["drought"], tg["future"] = (
        tg.sid.isin(CG_DROUGHT | {"48"}).astype(int),
        tg.sid.isin(CG_FUTURE | {"48"}).astype(int),
    )
    assert len(tg) == 12 and tg.groupby(["drought", "future"]).size().eq(3).all()
    rows = []
    for key in ("tg_16_1_family", "tg_other"):
        v = tg[key].astype(float)
        out = dict(
            measure=key,
            scale="log",
            n_plots=len(tg),
            control_mean=v[tg.drought == 0].mean(),
            drought_mean=v[tg.drought == 1].mean(),
        )
        for k, fac, oth in (("drought", "drought", "future"), ("future", "future", "drought")):
            diff, p = ms2.stratified_perm(np.log2(v), tg[fac], tg[oth])
            out[f"{k}_change_pct"], out[f"{k}_p"] = 100 * (2**diff - 1), p
        rows.append(out)
    tgt = pd.DataFrame(rows)
    nn = d["network_numbers"].set_index(["item_id", "key"]).value
    assert (
        abs(tgt.set_index("measure").drought_p["tg_16_1_family"] - float(nn["tg-family", "C46-50 DB1-3 p"])) < 1e-9
    )
    R.table("cg-tg-family-per-plot", tg)
    R.table("cg-tg-family-tests", tgt.round(5))
    R.table("cg-network-numbers", d["network_numbers"])
    R.table("cg-tg-network-nodes", d["tg_nodes"])
    R.table("cg-tg-network-edges", d["tg_edges"])

    import networkx as nx

    nodes, edges = d["tg_nodes"].copy(), d["tg_edges"].copy()
    nodes["feature_id"] = nodes.feature_id.astype(str)
    big = nodes.component.value_counts().index[0]
    keep = set(nodes.loc[nodes.component == big, "feature_id"])
    g = nx.Graph()
    g.add_nodes_from(sorted(keep))
    for r in edges.itertuples():
        a, b = str(r.source), str(r.target)
        if a in keep and b in keep:
            g.add_edge(a, b, weight=float(r.modified_cosine))
    pos = nx.spring_layout(g, seed=7, iterations=300, k=1.6 / np.sqrt(len(g)), weight="weight")
    lay = nodes[nodes.feature_id.isin(keep)].assign(
        x=lambda z: z.feature_id.map(lambda f: pos[f][0]), y=lambda z: z.feature_id.map(lambda f: pos[f][1])
    )
    R.table(
        "cg-tg-network-layout",
        lay[["feature_id", "name", "soil_pct", "log2", "p", "top_chain", "x", "y"]].round(5),
    )
    R.table(
        "cg-tg-network-layout-edges",
        pd.DataFrame([dict(source=a, target=b, modified_cosine=w["weight"]) for a, b, w in g.edges(data=True)]),
    )
    R.table("cg-estimator-benchmark", d["estimator_benchmark"])
    R.table("cg-core-families", d["core_families"])
    R.table("cg-soil-atlas-families", d["soil_atlas_families"])
    t2 = tgt.set_index("measure")
    for key, name in (("tg_16_1_family", "TG rich in 16:1 (C46-50, 1-3 double bonds)"), ("tg_other", "other TG")):
        R.number(
            "cg-tg-family-tests",
            f"{name}: control and drought (% of soil signal)",
            f"{t2.control_mean[key]:.2f} and {t2.drought_mean[key]:.2f}",
            f"drought change {t2.drought_change_pct[key]:+.0f} %, P = {t2.drought_p[key]:.3f} (12 plots)",
        )
    for (item, key), name in (
        (("ng-soil", "attributions agree %"), "soil-atlas chain pairs agree (%)"),
        (("ng-soil", "baseline agree % (shuffled within class)"), "chain pairs agree by chance (%)"),
        (("fl-links", "linked soil families"), "soil families linked to atlas families"),
        (
            ("fl-links", "linked soil families with decoy scores (chance)"),
            "soil families linked by chance (decoys)",
        ),
        (("cn-network", "families"), "soil molecular families (core network)"),
        (("an-network", "families (>= 2 nodes)"), "atlas molecular families"),
        (("an-network", "shared families"), "atlas families shared by groups"),
        (("an-network", "phylum-specific families"), "atlas families specific to one phylum"),
        (("an-network", "group-specific families"), "atlas families specific to one group"),
        (("tg-network", "TG 16:1x3 best atlas cosine"), "TG(16:1/16:1/16:1): best cosine to any atlas culture"),
        (
            ("tg-network", "cos 0.7: largest component"),
            "TG network: molecules in the largest component (cosine >= 0.7)",
        ),
        (("tg-network", "main chain 16:1 log2"), "TG with 16:1 as main chain: drought log2 change"),
        (("tg-network", "main chain 16:1 p"), "TG with 16:1 as main chain: drought P"),
        (("cn-network", "families with p < 0.05"), "soil molecular families with drought P < 0.05"),
        (("cn-network", "% of core signal in families"), "core soil signal in molecular families (%)"),
        (("fl-signal", "linked families: % of soil signal"), "soil signal in atlas-linked families (%)"),
        (
            ("fl-signal", "group-specific soil families: % of soil signal"),
            "soil signal in group-specific families (%)",
        ),
    ):
        R.number("cg-network-numbers", name, nn[item, key])
    pm = d["plfa_markers"].set_index("marker")
    for mk in ("i15:0, a15:0", "10Me18:0", "cy19:0", "16:1ω7", "18:1ω7", "18:2ω6,9"):
        R.number(
            "cg-plfa-markers",
            f"{mk}: % of atlas signal from the assumed group",
            round(pm.loc[mk, "atlas_share_assumed"], 1),
            f"soil drought change {100 * (2 ** pm.loc[mk, 'chain_drought_effect'] - 1):+.0f} %, P = {pm.loc[mk, 'chain_drought_p']:.3f}"
            if pd.notna(pm.loc[mk, "chain_drought_effect"])
            else "",
        )


def run_climgrass_classes(R, d):

    cp, st = d["class_per_soil"].copy(), d["reference_class_tests"]
    cp["dr"], cp["fu"] = (cp.drought == "drought").astype(int), (cp.climate == "future").astype(int)
    rows = []
    for (pol, c), y in cp.groupby(["polarity", "lipid_class"]):
        assert len(y) == 12
        r = dict(polarity=pol, lipid_class=c)
        for k, fac, oth in (("drought", "dr", "fu"), ("future", "fu", "dr")):
            diff, p = ms2.stratified_perm(y.pct_of_bio, y[fac], y[oth])
            base = y[y[fac] == 0].pct_of_bio.mean()
            r.update(
                {
                    f"{k}_control_mean_pct": base,
                    f"{k}_mean_pct": base + diff,
                    f"{k}_log2fc": np.log2((base + diff) / base) if base > 0 and base + diff > 0 else np.nan,
                    f"{k}_change_pct": 100 * diff / base if base > 0 else np.nan,
                    f"{k}_p": p,
                }
            )
        z = y[y.soil_id != "50"]
        r["drought_p_without_50"] = ms2.stratified_perm(z.pct_of_bio, z.dr, z.fu)[1]
        da, pa = ms2.stratified_perm(y.raw_class_area_per_g, y.dr, y.fu)
        r["drought_change_per_g_pct"], r["drought_p_per_g"] = (
            100 * da / y[y.dr == 0].raw_class_area_per_g.mean(),
            pa,
        )
        rows.append(r)
    allt = pd.DataFrame(rows)
    chk = allt.merge(st, on=["polarity", "lipid_class"])
    assert (
        len(chk) == len(st)
        and (chk.drought_p_x - chk.drought_p_y).abs().max() <= 0.0101
        and (chk.drought_p_per_g - chk.abs_drought_p).abs().max() <= 0.0101
    )
    n = st.set_index(["polarity", "lipid_class"]).n_features
    allt["n_features"] = [int(n.get((a, b), 0)) for a, b in zip(allt.polarity, allt.lipid_class)]
    pick = []
    for c, y in allt[allt.n_features >= 3].groupby("lipid_class"):
        want = "NEG" if c in CG_NEG_CLASSES else "POS"
        pick.append(y[y.polarity == want].iloc[0] if (y.polarity == want).any() else y.iloc[0])
    t = pd.DataFrame(pick).reset_index(drop=True)
    t["mode_rule"] = np.where(
        t.polarity == np.where(t.lipid_class.isin(CG_NEG_CLASSES), "NEG", "POS"), "preferred", "only mode measured"
    )
    for k in ("drought", "future"):
        t[f"{k}_q"] = benjamini_hochberg(t[f"{k}_p"].to_numpy())
    t["drought_q_without_50"] = benjamini_hochberg(t.drought_p_without_50.to_numpy())
    t["drought_q_per_g"] = benjamini_hochberg(t.drought_p_per_g.to_numpy())
    R.table("cg-class-tests", t.round(5))
    R.table("cg-class-per-soil", d["class_per_soil"])
    R.number(
        "cg-class-tests",
        "lipid classes tested (one mode each)",
        len(t),
        f"{int((t.polarity == 'NEG').sum())} negative, {int((t.polarity == 'POS').sum())} positive mode",
    )
    R.number(
        "cg-class-tests",
        "classes changing with drought, q < 0.05",
        int((t.drought_q < 0.05).sum()),
        ", ".join(t[t.drought_q < 0.05].lipid_class),
    )
    R.number("cg-class-tests", "classes changing with future climate, q < 0.05", int((t.future_q < 0.05).sum()))
    for r in t.itertuples():
        R.number(
            "cg-class-tests",
            f"{r.lipid_class} ({r.polarity}): drought change of share (%)",
            round(r.drought_change_pct, 1),
            f"P = {r.drought_p:.3f}, q = {r.drought_q:.3f}",
        )
        R.number(
            "cg-class-tests",
            f"{r.lipid_class} ({r.polarity}): drought change per g soil (%)",
            round(r.drought_change_per_g_pct, 1),
            f"q = {r.drought_q_per_g:.3f}",
        )
        R.number(
            "cg-class-tests",
            f"{r.lipid_class} ({r.polarity}): drought q without soil 50",
            round(r.drought_q_without_50, 3),
        )


def joint_quality_set(mode):
    """Quality set of Fig 2a in either mode: tier C2 rows, contaminant rows out, present in >= 2 units of >= 2 batches;
    returns the phylum bit mask of each row and the phylum bits."""
    m, pbit = joint_masks(mode)
    excl = set(ms2.sheet(f"joint_exclude_{mode.lower()}").feature_id.astype(str))
    t = ms2.joint_tiers(mode).set_index("feature_id")
    c2 = set(t.index[t.tier_C2 == 1]) - excl
    nb = m.bm.map(lambda v: bin(v).count("1"))
    F = sorted(f for f in c2 if f in m.index and m.n_units[f] >= 2 and nb[f] >= 2)
    return m.pm.loc[F], pbit


def joint_clade_counts(mode):
    """Rows of the quality set present in every phylum of a clade (shared) and in no phylum outside it (exclusive)."""
    pm, pbit = joint_quality_set(mode)
    v = pm.to_numpy()
    rows = []
    for c in ms2.sheet("clades").itertuples():
        mem = [x.strip() for x in c.members.split(";")]
        mask = sum(pbit[p] for p in mem)
        shared = (v & mask) == mask
        rows.append(
            {
                "mode": mode,
                "clade": c.clade,
                "group": c.group,
                "members": c.members,
                "n_phyla": len(mem),
                "shared": int(shared.sum()),
                "exclusive": int((shared & ((v & ~mask) == 0)).sum()),
                "quality_set": len(v),
            }
        )
    return pd.DataFrame(rows)


def joint_tier_fractions():
    """Annotation tier of the enriched features (clean atlas of each mode, contaminant rows out) per phylum, both modes;
    tiers of the annotation layer of data/joint (positive mode with the checked ArchLips overlay)."""
    out = []
    for mode in ms2.MODES:
        ann = ms2.joint_annotations(mode).set_index("feature_id")
        if mode == "POS":
            ov = ms2.sheet("joint_archlips_overlay_pos").astype({"feature_id": str})
            ov = ov[ov["apply"].astype(str) == "1"].set_index("feature_id")
            ann.loc[ov.index, "tier"] = ov.tier.values
        ex = set(ms2.sheet(f"joint_exclude_{mode.lower()}").feature_id.astype(str))
        atl = ms2.sheet(f"joint_atlas_{mode.lower()}").astype({"feature_id": str})
        atl = atl[~atl.feature_id.isin(ex)]
        tier = atl.feature_id.map(ann.tier).fillna("Unidentified")
        tier = tier.where(tier.isin(["Gold", "Silver", "Bronze"]), "Unidentified")
        c = pd.crosstab(atl.phylum, tier).reindex(index=ms2.phylum_order(), columns=TIERS, fill_value=0)
        out.append(c.assign(mode=mode, n=c.sum(axis=1)).rename_axis("phylum").reset_index())
    return pd.concat(out, ignore_index=True)


def joint_unit_ordination(mode):
    """PCoA of unit Bray-Curtis on the per-mg substrate of Figs 4-5 (log10(x + 1) of per-mg values), with silhouettes for
    organism group and acquisition batch; and the Mantel test of phylum centroids against SSU distance within each batch
    holding >= 3 phyla (exact for < 8 phyla)."""
    X, _, lab = joint_permg(mode)
    u = ms2.units(mode)
    q = u[u.per_mg_analyses == "yes"].set_index("unit").sort_index()
    Z = np.log10(X / np.median(X[X > 0]) + 1)
    d = squareform(pdist(Z, "braycurtis"))
    coords, explained = ms2.pcoa(pd.DataFrame(d, index=q.index, columns=q.index))
    coords = coords.join(q[["phylum", "group", "batch"]]).rename_axis("unit").reset_index().assign(mode=mode)
    sil = {k: float(silhouette_score(d, q[k], metric="precomputed")) for k in ("group", "batch")}
    rows = []
    for b, idx in q.reset_index().groupby("batch").groups.items():
        sub = q.iloc[list(idx)]
        phyla = sorted(sub.phylum.unique())
        if len(phyla) < 3:
            continue
        C = np.vstack([Z[list(idx)][sub.phylum.to_numpy() == p].mean(0) for p in phyla])
        D = squareform(pdist(C, "braycurtis"))
        r, p = ms2.mantel(D, fp_ssu(phyla, mode), permutations=PERMUTATIONS)
        rows.append(
            {
                "mode": mode,
                "batch": "batch " + b.split("_")[0],
                "n_phyla": len(phyla),
                "n_units": len(sub),
                "mantel_r": r,
                "p": p,
            }
        )
    return coords, explained, sil, pd.DataFrame(rows)


def run_supplement_joint(R):

    neg, nq = joint_sharing("NEG")
    pos = (
        R.tables["share-heatmap-pos"]
        if hasattr(R, "tables") and "share-heatmap-pos" in getattr(R, "tables", {})
        else joint_sharing("POS")[0]
    )
    R.table("sup-sharing-neg", neg)
    R.number("sup-sharing-neg", "quality set features, negative mode", nq)
    R.number(
        "sup-sharing-neg",
        "median % of the smaller phylum, negative mode",
        round(100 * neg.frac_of_smaller.median(), 1),
    )
    both = pos.merge(neg, on=["phylum_1", "phylum_2"], suffixes=("_pos", "_neg"), validate="one_to_one")
    R.number(
        "sup-sharing-neg",
        "Spearman of pair sharing, positive vs negative mode",
        round(both.frac_of_smaller_pos.corr(both.frac_of_smaller_neg, method="spearman"), 2),
    )
    cl = pd.concat([joint_clade_counts(m) for m in ms2.MODES], ignore_index=True)
    R.table("sup-clades", cl)
    for r in cl.itertuples():
        R.number(
            "sup-clades",
            f"{r.mode}: {r.clade} exclusive features",
            r.exclusive,
            f"shared by all members: {r.shared}",
        )
    tf = R.table("sup-annotation-tiers", joint_tier_fractions())
    for mode in ms2.MODES:
        t = tf[tf["mode"] == mode]
        R.number(
            "sup-annotation-tiers",
            f"{mode}: enriched features annotated to a class (%)",
            round(100 * t[["Gold", "Silver", "Bronze"]].sum().sum() / t.n.sum(), 1),
            f"of {int(t.n.sum())}",
        )
    coords, wb = [], []
    for mode in ms2.MODES:
        c, ex, sil, w = joint_unit_ordination(mode)
        coords.append(c.assign(axis1_pct=round(ex[0], 1), axis2_pct=round(ex[1], 1)))
        wb.append(w)
        R.number("sup-ordination", f"{mode}: silhouette by organism group", round(sil["group"], 3))
        R.number("sup-ordination", f"{mode}: silhouette by batch", round(sil["batch"], 3))
    R.table("sup-ordination", pd.concat(coords, ignore_index=True))
    wb = R.table("sup-within-batch-mantel", pd.concat(wb, ignore_index=True))
    for mode in ms2.MODES:
        w = wb[wb["mode"] == mode]
        R.number(
            "sup-within-batch-mantel",
            f"{mode}: Mantel r within batches",
            f"{w.mantel_r.min():.2f} to {w.mantel_r.max():.2f}",
            f"{int((w.p < 0.05).sum())} of {len(w)} batches P < 0.05",
        )

    parts = []
    for mode in ms2.MODES:
        excl = set(ms2.sheet(f"joint_exclude_{mode.lower()}").feature_id.astype(str))
        a = ms2.sheet(f"joint_atlas_{mode.lower()}").astype({"feature_id": str})
        a = a[~a.feature_id.isin(excl)]
        an = ms2.joint_annotations(mode).set_index("feature_id")
        a = a.assign(
            mode=mode,
            annotation=a.feature_id.map(an["name"]),
            lipid_class=a.feature_id.map(an.lipid_class),
            annotation_tier=a.feature_id.map(an.tier).fillna("Unidentified"),
        )
        parts.append(
            a[
                [
                    "mode",
                    "feature_id",
                    "mz",
                    "rt",
                    "phylum",
                    "group",
                    "method",
                    "indval",
                    "indval_batches",
                    "log2fc",
                    "detection_rate",
                    "neighbourhood_exclusive",
                    "annotation",
                    "lipid_class",
                    "annotation_tier",
                ]
            ]
        )
    atlas = pd.concat(parts, ignore_index=True)
    R.table("data-atlas", atlas)

    rows = chem_annotated_enriched()
    tot = atlas.groupby(["mode", "phylum"]).size()
    comp = []
    for mode in ms2.MODES:
        z = rows[rows["mode"] == mode]
        n_ann = z.groupby("phylum").size()
        cnt = z.groupby(["phylum", "group_row"]).size()
        for p_ in ms2.phylum_order():
            for k in list(CHEM_GROUPS) + ["Other"]:
                comp.append(
                    dict(
                        mode=mode,
                        phylum=p_,
                        group=ms2.phylum_group()[p_],
                        enriched=int(tot.get((mode, p_), 0)),
                        annotated=int(n_ann.get(p_, 0)),
                        lipid_group=k,
                        n=int(cnt.get((p_, k), 0)),
                    )
                )
    comp = pd.DataFrame(comp)
    comp["pct_of_annotated"] = (100 * comp.n / comp.annotated.where(comp.annotated > 0)).round(2)
    R.table("sup-class-composition", comp)
    for mode in ms2.MODES:
        z = comp[(comp["mode"] == mode)].drop_duplicates("phylum")
        R.number(
            "sup-class-composition",
            f"{mode}: annotated enriched features",
            int(z.annotated.sum()),
            f"of {int(z.enriched.sum())}",
        )
    inv = pd.concat([ms2.units(m) for m in ms2.MODES], ignore_index=True)
    inv = inv[
        [
            "mode",
            "unit",
            "group",
            "phylum",
            "genus_label_in_metadata",
            "species",
            "batch",
            "method",
            "n_injections",
            "dry_mass_mg",
        ]
    ].rename(columns={"genus_label_in_metadata": "genus"})
    R.table("ref-unit-inventory", inv)
    R.number(
        "ref-unit-inventory",
        "analysis units, positive / negative",
        f"{(inv['mode'] == 'POS').sum()} / {(inv['mode'] == 'NEG').sum()}",
    )

    for mode, z in atlas.groupby("mode", sort=False):
        R.number("data-atlas", f"{mode}: phylum-enriched features", len(z), f"{z.phylum.nunique()} phyla")
        R.number(
            "data-atlas",
            f"{mode}: annotated (Gold, Silver or Bronze, %)",
            round(100 * z.annotation_tier.isin(["Gold", "Silver", "Bronze"]).mean(), 1),
        )


SECTIONS = [
    run_reference,
    run_sharing,
    run_lipid_chemistry,
    run_evolution,
    run_patterns,
    run_recognition,
    run_climgrass,
    run_supplement_joint,
]

ROOT = Path(__file__).resolve().parent.parent
EXPECTED = ROOT / "config" / "expected_numbers.csv"


def write_table_s5_chemistry(path):

    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    keep_str = {"row", "pair", "chain"}

    def chem(k):
        d = ms2.sheet("chem_" + k)
        return d.astype({c: str for c in d.columns if c in keep_str})

    GL = {}
    SINGLE = "Arthropoda Chlorophyta Evosea Mollusca Nematoda Thermoproteota".split()
    yes = lambda s: s.map({0: "no", 1: "yes"})
    c = chem("coverage")
    c["single_batch"] = [int(p in SINGLE) for p in c.phylum]
    A = pd.DataFrame(
        {
            "Phylum": c.phylum,
            "Group": c.group.replace(GL),
            "Cultures": c.units,
            "One batch": yes(c.single_batch),
            "Membrane features detected": c.membrane_rows,
            "Features with chain pair": c.rows_with_pair,
            "Species (class and pair)": c.species,
            "Chains": c.chains,
            "Chains without bacterial-type lipids": c.chains_without_prey_type,
            "Signal with chain pair, % of all lipids": c.pct_all_signal,
            "Signal with chain pair, % of membrane lipids": c.pct_membrane_signal,
            "Enriched features (negative mode)": c.biomarkers,
            "Enriched features with chain pair": c.biomarkers_with_pair,
        }
    )
    p = chem("chain_profiles")
    p = p[p.fill == "own"]
    p["carbons"] = p.chain.str.split(":").str[0].astype(int)
    p["double"] = p.chain.str.split(":").str[1].astype(int)
    B = p.pivot_table(
        index=["phylum", "group", "prey_type", "chain", "carbons", "double"],
        columns="weight",
        values="pct",
        fill_value=0,
    ).reset_index()
    B = B[(B.signal >= 0.1) | (B["count"] >= 0.1)]
    B["o"] = B.phylum.map({q: i for i, q in enumerate(c.phylum)})
    cons = B.group.isin(["Protists", "Animalia"])
    B = B[cons | (B.prey_type == "with")].sort_values(["o", "prey_type", "signal"], ascending=[True, False, False])
    inc = B.prey_type.map({"with": "included", "without": "excluded"}).where(
        B.group.isin(["Protists", "Animalia"]), "not applicable"
    )
    B = pd.DataFrame(
        {
            "Phylum": B.phylum,
            "Group": B.group.replace(GL),
            "Bacterial-type lipids": inc,
            "Chain": B.chain,
            "Carbons": B.carbons,
            "Double bonds": B.double,
            "% of chain signal": B.signal,
            "% of chains counted": B["count"],
        }
    )
    i = chem("chain_indices")
    i = i[i.fill == "own"]
    cons = i.group.isin(["Protists", "Animalia"])
    i = i[cons | (i.prey_type == "with")].copy()
    i["o"] = i.phylum.map({q: k for k, q in enumerate(c.phylum)})
    i = i.sort_values(["o", "weight", "prey_type"], ascending=[True, False, False])
    I = pd.DataFrame(
        {
            "Phylum": i.phylum,
            "Group": i.group.replace(GL),
            "Weighted by": i.weight,
            "Bacterial-type lipids": i.prey_type.map({"with": "included", "without": "excluded"}).where(
                i.group.isin(["Protists", "Animalia"]), "not applicable"
            ),
            "Top chain": i.top_chain,
            "Top chain, %": i.top_pct,
            "Saturated, %": i.saturated,
            "Odd-numbered, %": i.odd,
            "Three or more double bonds, %": i.three_or_more_db,
        }
    )
    k = chem("class_chains")
    k["o"] = k.phylum.map({q: j for j, q in enumerate(c.phylum)})
    k = k.sort_values(["lipid_class", "o", "pct"], ascending=[True, True, False])
    C = pd.DataFrame(
        {
            "Lipid class": k.lipid_class,
            "Phylum": k.phylum,
            "Group": k.group.replace(GL),
            "Cultures": k.units,
            "Chains counted": k.chains,
            "Chain": k.chain,
            "% of chain signal in class": k.pct,
        }
    )
    u = chem("lyso_units")
    u = u[u.chain_weights.notna() & ~u.phylum.isin(["Methanobacteriota", "Thermoproteota"])]
    y = []
    for m in u.itertuples():
        h = dict(b.split("=") for b in m.chain_weights.split(";"))
        y += [
            (m.lipid_class, m.phylum, m.unit, m.row, n, m.per_mg * float(b) / sum(map(float, h.values())))
            for n, b in h.items()
        ]
    y = pd.DataFrame(y, columns=["cls", "phylum", "unit", "row", "chain", "v"])
    y["f"] = y.v / y.groupby(["cls", "unit"]).v.transform("sum")
    nc = y.groupby(["cls", "phylum"]).agg(units=("unit", "nunique"), rows=("row", "nunique"))
    y = (
        (100 * y.groupby(["cls", "phylum", "chain"]).f.sum() / nc.units)
        .rename("pct")
        .reset_index()
        .join(nc, on=["cls", "phylum"])
    )
    y = y[(y.rows >= 3) & (y.pct >= 1)]
    y["o"] = y.phylum.map({q_: j for j, q_ in enumerate(c.phylum)})
    y = y.sort_values(["cls", "o", "pct"], ascending=[True, True, False])
    L = pd.DataFrame(
        {
            "Lipid class": y.cls,
            "Phylum": y.phylum,
            "Group": y.phylum.map(dict(zip(c.phylum, c.group))).replace(GL),
            "Cultures": y.units,
            "Features": y.rows,
            "Chain": y.chain,
            "% of chain signal in class": y.pct,
        }
    )
    t = chem("typical_tests")
    t = t[~t.set.str.contains("beside")]
    D = pd.DataFrame(
        {
            "Chains": t.set.str.replace(">=", "≥").str.replace(" db", " double bonds"),
            "Bacterial-type lipids of protists and animals": t.prey_type.map(
                {"with": "included", "without": "excluded"}
            ),
            "Phyla expected high": t.expected.str.replace(";", ", "),
            "Their ranks among 13 phyla": t.ranks.str.replace(";", ", "),
            "Mean of expected phyla, %": t.mean_expected,
            "Mean of other phyla, %": t.mean_other,
            "Highest other phylum, %": t.highest_other,
            "p (exact Mann-Whitney)": t.p,
            "q (Benjamini-Hochberg)": t.q,
        }
    )
    s = chem("bacterial_type_split")
    G = dict(zip(c.phylum, c.group))
    E = pd.DataFrame(
        {
            "Phylum": s.phylum,
            "Group": s.phylum.map(G).replace(GL),
            "Culture": s.unit.str.replace(r"NEG$", "", regex=True),
            "Pairs with 17:1 or 19:1, %": s.c17_c19_monoene,
            "Pairs with 15:0, 17:0 or 19:0, %": s.odd_saturated,
            "Pairs with one of each, %": s.both,
            "All bacterial-type, %": s.c17_c19_monoene + s.odd_saturated + s.both,
        }
    )
    E = E[E.Group != "Archaea"]
    x = chem("shared_examples").sort_values(["rank", "g", "signal_share"], ascending=[True, True, False])
    F = pd.DataFrame(
        {
            "Rank": x["rank"].where(x.rule == "selected by R9", None),
            "Feature": x.row,
            "Lipid": x.lipid,
            "m/z": x.mz,
            "Retention time (min)": x.rt,
            "Group": x.g.replace(GL),
            "Cultures with chain pair": x.units,
            "Chain pair": x.pair.str.replace("_", "/"),
            "% of group's signal": x.signal_share,
            "Mean % over cultures": x.mean_share,
            "Feature signal of the group (per mg)": x.group_signal,
        }
    )
    q = chem("sphingoid_rows")
    q = q[q.resolved == 1].drop_duplicates(["set", "phylum", "kind", "base", "acyl"])
    q["n"] = q.base.str.extract(r"(\d+):").astype(int)
    q["cat"] = pd.cut(q.n, [0, 16, 17, 19], labels=["C14-C16", "C17", "C18-C19"]).astype(str)
    z = (
        q[q.set == "target"]
        .groupby(["phylum", "cat"])
        .size()
        .unstack(fill_value=0)
        .reindex(c.phylum)
        .fillna(0)
        .astype(int)
    )
    dm = {
        d: q[q.set == d].groupby("phylum").size().reindex(c.phylum).fillna(0).astype(int)
        for d in ("decoy+0.03", "decoy-0.03")
    }
    S = pd.DataFrame(
        {
            "Phylum": c.phylum,
            "Group": c.group.replace(GL),
            "C14-C16 bases": z["C14-C16"].values,
            "C17 bases": z["C17"].values,
            "C18-C19 bases": z["C18-C19"].values,
            "All species": z.sum(axis=1).values,
            "Decoy species, ions +0.03 Da": dm["decoy+0.03"].values,
            "Decoy species, ions -0.03 Da": dm["decoy-0.03"].values,
        }
    )
    v = q[q.set == "target"].copy()
    v["o"] = v.phylum.map({a: j for j, a in enumerate(c.phylum)})
    v = v.sort_values(["o", "kind", "n", "base", "acyl"])
    V = pd.DataFrame(
        {
            "Phylum": v.phylum,
            "Class": v.kind,
            "Sphingoid base": v.base,
            "N-acyl chain": v.acyl,
            "Spectra": v.scans_with_base,
            "Annotation tier of class": v.tier,
        }
    )
    a = chem("archaeal_rows")
    a = a[a.level == "confirmed"]
    H = pd.DataFrame(
        {
            "Phylum": a.phylum,
            "Feature": a.row,
            "m/z": a.mz,
            "Retention time (min)": a.rt,
            "Lipid": a["name"],
            "Injections confirmed": a.confirmed,
            "Cultures confirmed": a.units_confirmed,
        }
    )
    SH = [
        ("a Coverage", A, "Cultures, features and signal with a readable chain pair per phylum", "coverage.csv"),
        (
            "b Chains by phylum",
            B,
            "Chains of membrane lipids per phylum; chains of 0.1 % or more",
            "chain_profiles.csv",
        ),
        (
            "c Indices",
            I,
            "Saturated, odd-numbered and polyunsaturated chains per phylum, weighted by signal and by count",
            "chain_indices.csv",
        ),
        (
            "d Chains by class",
            C,
            "Chains per lipid class and phylum; cells with at least six chains, chains of 1 % or more; bacterial-type lipids of protists and animals excluded",
            "class_chains.csv",
        ),
        (
            "e Lyso lipids",
            L,
            "Chains of lyso lipids per class and phylum; cells with at least three features, chains of 1 % or more",
            "lyso_units.csv",
        ),
        ("f Typical chains", D, "Chains expected to be high in given phyla, 13 phyla", "typical_tests.csv"),
        (
            "g Bacterial-type lipids",
            E,
            "Share of membrane lipid signal in bacterial-type lipids per culture",
            "bacterial_type_split.csv",
        ),
        (
            "h Shared features",
            F,
            "Features whose main chain pair differs between organism groups: the ten highest-ranked, and PG 34:1",
            "shared_examples.csv",
        ),
        ("i Sphingoid bases", S, "Sphingolipid species by length of the sphingoid base", "sphingoid_rows.csv"),
        ("j Sphingolipid species", V, "Sphingolipid species with a resolved base", "sphingoid_rows.csv"),
        (
            "k Archaeols",
            H,
            "Archaeol features confirmed by diagnostic ions in at least two injections",
            "archaeal_rows.csv",
        ),
    ]
    w = Workbook()
    r = w.active
    r.title = "README"
    r.append(["Supplementary Table S5. Lipid chemistry of phyla"])
    r.append([])
    r.append(["Sheet", "Content"])
    [r.append([n, d]) for n, _, d, f in SH]
    r.append([])
    for m in (
        "Joint-aligned feature table. Chain pairs: negative mode, 124 cultures with dry mass. Sphingoid bases and archaeols: positive mode, 161 cultures.",
        "Chains are assigned by mass: 13:0, 15:0, 17:0 and 19:0 may be straight or branched; 17:1 and 19:1 may carry a double bond or a cyclopropane ring.",
        "Bacterial-type lipid: at least one 15:0, 17:0, 17:1, 19:0 or 19:1 chain and no chain of 18 or more carbons with two or more double bonds.",
        "Archaeal phyla have no acyl chain profile, because their membrane lipids are ethers.",
    ):
        r.append([m])
    r["A1"].font = Font(bold=True, size=13)
    [setattr(x_, "font", Font(bold=True)) for x_ in r[3]]
    r.column_dimensions["A"].width = 26
    r.column_dimensions["B"].width = 110
    for n, d, t_, _ in SH:
        h = w.create_sheet(n)
        h.append([t_])
        h["A1"].font = Font(bold=True)
        h.append(list(d.columns))
        for row in d.itertuples(index=False):
            h.append(
                [
                    None
                    if pd.isna(x_)
                    else round(float(x_), 4 if "m/z" == cn or cn[:2] in ("p ", "q ") else 2)
                    if isinstance(x_, float)
                    else x_.item()
                    if hasattr(x_, "item")
                    else x_
                    for cn, x_ in zip(d.columns, row)
                ]
            )
        for j, cn in enumerate(d.columns, 1):
            e = h.cell(2, j)
            e.font = Font(bold=True)
            e.fill = PatternFill("solid", fgColor="E8EDF2")
            e.alignment = Alignment(wrap_text=True, vertical="top")
            h.column_dimensions[get_column_letter(j)].width = min(
                max(12, d[cn].astype(str).str.len().max() + 2), 46
            )
        h.freeze_panes = "A3"
    w.save(path)
    return {n: len(d) for n, d, _, _ in SH}


TABLES = [
    ("ref-unit-inventory", "Reference analysis units"),
    ("share-heatmap-pos", "Lipid sharing between phyla, positive mode"),
    ("sup-sharing-neg", "Lipid sharing between phyla, negative mode"),
    ("sup-clades", "Features exclusive to clades"),
    ("sup-annotation-tiers", "Annotation tiers of the phylum-enriched features"),
    ("fp5-removal", "Phylum structure and classification after removal of enriched features"),
    ("fp5-removal-random", "Removal of random feature sets"),
    ("rec7-holdouts", "Identification of withheld reference cultures"),
    ("rec7-holdout-assignments", "Assignment of each withheld culture"),
    ("pub6-reach", "Public recurrence by organism group"),
    ("pub6-own-type", "Matches to the organism group's own sample type"),
    ("pub6-class", "Public sample types by lipid class"),
    ("rec7-additions", "Recognition of reference lipids added to soils"),
    ("rec7-additions-by-phylum", "Recognition by phylum"),
    ("rec7-response-factors", "Molar response factors per lipid class and adduct"),
    ("rec7-nist-check", "Class response factors on NIST SRM 1950 plasma"),
    ("chem-diagnostic-ion-rules", "MS/MS diagnostic-ion rules for lipid-class assignment"),
    ("cg-tiers", "Soil MS/MS signal budget"),
    ("cg-pools", "Lipid pools of the soil signal"),
    ("cg-pool-tests", "Drought and climate tests of the pools"),
    ("cg-class-tests", "Drought and climate tests of the lipid classes"),
    ("cg-class-per-soil", "Lipid classes per soil"),
    ("cg-community-per-plot", "Lipid biomass by organism group per plot"),
    ("cg-community-tests", "Drought and climate tests per plot"),
    ("cg-community-robustness", "Bacterial drought change under each estimator and normalisation"),
    ("cg-estimator-benchmark", "Biomass estimators on known mixtures"),
    ("cg-plfa-markers", "Specificity of classic PLFA markers"),
    ("cg-tg-family-tests", "TG family rich in 16:1"),
    ("cg-core-families", "Molecular families of the soil lipidome"),
    ("cg-soil-atlas-families", "Soil families linked to the culture atlas"),
    ("data-atlas", "Phylum-enriched features of the reference atlas, both modes"),
]

REGIME_LABEL = {
    "i_standard_response": "Internal standard and response factors",
    "ii_response": "Response factors only",
    "iii_mode_scaled": "Each mode scaled per soil",
    "iv_alternative_SM_PC": "Alternative SM/PC rule",
    "v_molar_response": "Cleaned molar response factors",
    "vi_molar_mode_scaled": "Cleaned factors, each mode scaled per soil",
}
MODEL_LABEL = {
    "Verified-Row least squares": "Verified rows, least squares",
    "Verified-Row Sparse-KL": "Verified rows, sparse KL",
    "Exact-Species least squares": "Species blocks, least squares",
    "Exact-Species Sparse-KL": "Species blocks, sparse KL",
    "Universal-Block least squares": "Universal blocks, least squares",
    "Universal-Block Sparse-KL": "Universal blocks, sparse KL",
}
TIER_LABEL = {
    "T0_Annotated": "Annotated",
    "T1_Artifact_Redundant": "Removed",
    "T2_HighConf_NewClass": "New class, diagnostic ions",
    "T3_ClassLevel_DiagMS2": "Class-level MS/MS",
    "T4_Unresolved_DarkMatter": "Unresolved",
}
TABLE_VIEW = {
    "pub6-reach": dict(
        cols=[
            ("kingdom", "Organism group"),
            ("n", "Enriched features"),
            ("public", "In public data (%)"),
            ("environmental", "In environmental samples (%)"),
            ("true_soil", "In bulk soil (%)"),
        ]
    ),
    "cg-tiers": dict(
        cols=[
            ("polarity", "Mode"),
            ("tier", "Level"),
            ("subcategory", "Category"),
            ("pool", "Pool"),
            ("n_features", "Features"),
            ("pct_total", "Share of all soil signal (%)"),
            ("pct_bio", "Share of biological signal (%)"),
        ],
        values={"tier": TIER_LABEL},
    ),
    "cg-pools": dict(
        cols=[
            ("polarity", "Mode"),
            ("pool", "Pool"),
            ("n_features", "Features"),
            ("pct_bio", "Share of biological signal (%)"),
        ]
    ),
    "cg-class-per-soil": dict(
        cols=[
            ("polarity", "Mode"),
            ("lipid_class", "Lipid class"),
            ("soil_id", "Plot"),
            ("climate", "Climate"),
            ("drought", "Drought"),
            ("weight_g", "Soil extracted (g)"),
            ("pct_of_bio", "Share of biological signal (%)"),
            ("raw_class_area_per_g", "Class signal per g soil"),
        ]
    ),
    "cg-community-per-plot": dict(
        cols=[
            ("sid", "Plot"),
            ("drought", "Drought"),
            ("future", "Future climate"),
            ("Bacteria", "Bacteria (% of biomass)"),
            ("Fungi", "Fungi (% of biomass)"),
            ("Viridiplantae", "Plant roots (% of biomass)"),
            ("Consumers", "Animals and protists (% of biomass)"),
            ("Archaea", "Archaea (% of biomass)"),
            ("Unattributed", "Not assigned (%)"),
            ("FB", "Fungi : bacteria"),
            ("pos Protists", "Protist lipids (% of soil signal)"),
            ("neg Animalia", "Animal lipids (% of soil signal)"),
            ("mean chain length", "Mean chain length"),
            ("saturated chains %", "Saturated chains (%)"),
            ("double bonds per chain", "Double bonds per chain"),
        ]
    ),
    "cg-community-tests": dict(
        values={
            "measure": {
                "FB": "Fungi : bacteria",
                "Viridiplantae": "Plant roots",
                "Consumers": "Animals and protists",
                "pos Protists": "Protist lipids",
                "neg Animalia": "Animal lipids",
            }
        }
    ),
    "cg-community-robustness": dict(
        cols=[
            ("regime", "Normalisation"),
            ("model", "Estimator"),
            ("bacteria_control_pct", "Bacteria, control (% of biomass)"),
            ("bacteria_drought_change_pct", "Change with drought (%)"),
            ("drought_p", "P"),
        ],
        values={"regime": REGIME_LABEL, "model": MODEL_LABEL},
    ),
    "cg-estimator-benchmark": dict(
        cols=[
            ("test", "Test"),
            ("background", "Background"),
            ("model", "Estimator"),
            ("biomass TV5", "Biomass error (TV)"),
            ("lipid TV5", "Lipid signal error (TV)"),
            ("all accuracy %", "Phylum withheld: correct group (%)"),
            ("Fungi accuracy %", "Phylum withheld: fungi correct (%)"),
        ],
        values={"model": MODEL_LABEL, "test": {"Mixtures": "Known mixtures", "LOPO": "Phylum withheld"}},
    ),
    "cg-plfa-markers": dict(
        cols=[
            ("marker", "Marker"),
            ("assumed", "Assumed source"),
            ("atlas_share_assumed", "Share in assumed source, cultures (%)"),
            ("main_other_sources", "Main other sources"),
            ("soil_pct", "Share of soil fatty acids (%)"),
        ]
    ),
    "cg-tg-family-tests": dict(
        values={
            "measure": {"tg_16_1_family": "TG rich in 16:1 (C46-50, 1-3 double bonds)", "tg_other": "Other TG"}
        }
    ),
    "cg-core-families": dict(
        cols=[
            ("family", "Family"),
            ("nodes", "Molecules"),
            ("annotated", "Annotated"),
            ("dominant_class", "Main class"),
            ("classes", "Classes"),
            ("soil_pct", "Share of soil signal (%)"),
            ("log2", "Drought change (log2)"),
            ("p", "P"),
            ("q", "q"),
            ("mz_range", "m/z range"),
            ("rt_range", "Retention time (min)"),
        ]
    ),
    "cg-soil-atlas-families": dict(
        cols=[
            ("family", "Family"),
            ("compounds", "Molecules"),
            ("linking_compounds", "Molecules on atlas families"),
            ("atlas_families", "Atlas families"),
            ("dominant_class", "Main class"),
            ("soil_pct", "Share of soil signal (%)"),
            ("category", "Specificity"),
            ("top_group", "Leading organism group"),
            ("top_group_share", "Share of leading group"),
            ("top_phylum", "Leading phylum"),
            ("drought_effect", "Drought change (log2)"),
            ("drought_p", "P"),
            ("drought_q", "q"),
        ]
    ),
}


def table_view(item, t):
    if item == "cg-community-robustness":
        t = t.sort_values(["regime", "model"], key=lambda s: s.str.lower())
    """The table as shown in the supplement: chosen columns with plain headings and plain value labels."""
    v = TABLE_VIEW.get(item, {})
    t = t.copy()
    for c, m in v.get("values", {}).items():
        t[c] = t[c].map(lambda x: m.get(x, x))
    t = t.replace({"__PHB__": "PHB"}).replace(r"__PHB__", "PHB", regex=True)
    if "cols" in v:
        t = t[[c for c, _ in v["cols"]]].rename(columns=dict(v["cols"]))
    else:
        t.columns = [str(c).replace("_", " ")[:1].upper() + str(c).replace("_", " ")[1:] for c in t.columns]
    return t


def write_supplementary_tables(R, path):

    import re
    from openpyxl import Workbook
    from openpyxl.styles import Font

    im = (
        pd.read_csv(ROOT / "config" / "item_map.csv", dtype=str, keep_default_na=False)
        .set_index("item_id")
        .number
    )
    where = {}
    for item, title in TABLES:
        m = re.search(r"(Table|Data file) (S\d+)([a-z]?)", im.get(item, ""))
        assert m, f"{item}: no table number in item_map.csv"
        where.setdefault((m.group(1), m.group(2)), []).append((m.group(3), item, title))
    w = Workbook()
    w.remove(w.active)
    readme = w.create_sheet("README")
    readme.append(["Sheet", "Content"])
    readme.append(["Table S5", "Lipid chemistry of phyla: separate workbook (Table_S5_lipid_chemistry.xlsx)"])
    key = lambda k: (k[0] != "Table", int(k[1][1:]))
    for kind, num in sorted(where, key=key):
        name = f"{'Table' if kind == 'Table' else 'Data file'} {num}"
        ws = w.create_sheet(name)
        r = 1
        for part, item, title in sorted(where[(kind, num)]):
            ws.cell(r, 1, f"{name}{part}. {title}").font = Font(bold=True)
            r += 1
            t = table_view(item, R.tables[item])
            for c, col in enumerate(t.columns, 1):
                ws.cell(r, c, str(col)).font = Font(bold=True)
            for row in t.itertuples(index=False):
                r += 1
                for c, v in enumerate(row, 1):
                    ws.cell(
                        r,
                        c,
                        None if (isinstance(v, float) and v != v) else (v.item() if hasattr(v, "item") else v),
                    )
            r += 3
            readme.append([name, f"{name}{part}. {title}"])
    w.save(path)
    return path


def compare(numbers):
    """Numbers that differ from expected_numbers.csv (added, removed or changed)."""
    new = numbers.set_index(["item_id", "key"]).value.astype(str)
    old = pd.read_csv(EXPECTED, dtype=str).set_index(["item_id", "key"]).value
    both = pd.DataFrame({"expected": old, "now": new})
    return both[both.expected.fillna("") != both.now.fillna("")]


if __name__ == "__main__":
    import argparse
    import sys
    import time

    ap = argparse.ArgumentParser(description="Reproduce lipid atlas analyses")
    ap.add_argument("--check", action="store_true", help="fail if any number differs from expected_numbers.csv")

    ap.add_argument("--out", default=str(ROOT / "outputs" / "results.xlsx"))
    args = ap.parse_args()
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    bad_data = ms2.verify_data()
    if bad_data:
        sys.exit(f"data files changed without updating data/SHA256SUMS: {bad_data}")
    R = ms2.Results()
    for run in SECTIONS:
        t = time.time()
        run(R)
        print(f"{run.__name__:15s} {time.time() - t:6.1f} s", flush=True)
    commit = "1.0"
    R.write(args.out, stamp=commit)
    print(
        "Table S5 (lipid chemistry):",
        write_table_s5_chemistry(Path(args.out).with_name("Table_S5_lipid_chemistry.xlsx")),
    )
    print(
        "Supplementary tables:",
        write_supplementary_tables(R, Path(args.out).with_name("supplementary_tables.xlsx")),
    )
    numbers = pd.DataFrame(R.numbers)[["item_id", "key", "value"]]
    print(f"{len(R.tables)} tables, {len(R.numbers)} numbers -> {args.out} (code {commit})")
    if args.check:
        changed = compare(numbers)
        print(f"{len(changed)} numbers differ from {EXPECTED.name}")
        if len(changed):
            print(changed.to_string())
            if args.check:
                sys.exit(1)
