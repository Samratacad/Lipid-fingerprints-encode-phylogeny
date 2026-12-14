#!/usr/bin/env python3
"""T11 tables for each recounted set: habitat reach by overall, organism group, phylum and lipid class, and
own-sample-type preference, each with all features and without contaminant-like features (flag_strict).

Usage:
  python analyse_sets.py OUT_DIR SET=RECOUNT_DIR:FEATURES_CSV [SET=...] [--union NAME=SET1+SET2]

RECOUNT_DIR holds feature_file_level.csv.gz and feature_dataset_file_level.csv.gz from recount_set.py.
A union set takes each feature once, from the first listed set that has it.

Habitat classes (per public metadata row, from SampleTypeSub1 and ENVO material), changed from T10 as T11 asks:
  marine_biota   marine_cyanobacteria_insitu (MSV000083729) and marine_invertebrates_insitu (MSV000091465),
                 no longer counted as seawater
  wastewater     water_waste (ST001357), no longer counted as other water
Everything else is as in ../scripts/analyse_recount.py. True soil = bulk soil or soil DOM.
"""
import sys
from pathlib import Path
import pandas as pd
from scipy.stats import fisher_exact

HAB = ["bulk_soil", "soil_extract_DOM", "soil_culture", "plant_litter", "sediment", "seawater", "marine_biota",
       "other_water", "wastewater"]
COLS = ["any_public", "dataset_level", "env_file", "bulk_soil", "soil_extract_DOM", "true_soil", "soil_culture",
        "plant_litter", "sediment", "seawater", "marine_biota", "seawater_incl_biota", "other_water", "wastewater"]
OWN = {"Viridiplantae": "Plant", "Bacteria": "Bacterial", "Fungi": "Fungal", "Animalia": "Animal/Clinical"}

def habitat(s, m):
    s, m = s.lower(), m.lower()
    if s in ("marine_cyanobacteria_insitu", "marine_invertebrates_insitu"): return "marine_biota"
    if s == "water_waste": return "wastewater"
    if "litter" in m or s.startswith("plant"): return "plant_litter"
    if "culture" in s: return "soil_culture" if "soil" in m else "culture"
    if "dissolvedorganicmatter_soil" in s: return "soil_extract_DOM"
    if "soil" in m or "rhizosphere" in m or "soil" in s: return "bulk_soil"
    if "sediment" in s or "sediment" in m or "mud" in m: return "sediment"
    if any(k in s + m for k in ("sea", "saline", "marine", "ocean")): return "seawater"
    if any(k in s + m for k in ("water", "lake", "river", "fresh", "sewage")): return "other_water"
    return "other_or_unspecified"

def load(recount_dir, features_csv, name):
    r = Path(recount_dir)
    f = pd.read_csv(r / "feature_file_level.csv.gz")
    fd = pd.read_csv(r / "feature_dataset_file_level.csv.gz", dtype=str, keep_default_na=False)
    an = pd.read_csv(features_csv, low_memory=False)
    d = f.merge(an, on="feature_id", how="inner")
    if len(d) != len(f) or len(d) != len(an):
        print(f"WARNING {name}: recount {len(f)} features, table {len(an)}, joined {len(d)}")
    fd["habitat"] = [habitat(s, m) for s, m in zip(fd.SampleTypeSub1, fd.ENVO)]
    fd = fd[fd.feature_id.isin(d.feature_id)]
    return d, fd

def add_flags(d, fd):
    hab = fd.groupby(["feature_id", "habitat"]).size().unstack(fill_value=0).gt(0).reindex(columns=HAB, fill_value=False)
    d = d.merge(hab, left_on="feature_id", right_index=True, how="left")
    d[HAB] = d[HAB].astype("boolean").fillna(False).astype(bool)
    d["any_public"] = d.n_matches > 0
    d["dataset_level"] = d.rows_dataset_level > 0
    d["env_file"] = d.rows_file_level > 0
    d["true_soil"] = d.bulk_soil | d.soil_extract_DOM
    d["seawater_incl_biota"] = d.seawater | d.marine_biota
    d["soil_label"] = d.env_soil > 0
    d["flag_strict"] = d.flag_strict.astype("boolean")
    return d

def table(x, key=None):
    if key is None:
        t = pd.DataFrame([x[COLS].mean().mul(100).round(1)]); t.insert(0, "n", len(x)); return t
    t = x.groupby(key)[COLS].mean().mul(100).round(1); t.insert(0, "n", x.groupby(key).size())
    return t.sort_values("n", ascending=False).reset_index()

def own_group(x):
    tc = [c for c in x if c.startswith("type_")]
    typed = x[(x[tc] > 0).any(axis=1)]
    rows = []
    for g, st in OWN.items():
        col = "type_" + st
        for base, lab in ((typed, "of_typed_matched"), (x, "of_searched")):
            o, r = base[base.kingdom == g], base[base.kingdom != g]
            if len(o) == 0 or len(r) == 0: continue
            A, C = int((o[col] > 0).sum()), int((r[col] > 0).sum())
            OR, p = fisher_exact([[A, len(o) - A], [C, len(r) - C]])
            rows.append(dict(group=g, sample_type=st, denominator=lab, n_own=len(o), own_pct=round(100 * A / len(o), 1),
                             others_pct=round(100 * C / len(r), 1), odds_ratio=round(OR, 2), p=f"{p:.1e}",
                             note="Animal/Clinical is mostly clinical and animal tissue, not soil fauna" if g == "Animalia" else ""))
    return pd.DataFrame(rows)

def write_set(out, name, d):
    o = out / name; o.mkdir(parents=True, exist_ok=True)
    has_flag = d.flag_strict.notna().all()
    views = [("all", d)] + ([("no_contaminant_like", d[~d.flag_strict.astype(bool)])] if has_flag else [])
    overall = []
    for v, x in views:
        t = table(x); t.insert(0, "view", v); overall.append(t)
        table(x, "kingdom").to_csv(o / f"by_group_{v}.csv", index=False)
        table(x, "phylum").to_csv(o / f"by_phylum_{v}.csv", index=False)
        table(x, "lipid_group").to_csv(o / f"by_class_alltiers_{v}.csv", index=False)
        table(x[x.annotation_tier == "Gold"], "lipid_group").to_csv(o / f"by_class_gold_{v}.csv", index=False)
        own_group(x).to_csv(o / f"own_group_{v}.csv", index=False)
    pd.concat(overall).to_csv(o / "overall.csv", index=False)
    d[["feature_id", "set", "mode", "kingdom", "phylum", "lipid_group", "annotation_tier", "flag_strict"] + COLS + ["soil_label"]] \
        .to_csv(o / "feature_habitats.csv.gz", index=False)
    if not has_flag:
        (o / "NOTE.txt").write_text("Contaminant flags missing for this set (POS mass list not yet available); only 'all' tables written.\n")
    return pd.concat(overall).assign(set=name)

def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    args = sys.argv[2:]; unions = []
    if "--union" in args:
        i = args.index("--union"); unions = args[i + 1:]; args = args[:i]
    sets = {}
    for spec in args:
        name, rest = spec.split("=", 1); rd, fc = rest.split(":", 1)
        d, fd = load(rd, fc, name); sets[name] = (add_flags(d, fd), fd)
    for spec in unions:
        name, parts = spec.split("="); parts = parts.split("+")
        ds, fds, seen = [], [], set()
        for p in parts:
            d, fd = sets[p]; d = d[~d.feature_id.isin(seen)]; seen |= set(d.feature_id)
            ds.append(d); fds.append(fd[fd.feature_id.isin(d.feature_id)])
        u = pd.concat(ds, ignore_index=True).assign(set=name)
        sets[name] = (u, pd.concat(fds, ignore_index=True))
    allov = []
    for name, (d, fd) in sets.items():
        allov.append(write_set(out, name, d))
        hb = fd.groupby(["habitat", "dataset", "SampleTypeSub1", "ENVO"]).feature_id.nunique().rename("features").reset_index()
        hb.sort_values(["habitat", "features"], ascending=[True, False]).to_csv(out / name / "habitat_by_dataset.csv", index=False)
        print(name, len(d), "any", int(d.any_public.sum()), "dataset", int(d.dataset_level.sum()), "file", int(d.env_file.sum()),
              "soil_label", int(d.soil_label.sum()), "true_soil", int(d.true_soil.sum()),
              "clean n", int((~d.flag_strict.astype(bool)).sum()) if d.flag_strict.notna().all() else "n/a")
    ov = pd.concat(allov); ov.insert(0, "set", ov.pop("set")); ov.to_csv(out / "overall_all_sets.csv", index=False)
    if "pos_indval" in sets:
        d = sets["pos_indval"][0]
        got = (int(d.any_public.sum()), int(d.dataset_level.sum()), int(d.env_file.sum()), int(d.soil_label.sum()),
               int((~d.flag_strict.astype(bool)).sum()))
        want = (3978, 2287, 1407, 997, 4736)
        print("T10 reproduction", "OK" if got == want else f"FAILED {got} != {want}")
        if got != want: raise SystemExit(1)

if __name__ == "__main__":
    main()
