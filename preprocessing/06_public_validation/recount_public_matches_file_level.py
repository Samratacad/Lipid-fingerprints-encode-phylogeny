#!/usr/bin/env python3
"""Recount fastMASST 'soil' matches at FILE level and report environment and sample types.

The August summary (build_pan_redu_strict.py) marks a match as soil when
`dataset in soil_datasets or usi_file in soil_files`, so any match in a dataset
holding at least one listed file counts, whichever file it hit.
This script keeps only matches on files listed in the soil/environmental metadata.
With --panredu it also maps every matched file to its ReDU SampleType (as panredu_v3.py does).
It changes no existing file and writes only to --out.
"""
import argparse, gzip, re
from collections import Counter, defaultdict
from pathlib import Path
import pandas as pd

CATEGORY = {'animal': 'Animal/Clinical', 'plant': 'Plant', 'bacteria': 'Bacterial', 'culture_bacterial': 'Bacterial',
            'fungi': 'Fungal', 'culture_fungal': 'Fungal', 'algae': 'Algae', 'microalgae': 'Algae',
            'environmental': 'Environmental', 'food': 'Food/Beverage', 'beverage': 'Food/Beverage',
            'culture_multiplespecies': 'Mixed culture', 'built_environment': 'Built environment',
            'reference material': 'Reference material'}
EXT = re.compile(r"\.(mzml|mzxml|raw|cdf|d|wiff|mgf|mzdata)$", re.I)

def norm(name):
    return EXT.sub("", str(name).replace("\\", "/").split("/")[-1]).lower()

def env_class(sub, material):
    text = f"{sub} {material}".lower()
    if re.search(r"blank|qc|standard", text): return "blank_or_QC"
    if re.search(r"sediment|mud", text): return "sediment"
    if re.search(r"soil|rhizosphere|compost|peat|humus|litter", text): return "soil"
    if re.search(r"sea|saline|marine|ocean", text): return "marine_water"
    if re.search(r"water|lake|river|fresh|sewage", text): return "other_water"
    if re.search(r"particulate|dissolved", text): return "organic_matter"
    if re.search(r"culture", text): return "culture"
    if re.search(r"missing|not specified|nan", text) or not text.strip(): return "unspecified"
    return "other"

def pct(frame, key, cols):
    t = frame.groupby(key).agg(n=("feature_id", "size"), **{c: (c, lambda x: round(100 * (x > 0).mean(), 1)) for c in cols})
    return t.sort_values("n", ascending=False)

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--per-feature", required=True, type=Path)
    p.add_argument("--metadata", required=True, type=Path, help="redu_soil_environmental_metadata.tsv")
    p.add_argument("--features", type=Path, help="tables/public_match_features_pos.csv from this folder")
    p.add_argument("--panredu", type=Path, help="optional panredu_slim.tsv.gz on LiSC")
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    meta = pd.read_csv(a.metadata, sep="\t", low_memory=False, dtype=str)
    ds_col = "dataset_id" if "dataset_id" in meta else "ATTRIBUTE_DatasetAccession"
    for col in ("SampleTypeSub1", "ENVOEnvironmentMaterial"):
        if col not in meta: meta[col] = "missing value"
    meta["env"] = [env_class(s, m) for s, m in zip(meta.SampleTypeSub1, meta.ENVOEnvironmentMaterial)]
    file_env = {(d, norm(f)): e for d, f, e in zip(meta[ds_col], meta.filename, meta.env)}
    listed = set(meta[ds_col])
    meta.groupby([ds_col, "SampleTypeSub1", "ENVOEnvironmentMaterial", "env"], dropna=False).size().rename("n_files") \
        .reset_index().sort_values("n_files", ascending=False).to_csv(a.out / "datasets_by_environment.csv", index=False)
    meta.env.value_counts().rename("n_files").to_csv(a.out / "environment_files.csv")
    print(f"{len(listed)} datasets, {len(file_env)} files:", dict(Counter(meta.env)), flush=True)

    k_full, k_base = {}, {}
    if a.panredu:
        m = pd.read_csv(a.panredu, sep="\t", dtype=str)
        m["cat"] = m.SampleType.map(CATEGORY)
        k_full = dict(zip(m.file_usi, m.cat))
        g = m.groupby(["dataset", m.basename.map(norm)]).cat.agg(lambda s: s.iloc[0] if s.nunique(dropna=False) == 1 else None)
        k_base = {k: v for k, v in g.items() if isinstance(v, str)}
        del m, g
        print("panredu files", len(k_full), flush=True)

    rows = []
    files = sorted(a.per_feature.glob("*_matches.tsv.gz"))
    for i, path in enumerate(files):
        fid = path.name[: -len("_matches.tsv.gz")]
        n = n_ds_rows = n_file_rows = 0
        ds_any, ds_file, envs, uris = set(), set(), set(), set()
        with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as h:
            head = h.readline().rstrip("\n").split("\t"); iu, id_ = head.index("USI"), head.index("Dataset")
            for line in h:
                c = line.rstrip("\n").split("\t")
                if len(c) <= max(iu, id_): continue
                n += 1; ds = c[id_]; usi = c[iu]
                if k_full: uris.add(usi.rsplit(":scan:", 1)[0])
                if ds not in listed: continue
                n_ds_rows += 1; ds_any.add(ds)
                bits = usi.split(":"); e = file_env.get((ds, norm(bits[2] if len(bits) > 2 else "")))
                if e is not None:
                    n_file_rows += 1; ds_file.add(ds); envs.add((ds, e))
        row = dict(feature_id=fid, n_matches=n, rows_dataset_level=n_ds_rows, rows_file_level=n_file_rows,
                   datasets_dataset_level=len(ds_any), datasets_file_level=len(ds_file))
        for e in ("soil", "sediment", "marine_water", "other_water", "organic_matter", "culture", "other", "unspecified", "blank_or_QC"):
            row["env_" + e] = len({d for d, x in envs if x == e})
        cats = Counter()
        for u in uris:
            c = k_full.get(u)
            if c is None:
                b = u.split(":")
                c = k_base.get((b[1], norm(b[2]))) if len(b) > 2 else None
            if c: cats[c] += 1
        for c in sorted(set(CATEGORY.values())):
            row["type_" + c] = cats.get(c, 0)
        rows.append(row)
        if (i + 1) % 500 == 0: print(i + 1, "of", len(files), flush=True)

    f = pd.DataFrame(rows); f.to_csv(a.out / "feature_file_level.csv.gz", index=False)
    env_cols = [c for c in f if c.startswith("env_")]; type_cols = [c for c in f if c.startswith("type_")]
    cols = ["n_matches", "rows_dataset_level", "rows_file_level"] + env_cols + (type_cols if k_full else [])
    summary = dict(features=len(f), any_public=int((f.n_matches > 0).sum()), dataset_level=int((f.rows_dataset_level > 0).sum()),
                   file_level=int((f.rows_file_level > 0).sum()), true_soil=int((f.env_soil > 0).sum()), sediment=int((f.env_sediment > 0).sum()))
    print(summary, "| August values to reproduce: any_public 3978, dataset_level 2287", flush=True)
    pd.Series(summary).to_csv(a.out / "summary.csv", header=False)
    if a.features:
        an = pd.read_csv(a.features, low_memory=False)
        an = an[["feature_id", "phylum", "kingdom", "lipid_group", "annotation_tier", "flag_strict"]]
        d = f.merge(an, on="feature_id", how="inner"); print("joined", len(d), flush=True)
        for name, frame in (("all", d), ("no_contaminant_like", d[~d.flag_strict])):
            pct(frame, "kingdom", cols).to_csv(a.out / f"by_group_{name}.csv")
            pct(frame, "phylum", cols).to_csv(a.out / f"by_phylum_{name}.csv")
            pct(frame[frame.annotation_tier == "Gold"], "lipid_group", cols).to_csv(a.out / f"by_class_gold_{name}.csv")
    print("RECOUNT_DONE", flush=True)

if __name__ == "__main__":
    main()
