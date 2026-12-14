#!/usr/bin/env python3
"""File-level recount of one fastMASST result set (T11). Generalises ../scripts/recount_public_matches_file_level.py
and ../scripts/per_dataset.py to any set and ionisation mode, in one pass over the per_feature files.

Matching rules are unchanged from T10: a match counts at dataset level when its dataset is one of the listed
(soil/environmental) datasets, and at file level only when its file is a listed metadata file; every matched file is
also mapped to its ReDU SampleType category via panredu_slim. Habitat classes are assigned later by analyse_sets.py.

Writes to --out: feature_file_level.csv.gz (one row per feature, same columns as T10), feature_dataset_file_level.csv.gz
(feature x dataset x metadata row) and summary.csv. Changes no existing file.
"""
import argparse, gzip, re
from collections import Counter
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

def env_class(sub, material):  # T10 classes, kept so the T10 counts reproduce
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

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--set-name", required=True)
    p.add_argument("--mode", required=True, choices=["POS", "NEG"])
    p.add_argument("--per-feature", required=True, type=Path)
    p.add_argument("--metadata", required=True, type=Path, help="redu_soil_environmental_metadata.tsv")
    p.add_argument("--panredu", required=True, type=Path, help="panredu_slim.tsv.gz")
    p.add_argument("--ids", type=Path, help="optional file with one feature_id per line; others are skipped")
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    meta = pd.read_csv(a.metadata, sep="\t", low_memory=False, dtype=str)
    ds_col = "dataset_id" if "dataset_id" in meta else "ATTRIBUTE_DatasetAccession"
    for col in ("SampleTypeSub1", "ENVOEnvironmentMaterial"):
        if col not in meta: meta[col] = "missing value"
    meta["env"] = [env_class(s, m) for s, m in zip(meta.SampleTypeSub1, meta.ENVOEnvironmentMaterial)]
    file_env = {(d, norm(f)): e for d, f, e in zip(meta[ds_col], meta.filename, meta.env)}
    file_key = {(d, norm(f)): f"{s}|{m}" for d, f, s, m in zip(meta[ds_col], meta.filename, meta.SampleTypeSub1, meta.ENVOEnvironmentMaterial)}
    listed = set(meta[ds_col])

    m = pd.read_csv(a.panredu, sep="\t", dtype=str)
    m["cat"] = m.SampleType.map(CATEGORY)
    k_full = dict(zip(m.file_usi, m.cat))
    g = m.groupby(["dataset", m.basename.map(norm)]).cat.agg(lambda s: s.iloc[0] if s.nunique(dropna=False) == 1 else None)
    k_base = {k: v for k, v in g.items() if isinstance(v, str)}
    del m, g

    files = sorted(a.per_feature.glob("*_matches.tsv.gz"))
    if a.ids:
        keep = set(x.strip() for x in open(a.ids) if x.strip())
        files = [f for f in files if f.name[: -len("_matches.tsv.gz")] in keep]
        missing = keep - {f.name[: -len("_matches.tsv.gz")] for f in files}
        print("ids", len(keep), "files", len(files), "missing", len(missing), flush=True)
        pd.Series(sorted(missing), dtype=str).to_csv(a.out / "missing_ids.txt", index=False, header=False)
    print(a.set_name, a.mode, "per_feature files", len(files), flush=True)

    rows, long = [], []
    for i, path in enumerate(files):
        fid = path.name[: -len("_matches.tsv.gz")]
        n = n_ds_rows = n_file_rows = 0
        ds_any, ds_file, envs, uris = set(), set(), set(), set()
        hits, hit_files = Counter(), {}
        with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as h:
            head = h.readline().rstrip("\n").split("\t"); iu, id_ = head.index("USI"), head.index("Dataset")
            for line in h:
                c = line.rstrip("\n").split("\t")
                if len(c) <= max(iu, id_): continue
                n += 1; ds = c[id_]; usi = c[iu]
                uris.add(usi.rsplit(":scan:", 1)[0])
                if ds not in listed: continue
                n_ds_rows += 1; ds_any.add(ds)
                bits = usi.split(":"); f = norm(bits[2] if len(bits) > 2 else "")
                e = file_env.get((ds, f))
                if e is not None:
                    n_file_rows += 1; ds_file.add(ds); envs.add((ds, e))
                    k = (ds, file_key[(ds, f)]); hits[k] += 1; hit_files.setdefault(k, set()).add(f)
        row = dict(feature_id=fid, n_matches=n, rows_dataset_level=n_ds_rows, rows_file_level=n_file_rows,
                   datasets_dataset_level=len(ds_any), datasets_file_level=len(ds_file))
        for e in ("soil", "sediment", "marine_water", "other_water", "organic_matter", "culture", "other", "unspecified", "blank_or_QC"):
            row["env_" + e] = len({d for d, x in envs if x == e})
        cats = Counter()
        for u in uris:
            cat = k_full.get(u)
            if cat is None:
                b = u.split(":")
                cat = k_base.get((b[1], norm(b[2]))) if len(b) > 2 else None
            if cat: cats[cat] += 1
        for cat in sorted(set(CATEGORY.values())):
            row["type_" + cat] = cats.get(cat, 0)
        rows.append(row)
        for (d, k), cnt in hits.items():
            s, mat = k.split("|", 1)
            long.append((fid, d, s, mat, cnt, len(hit_files[(d, k)])))
        if (i + 1) % 1000 == 0: print(i + 1, "of", len(files), flush=True)

    f = pd.DataFrame(rows); f.to_csv(a.out / "feature_file_level.csv.gz", index=False)
    pd.DataFrame(long, columns=["feature_id", "dataset", "SampleTypeSub1", "ENVO", "n_rows", "n_files"]) \
        .to_csv(a.out / "feature_dataset_file_level.csv.gz", index=False)
    summary = dict(set=a.set_name, mode=a.mode, features=len(f), any_public=int((f.n_matches > 0).sum()),
                   dataset_level=int((f.rows_dataset_level > 0).sum()), file_level=int((f.rows_file_level > 0).sum()),
                   soil_label=int((f.env_soil > 0).sum()), sediment=int((f.env_sediment > 0).sum()))
    pd.Series(summary).to_csv(a.out / "summary.csv", header=False)
    print(summary, flush=True)
    print("RECOUNT_SET_DONE", a.set_name, flush=True)

if __name__ == "__main__":
    main()
