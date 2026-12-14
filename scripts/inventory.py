"""Reconstruct Table 1 and the two inventories in Supplementary Note 1."""

from pathlib import Path
import pandas as pd
import analysis as a
import ms2

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs"


def build():
    s = a.collection()
    subset = s[s.in_analysis]
    group = "ecological_group"
    rows = []
    pos = ms2.units("POS")
    atlas = ms2.sheet("joint_atlas_pos").astype({"feature_id": str})
    atlas = atlas[~atlas.feature_id.isin(ms2.sheet("joint_exclude_pos").feature_id.astype(str))]
    annotations = ms2.joint_annotations("POS").set_index("feature_id").tier
    atlas = atlas.assign(annotated=atlas.feature_id.map(annotations).isin(["Gold", "Silver", "Bronze"]))
    for name in ["Bacteria", "Archaea", "Fungi", "Viridiplantae", "Animalia", "Protists", "Total"]:
        total = name == "Total"
        p = subset if total else subset[subset[group] == name]
        x = atlas if total else atlas[atlas.group == name]
        rows.append(
            [
                name,
                p.ncbi_phylum.nunique(),
                len(p),
                len(pos) if total else (pos.group == name).sum(),
                p.groupby("ncbi_phylum").genus1.nunique().sum(),
                p.batch_no.nunique(),
                len(x),
                round(100 * x.annotated.mean(), 1),
            ]
        )
    t = pd.DataFrame(
        rows,
        columns=[
            "Organism group",
            "Phyla",
            "Samples",
            "Analysis units",
            "Genera",
            "Batches",
            "Enriched features",
            "Annotated (%)",
        ],
    )
    print(t.to_string(index=False), flush=True)
    stats = pd.read_excel(OUT / "results.xlsx", sheet_name="numbers").set_index(["item_id", "key"]).value
    held = pd.read_excel(OUT / "results.xlsx", sheet_name="rec7-holdouts").set_index("withheld")
    inventory = [["Complete collection", len(s)], ["Samples meeting phylum inclusion criteria", len(subset)]]
    features = []
    for mode in ms2.MODES:
        ids = ms2.units(mode)
        inventory.extend(
            [
                [f"{mode} analysis units", len(ids)],
                [f"{mode} units with dry mass", (ids.per_mg_analyses == "yes").sum()],
            ]
        )
        quality = stats.loc[
            ("share-heatmap-pos", "quality set features")
            if mode == "POS"
            else ("sup-sharing-neg", "quality set features, negative mode")
        ]
        features.append(
            [
                mode,
                int(ms2.joint_tiers(mode).tier_C2.sum()),
                int(quality),
                len(a.joint_permg(mode)[1]),
                int(stats.loc["data-atlas", mode + ": phylum-enriched features"]),
            ]
        )
    inventory.extend(
        [
            ["Cultures in both modes", len(ms2.recognition_inputs()["cultures"])],
            ["Group assignment", held.loc["sample", "n"]],
            ["Phylum assignment", held.loc["sample", "n_phylum"]],
            ["Membrane lipids in both modes combined", stats.loc["rec7-lipids", "lipids kept"]],
        ]
    )
    OUT.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(OUT / "inventory.xlsx", engine="openpyxl") as w:
        t.to_excel(w, sheet_name="Table 1", index=False)
        pd.DataFrame(inventory, columns=["Population or set", "Count"]).to_excel(
            w, sheet_name="Reference populations", index=False
        )
        pd.DataFrame(
            features,
            columns=["Mode", "MS/MS without satellites", "Quality set", "Per-mass set", "Enriched features"],
        ).to_excel(w, sheet_name="Feature sets", index=False)


if __name__ == "__main__":
    build()
