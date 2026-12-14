# Upstream Preprocessing Pipeline

This directory archives the **minimal, finished set** of upstream preprocessing scripts, MZmine parameter files, and the SSU phylogenetic tree used to construct the processed datasets in [`../data/`](../data/) from raw LC-MS/MS spectra (MassIVE accession **MSV000102115**) and GNPS2 FBMN tasks ([`../data/gnps.csv`](../data/gnps.csv)).

> **Note**: Running `python reproduce.py` at the repository root starts directly from the SHA-256–verified files in `data/` and does **not** require running these upstream scripts. The files here are provided for full raw-to-result methodological transparency and code auditability. Cluster-specific paths have been replaced with portable placeholders (`<DATA_ROOT>`, `<WORK_DIR>`, `<SCRATCH_DIR>`, `<PROJECT_ROOT>`).

---

## End-to-End Flow

```text
Raw LC-MS/MS Spectra (MassIVE MSV000102115)
        │
        ▼
[01_mzmine_and_joint_alignment]  MZmine (.mzbatch) + GNPS2 FBMN + RT correction + joint alignment
        │                                  └──► data/joint/*  &  data/gnps.csv
        ▼
[02_taxonomy_and_atlas]          Taxonomic policy + phylum-enriched biomarker atlas freezing
[03_annotation]                  LipidSearch + diagnostic ions + RT validation + Gold/Silver/Bronze tiers
[04_phylogeny]                   SSU rRNA curation, alignment, tree inference (ssu_tree.nwk) & distances
        │                                  └──► data/atlas.xlsx
        ▼
[05_chain_chemistry]             MS-DIAL parsing, acyl-chain profiles, archaeols, sphingoid bases
[06_public_validation]           Public mass-spectrometry index (MASST) recurrence recount
[07_climgrass]                   ClimGrass strict-phyla & RIE preprocessing
[08_soil_community_and_recognition]  Membrane-lipid matrix, mixture benchmark, biomass & TG/core networks
        │                                  └──► data/recognition/*  &  data/climgrass/*
        ▼
python reproduce.py  ──►  440/440 regression checks + 5 Excel workbooks + 18 SVG/PNG figure pairs (outputs/)
```

---

## Directory Guide

| Folder | Purpose | Key Scripts & Configs | Feeds Into (`data/`) |
| --- | --- | --- | --- |
| `01_mzmine_and_joint_alignment/` | Peak picking, GNPS2 FBMN, RT alignment & joint table export | `full_ann20.mzbatch`, `batch01–06_*_NEG.mzbatch`, `soilmass-pos-oe23.mzbatch`, `alignment_pipeline_POS.py`, `align_consensus.py`, `rt_correction_v2.py`, `export_joint_table.py`, `*_SOURCES.tsv` | `data/joint/*`, `data/gnps.csv` |
| `02_taxonomy_and_atlas/` | Taxonomic inclusion policy & biomarker atlas freezing | `taxonomy_policy.json`, `taxonomy_summary.json`, `freeze_biomarker_atlas.py`, `negative_biomarker_pipeline.py` | `data/atlas.xlsx` |
| `03_annotation/` | Multi-step lipid annotation & confidence tiering | `step1_lipidsearch_release.py`, `step2_harmonization_release.py`, `ms2_classify_indval.py`, `step4_family_propagation_release.py`, `step5_rt_validation_release.py`, `step8_archlips_release.py`, `build_strict_annotation_evidence.py` | `data/joint/*_annotations.csv.xz`, `data/atlas.xlsx` |
| `04_phylogeny/` | SSU rRNA curation, alignment, phylogenetic tree & distances | `ssu_tree.nwk` (148 tips), `curate_figure3_ssu_freeze_v3.R`, `align_figure3_ssu_full.R`, `fit_figure3_ssu_tree_full.R`, `finalize_figure3_ssu_tree_v3.R`, `apply_figure3_ssu_distance_v3.R` | `data/atlas.xlsx` (`evo_reference_*`) |
| `05_chain_chemistry/` | MS-DIAL parsing, chain profiles, archaeols & sphingoid bases | `parse.py`, `map_rows.py`, `common.py`, `profiles.py`, `controls.py`, `archaeal.py`, `sphingoid.py`, `neg_units.py`, `table_s5.py` | `data/atlas.xlsx` (`chem_*`) |
| `06_public_validation/` | Public spectrum (MASST) recurrence recount | `build_feature_tables.py`, `recount_set.py`, `analyse_sets.py`, `recount_public_matches_file_level.py`, `recount.sbatch`, `partA_recount.sbatch` | `data/atlas.xlsx` (`public_*`) |
| `07_climgrass/` | ClimGrass strict-phyla soil matching & RIE models | `climgrass_strict16_release.py`, `climgrass_strict16_rulefix.py`, `climgrass_strict16_archlips_extension.py`, `rie_prediction.py`, `rie_wide_anchor.py`, `scan_soil_for_archlips.py` | `data/climgrass/*` |
| `08_soil_community_and_recognition/` | Culture/soil membrane-lipid matrices, biomass estimators & molecular networks | `ceiling.py`, `ceiling_model.py`, `biomass.py`, `climgrass.py`, `tg.py`, `network.py`, `upstream/{t3_climgrass.py,t3lib.py,t3pol.py}` | `data/recognition/*`, `data/climgrass/*` |

---

## Script-by-Script Map for Stage 08 (`08_soil_community_and_recognition/`)

| Script | What It Computes | Main Outputs Fed Into `data/` |
| --- | --- | --- |
| `ceiling.py` & `ceiling_model.py` | Builds matched POS+NEG membrane-lipid culture/soil matrices, runs synthetic mixture benchmarks, and fits per-soil biomass estimates | `data/recognition/matrix_both.npz`, `cultures.csv`, `features.csv.gz`; `data/climgrass/estimator_benchmark.csv`, `per_soil_estimates.csv` |
| `biomass.py` | Compares E1 (MS2 similarity), E5, and E5u soil biomass estimators across ClimGrass plots | `data/climgrass/per_soil_estimates.csv`, `istd_robustness.csv` |
| `climgrass.py` & `upstream/t3_climgrass.py` | Maps ClimGrass soil runs onto the joint-aligned table using shared RT/trace helpers (`t3lib.py`, `t3pol.py`) | `data/climgrass/features.tsv.gz`, `per_soil.csv` |
| `tg.py` | Extracts triacylglycerol (TG) families per plot and constructs the 521-node / 1,578-edge TG molecular network | `data/climgrass/tg_network_nodes.csv`, `tg_network_edges.csv`, `tg_family_per_plot.csv` |
| `network.py` | Builds core soil lipidome and soil-atlas molecular networks across all 12 ClimGrass design plots | `data/climgrass/core_families.csv`, `soil_atlas_families.csv`, `network_numbers.csv` |
