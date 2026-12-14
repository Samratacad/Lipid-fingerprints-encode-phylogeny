# Upstream Preprocessing Scripts & Parameters

This directory archives the upstream preprocessing scripts, MZmine parameter files, SSU phylogenetic tree, and cluster job definitions used to construct the processed inputs in [`../data/`](../data/) from raw LC-MS/MS spectra (MassIVE accession **MSV000102115**) and GNPS2 FBMN tasks ([`../data/gnps.csv`](../data/gnps.csv)).

> **Note on execution**: Running `python reproduce.py` at the repository root does **not** require running these upstream scripts—it starts directly from the SHA-256–verified files in `data/`. The files here are provided for full methodological transparency and code auditability. Cluster-specific paths have been replaced with portable placeholders (`<DATA_ROOT>`, `<WORK_DIR>`, `<SCRATCH_DIR>`, `<PROJECT_ROOT>`).

---

## Stages

| Folder | Stage | Key Files | External Software / Resources |
| --- | --- | --- | --- |
| `01_mzmine_and_joint_alignment/` | Feature extraction, GNPS2 FBMN, RT correction, joint alignment & table export | `full_ann20.mzbatch`, `batch01–06_*_NEG.mzbatch`, `soilmass-pos-oe23.mzbatch`, `alignment_pipeline_POS.py`, `align_consensus.py`, `rt_correction_v2.py`, `export_joint_table.py`, `*_SOURCES.tsv` | MZmine, GNPS2, Python |
| `02_taxonomy_and_atlas/` | Taxonomic policy & biomarker atlas freezing | `taxonomy_policy.json`, `taxonomy_summary.json`, `freeze_biomarker_atlas.py`, `negative_biomarker_pipeline.py` | Python |
| `03_annotation/` | Multi-step lipid annotation & Gold/Silver/Bronze tiering | `step1_lipidsearch_release.py`, `step2_harmonization_release.py`, `ms2_classify_indval.py`, `step4_family_propagation_release.py`, `step5_rt_validation_release.py`, `step8_archlips_release.py`, `build_strict_annotation_evidence.py`, `annotation_summaries.py` | LipidSearch, Python |
| `04_phylogeny/` | SSU rRNA sequence curation, alignment, tree inference & pairwise distances | `ssu_tree.nwk` (148 tips), `curate_figure3_ssu_freeze_v3.R`, `freeze_figure3_ssu_accessions.R`, `align_figure3_ssu_full.R`, `fit_figure3_ssu_tree_full.R`, `bootstrap_figure3_ssu_chunk.R`, `finalize_figure3_ssu_tree_v3.R`, `apply_figure3_ssu_distance_v3.R` | R (`ape`, `phangorn`, alignment tools) |
| `05_chain_chemistry/` | Acyl-chain composition, archaeols, sphingoid bases & controls | `archaeal.py`, `controls.py`, `neg_units.py`, `profiles.py`, `sphingoid.py`, `table_s5.py`, `run.sbatch` | Python, Slurm |
| `06_public_validation/` | Public mass-spectrometry index (MASST) recurrence recount | `build_feature_tables.py`, `recount_set.py`, `analyse_sets.py`, `recount_public_matches_file_level.py`, `recount.sbatch`, `partA_recount.sbatch` | GNPS/MASST, Python, Slurm |
| `07_climgrass/` | ClimGrass soil lipidome & relative ionization efficiency (RIE) preprocessing | `climgrass_strict16_release.py`, `climgrass_strict16_rulefix.py`, `climgrass_strict16_archlips_extension.py`, `rie_prediction.py`, `rie_wide_anchor.py`, `scan_soil_for_archlips.py` | Python |

## Provenance Manifests
- `01_mzmine_and_joint_alignment/joint_POS_SOURCES.tsv`, `joint_NEG_SOURCES.tsv`, and `annotations_SOURCES.tsv` record the exact upstream SHA-256 hashes and zero-difference round-trip checks linking the joint alignment outputs to `data/joint/`.
