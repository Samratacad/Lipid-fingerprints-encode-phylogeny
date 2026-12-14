# Cross-Kingdom Lipid Fingerprints

Reproducibility package for ***Distributed lipid fingerprints encode phylogenetic information and enable cross-kingdom community profiling***.

This repository contains the processed input datasets, analysis scripts, regression checks, and figure-rendering code needed to reproduce all reported numbers, supplementary tables, and analytical figures from the study.

---

## Repository Structure

```text
Lipid-fingerprints-encode-phylogeny/
├── README.md                        # This guide
├── reproduce.py                     # Single entry point: runs all analyses, checks 440 numbers, builds tables & figures
├── requirements.txt                 # Pinned Python 3.12 dependencies
├── LICENSE                          # MIT licence (software)
├── OFL.txt                          # SIL Open Font License 1.1 (embedded Arimo font)
│
├── scripts/                         # Core analysis, table-generation, and plotting code
│   ├── ms2.py                       # Data loader, SHA-256 verification, and Results workbook writer
│   ├── analysis.py                  # All statistical analyses, supplementary tables, and regression checks
│   ├── inventory.py                 # Table 1 and Supplementary Note 1 inventory counts
│   ├── notation.py                  # Table S16 notation and operational definitions
│   └── plots.py                     # Analytical redraws of Figures 1–8 and S1–S10 (SVG + PNG)
│
├── config/                          # Reference manifests and regression targets
│   ├── expected_numbers.csv         # 440 regression-tested manuscript numbers
│   └── item_map.csv                 # Maps internal item IDs to manuscript Figures and Tables
│
├── data/                            # Processed input datasets (40 files, verified via SHA256SUMS)
│   ├── SHA256SUMS                   # SHA-256 checksums checked automatically at runtime
│   ├── atlas.xlsx                   # Sample metadata, reference matrices, chemical & comparison tables
│   ├── gnps.csv                     # Batch-level GNPS2 task identifiers
│   ├── joint/                       # Jointly aligned POS/NEG feature calls, annotations, tiers, injections
│   ├── recognition/                 # Matched culture/soil matrices, calibration, conflicts, NIST SRM 1950
│   └── climgrass/                   # ClimGrass soil inputs, biomass estimates, PLFA markers, TG networks
│
├── preprocessing/                   # Upstream scripts & parameters (raw spectra -> data/; see preprocessing/README.md)
│   ├── 01_mzmine_and_joint_alignment/
│   ├── 02_taxonomy_and_atlas/
│   ├── 03_annotation/
│   ├── 04_phylogeny/                # Includes ssu_tree.nwk (148-tip SSU tree)
│   ├── 05_chain_chemistry/
│   ├── 06_public_validation/
│   ├── 07_climgrass/
│   └── 08_soil_community_and_recognition/
│
├── assets/                          # Organism-group icons used in figure panels (7 PNGs)
│
└── outputs/                         # Generated at runtime (gitignored)
    ├── results.xlsx                 # All 70 calculation tables + 440-value numbers sheet
    ├── inventory.xlsx               # Table 1 and Supplementary Note 1 inventories
    ├── supplementary_tables.xlsx    # Tables S1–S4, S6–S15, and Data file S1 (30,926 features)
    ├── Table_S5_lipid_chemistry.xlsx# Table S5 (12 sheets on lipid chemistry)
    ├── Table_S16_notation.xlsx      # Table S16 (notation and operational definitions)
    └── figures/                     # 18 SVG + PNG pairs (Fig1–Fig8, FigS1–FigS10)
```

---

## Quick Start

### Requirements
- **Python 3.12** (tested on Linux and macOS; original study used Python 3.9, package verified under Python 3.12)
- ~8 GB RAM; runtime is ~8 minutes on Apple Silicon or ~20 minutes on a 2-core Linux machine
- Chromium or Google Chrome (installed once via Playwright, or pointed to an existing local binary via `CHROMIUM=...`)

### Full Reproduction (Analyses + Tables + 18 Figures)

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m playwright install chromium
python reproduce.py
```

If you already have Chrome or Chromium installed locally, you can skip `playwright install chromium` and set `CHROMIUM`:

```sh
# Linux example
CHROMIUM=/usr/bin/chromium python reproduce.py

# macOS example
CHROMIUM="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" python reproduce.py
```

### What `reproduce.py` Verifies
1. Checks SHA-256 hashes of all 40 files in `data/` against `data/SHA256SUMS`.
2. Runs all analytical sections in `scripts/analysis.py` and compares **440 reported numbers** against `config/expected_numbers.csv` (any mismatch halts the build).
3. Builds all five Excel workbooks in `outputs/`.
4. Renders and validates all **18 SVG + PNG figure pairs** (`Fig1`–`Fig8`, `FigS1`–`FigS10`) in `outputs/figures/`.

### Fast Numerical-Only Check (No Browser Needed)

To run only the numerical analyses, regression check, and Excel tables without rendering figures:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/analysis.py --check
```

---

## Where to Find Each Manuscript Item

Use `config/item_map.csv` to map any internal `item_id` in `outputs/results.xlsx` to its exact figure panel or table.

### Main Figures & Table 1

| Manuscript Item | Description | Analysis Script (`scripts/analysis.py`) | Plot Function (`scripts/plots.py`) | Output File |
| --- | --- | --- | --- | --- |
| **Table 1** | Reference collection & enriched feature inventory | `scripts/inventory.py` | — | `outputs/inventory.xlsx` |
| **Fig 1** | Reference atlas overview & trace peaks | `run_reference` | `reference_atlas` | `outputs/figures/Fig1.{svg,png}` |
| **Fig 2** | Cross-kingdom sharing, biomarker tiers & exclusivity | `run_sharing` | `sharing_and_enrichment` | `outputs/figures/Fig2.{svg,png}` |
| **Fig 3** | Lipid groups, chain profiles, bacterial-type & shared lipids | `run_lipid_chemistry` | `lipid_chemistry` | `outputs/figures/Fig3.{svg,png}` |
| **Fig 4** | Evolutionary distance (Bray–Curtis vs. SSU, Mantel tests) | `run_evolution` | `evolution` | `outputs/figures/Fig4.{svg,png}` |
| **Fig 5** | Shared patterns, N50, feature removal & subsampling | `run_patterns` | `shared_patterns` | `outputs/figures/Fig5.{svg,png}` |
| **Fig 6** | Community recognition (holdouts & simulated additions) | `run_recognition` | `community_recognition` | `outputs/figures/Fig6.{svg,png}` |
| **Fig 7** | ClimGrass soil lipidome (tiers, pools, classes) | `run_climgrass`, `run_climgrass_classes` | `climgrass_lipidome` | `outputs/figures/Fig7.{svg,png}` |
| **Fig 8** | ClimGrass community profiling, PLFA markers & TG families | `run_climgrass_community` | `climgrass_community` | `outputs/figures/Fig8.{svg,png}` |

### Supplementary Figures

| Figure | Description | Analysis Script (`scripts/analysis.py`) | Plot Function (`scripts/plots.py`) | Output File |
| --- | --- | --- | --- | --- |
| **Fig S1** | Negative-mode sharing & clade breakdown | `run_supplement_joint` | `sup_sharing` | `outputs/figures/FigS1.{svg,png}` |
| **Fig S2** | Annotation tiers across modes | `run_supplement_joint` | `sup_annotation` | `outputs/figures/FigS2.{svg,png}` |
| **Fig S3** | Lipid class composition | `run_supplement_joint` | `sup_class_composition` | `outputs/figures/FigS3.{svg,png}` |
| **Fig S4** | Ordination & within-batch Mantel tests | `run_supplement_joint` | `sup_batch` | `outputs/figures/FigS4.{svg,png}` |
| **Fig S5** | Negative-mode UPGMA & Bray–Curtis clustering | `run_supplement_joint` | `sup_clustering_neg` | `outputs/figures/FigS5.{svg,png}` |
| **Fig S6** | Holdout identification assignments | `run_recognition` | `sup_identification` | `outputs/figures/FigS6.{svg,png}` |
| **Fig S7** | Public spectrum recurrence (reach, own-type, class) | `run_reference` / `run_supplement_joint` | `public_recurrence` | `outputs/figures/FigS7.{svg,png}` |
| **Fig S8** | ClimGrass feature & pool map | `run_climgrass` | `climgrass_feature_map` | `outputs/figures/FigS8.{svg,png}` |
| **Fig S9** | ClimGrass TG networks & core/soil-atlas families | `run_climgrass_community` | `sup_soil_networks` | `outputs/figures/FigS9.{svg,png}` |
| **Fig S10** | Estimator benchmark & ISTD/biomass robustness | `run_climgrass_community` | `sup_biomass_check` | `outputs/figures/FigS10.{svg,png}` |

> **Note on figures**: Files in `outputs/figures/` are analytical redraws. Layout, typography, annotations, and illustrative elements may differ from the final manuscript artwork.

### Supplementary Tables & Data Files

| Output File | Contents | Generated By |
| --- | --- | --- |
| `outputs/inventory.xlsx` | Table 1 and the reference population / feature-set inventories in Supplementary Note 1 | `scripts/inventory.py` |
| `outputs/supplementary_tables.xlsx` | Tables S1–S4, S6–S15, and Data file S1 (30,926 phylum-enriched features) | `scripts/analysis.py` (`write_supplementary_tables`) |
| `outputs/Table_S5_lipid_chemistry.xlsx` | Table S5 (12 sheets): chain composition, coverage, bacterial-type lipids, shared features, sphingolipids, and archaeols | `scripts/analysis.py` (`write_table_s5_chemistry`) |
| `outputs/Table_S16_notation.xlsx` | Table S16: notation and operational definitions | `scripts/notation.py` |
| `outputs/results.xlsx` | All 70 intermediate calculation tables plus the `numbers` sheet (440 values) | `scripts/analysis.py` |

---

## Input Data Guide

Raw mass spectrometry spectra are archived under MassIVE accession **MSV000102115**, and batch-level GNPS2 task identifiers are listed in `data/gnps.csv`. This workflow starts from the processed feature tables and matrices supplied in `data/`. Upstream scripts, MZmine `.mzbatch` parameter files, and the SSU phylogenetic tree (`ssu_tree.nwk`) used to build `data/` are archived in [`preprocessing/`](preprocessing/README.md) for auditability.

| Path | Contents | Used For |
| --- | --- | --- |
| `data/SHA256SUMS` | SHA-256 hashes of all 40 input files | Verified automatically by `scripts/ms2.py` |
| `data/atlas.xlsx` | Sample metadata, reference matrices, chemical summaries, exclusions, and comparison tables | All sections (Figs 1–8, S1–S10) |
| `data/gnps.csv` | Batch-level GNPS2 task identifiers | Provenance |
| `data/joint/` | Jointly aligned POS & NEG feature calls (`*.csv.xz`), annotations, tiers, rows, and injection indices | Figs 1–5, S1–S5, Tables S1–S6, Data file S1 |
| `data/recognition/` | Matched culture & soil matrices (`matrix_both.npz`), calibration/response factors, duplicate pairs, conflicts, NIST SRM 1950 checks | Fig 6, Fig S6, Tables S7, S9–S10 |
| `data/climgrass/` | Soil feature intensities, pool/class tests, per-plot biomass estimates, PLFA markers, estimator benchmarks, TG network nodes/edges | Figs 7–8, S8–S10, Tables S12–S15 |

> **Indexing conventions**: In `data/joint/`, injection indices refer to the corresponding `joint_{POS,NEG}_injections.csv` table. Feature IDs are strings and must be interpreted within ionisation mode (`POS` or `NEG`).

---

## Sample Selection & Methodological Notes

- **Reference units**: Repeated injections of a reference extract count as a single analysis unit. The per-mass comparison uses 140 positive-mode and 124 negative-mode units.
- **Community recognition**: The initial 4,928 membrane lipids yield 4,481 after filtering. Of 123 cultures, 113 have detectable signal. Phylum scoring further requires an eligible reference after withholding. Fold tests remove every reference sharing the query's fold identifier.
- **ClimGrass soil plots**: The soil-only tables use plot 48 in positive mode and plot 50 in negative mode following a failed negative-mode run of plot 48 (both belong to the future-climate drought treatment). Estimated biomass and consumer-marker tests use 11 plots (excluding the low-mass plot 50), whereas positive-mode TG tests use 12 plots including plot 48. The sensitivity table in `outputs/results.xlsx` (`cg-pool-tests-sensitivity`) compares pool tests per gram and with plot 50 omitted where present; plot identifiers are preserved so these choices can be audited directly.
- **Regression tests**: The 440 values in `config/expected_numbers.csv` act as regression checks (some derive from the same processed inputs as the outputs).

---

## License & Reuse

- **Software**: MIT License — see [LICENSE](LICENSE).
- **Embedded font**: The Arimo font embedded in `scripts/plots.py` is licensed under the SIL Open Font License 1.1 — see [OFL.txt](OFL.txt).
- **Data & artwork**: Consult the data providers and manuscript authors for reuse of measurements and artwork.
