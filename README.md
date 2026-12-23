# HDG analysis code

This repository contains only the core motif-screening procedures and the
matched-null ecological inference used in the manuscript. Data acquisition,
upstream data cleaning, phylogenetic tree construction, figure rendering,
workbook generation and report-building scripts are not included.

## 1. HDG identification

The `01_HDG_identification` directory contains five family-specific screening
scripts:

| Script | Main screening features |
|---|---|
| `AlkB_motif_screening.py` | Four conserved AlkB regions in the expected order |
| `CYP153_motif_screening.py` | I-helix, K-helix and haem-binding motifs |
| `LadA_motif_screening.py` | Reference-aligned catalytic residues and FMN-associated S230 |
| `MAH_alpha_motif_screening.py` | Rieske and mononuclear iron-binding motifs |
| `pmoC_homologous_site_screening.py` | Conserved CuMMO-C metal-site residues mapped from Bath PmoC to the CF8 pBmoC reference |

For pmoC, the screening script evaluates three homologous metal-site residues
using a Bath PmoC–CF8 pBmoC reference alignment. PASS indicates conservation
of these CuMMO-C sites, not pmoC-specific function. Final pmoC assignment requires
comparison with PmoC, AmoC, PxmC and HmoC reference phylogenies. The standard
phylogenetic tree-construction workflow is not included.

### Usage

Run each script from the repository root. Input FASTA files and output
directories are supplied explicitly; no machine-specific paths are embedded.

```bash
python 01_HDG_identification/AlkB_motif_screening.py \
  --input path/to/AlkB_candidates.faa \
  --outdir results/AlkB

python 01_HDG_identification/CYP153_motif_screening.py \
  --input path/to/CYP153_candidates.faa \
  --outdir results/CYP153

python 01_HDG_identification/LadA_motif_screening.py \
  --input path/to/LadA_candidates.faa \
  --output results/LadA

python 01_HDG_identification/MAH_alpha_motif_screening.py \
  --input path/to/MAH_alpha_candidates.faa \
  --outdir results/MAH_alpha

python 01_HDG_identification/pmoC_homologous_site_screening.py \
  --input path/to/pBmoC_candidates.faa \
  --bath-reference path/to/Bath_PmoC.faa \
  --cf8-reference path/to/CF8_pBmoC.faa \
  --outdir results/pmoC_sites
```

The LadA and pmoC scripts require MAFFT to be available in `PATH`. Python dependencies
are listed in `requirements.txt`.

The MAH-alpha script retains its archived length and inter-motif spacing
heuristics (defaults: 320–600 aa and 20–350 aa, respectively). These are
screening heuristics, not universal family-defining thresholds. The script
reports PASS, REVIEW and FAIL separately; REVIEW sequences should not be
silently discarded.

## 2. Ecological analysis

`02_Ecological_analysis/ecological_analysis.py` reproduces the core
matched-null enrichment tests and study-level robustness analyses. It
calculates occurrence-level and vOTU-level sensitivities, study-blocked
matched-null tests, study-cluster bootstrap intervals and leave-one-study-out
effect estimates.

The script starts from the prepared exact-control tables archived with the
ecological supplementary data. It does not rebuild the global IMG/VR
background database, reprocess GOLD metadata or repeat the upstream
length/quality/topology matching procedure.

### Required inputs

Place these files in `02_Ecological_analysis/input/`:

- `08_target_study_ecosystem_exact_controls.tsv`
- `09_unique_vOTU_control_counts.tsv`
- `10_matched_targets.tsv`

They are available in `metaVR_ecology_v31_results.zip` in the ecological
publication package.

### Usage

```bash
python 02_Ecological_analysis/ecological_analysis.py \
  --input-dir 02_Ecological_analysis/input \
  --output-dir 02_Ecological_analysis/output \
  --replicates 10000 \
  --seed 20261206
```

The script writes the main matched-null results, sensitivity target
membership, study-blocked matched-null results, bootstrap intervals and
leave-one-study-out summaries as TSV files.

## Reproducibility notes

- Ecological inference: 10,000 replicates; NumPy `default_rng`; seed `20261206`.
- Minimum target count for formal occurrence-level tests: 5.
- Minimum number of target studies for formal occurrence-level tests: 3.
- Minimum matched controls retained in leave-one-study-out analyses: 20.
- Benjamini–Hochberg correction is applied within each analysis configuration.

The ecological script was tested against the archived V3.1 inputs. Its seven
generated result tables matched the corresponding archived outputs.

## Scope

The Jaccard proteomic-distance and Spearman Mantel analysis is not included.
The supplied Figure 3 publication package contains methods/parameter records,
result tables and figure/audit scripts, but not the executable core analysis
that constructs the protein-cluster matrices and calculates the Mantel tests.
No replacement analysis has been inferred or reconstructed from result tables.
