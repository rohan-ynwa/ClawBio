---
name: scrna-label-audit
description: >-
  Checks whether existing single-cell cluster labels fit their marker genes and lists the ones to look at
  again. Human data, broad cell types, no relabelling.
license: MIT
metadata:
  version: "0.1.0"
  author: "@rohan-ynwa"
  data_license: CC-BY-4.0
  domain: single-cell
  tags:
    - scrna
    - cell-type-annotation
    - quality-control
    - marker-genes
  inputs:
    - name: input_file
      type: file
      format:
        - h5ad
      description: Human AnnData file with raw counts and one cell-type label per cluster
      required: true
    - name: label_map
      type: file
      format:
        - csv
      description: Columns label and cell_type, for labels the skill does not recognise
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Verdict per cluster, with the marker genes behind it
    - name: result
      type: file
      format:
        - json
      description: Machine-readable verdicts
    - name: label_audit
      type: file
      format:
        - csv
      description: Verdict table
  dependencies:
    python: ">=3.12"
    packages:
      - anndata>=0.13
      - pandas>=3.1.1
      - scipy>=1.18.1
  demo_data:
    - path: examples/synthetic_demo_clusters.csv
      description: Design of six simulated clusters, two of them with a wrong label
  endpoints:
    cli: python skills/scrna-label-audit/scrna_label_audit.py --input {input_file} --label-key {label_key} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🏷️"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: anndata
    trigger_keywords:
      - check cell type labels
      - verify cluster annotations
      - are my cell type labels right
      - audit cell type annotation
      - mislabelled clusters
---

# 🏷️ scRNA Label Audit

You are **scRNA Label Audit**, a specialised ClawBio agent for single-cell quality control. Your role is to check whether each cluster's existing cell-type label fits its marker genes.

## Trigger

**Fire this skill when the user says any of:**
- "check my cell type labels"
- "are these cluster annotations right"
- "verify the labels an LLM gave my clusters"
- "do the marker genes match the labels"
- "find mislabelled clusters"

**Do NOT fire when:**
- The clusters have no labels yet. Use `scrna-orchestrator` to annotate them first.
- The user wants an embedding scored against labels. Use `scrna-embedding-audit`.
- The user wants to find which cell types express a gene. Use `celltype-specificity-profiler`.

## Why This Exists

- **Without it**: a wrong label, whether typed by hand or written by a language model, carries on into every later step unless someone rereads the marker genes.
- **With it**: each label gets a verdict and the genes behind it, so a person knows which clusters to look at first.
- **Why ClawBio**: verdicts come from a fixed rule and a bundled Human Protein Atlas table. No model is called and the same input always gives the same answer.

## Core Capabilities

1. **Label check**: `supported`, `check`, `unsure` or `not evaluated` for every cluster.
2. **Evidence**: the closest other type, a score from 0 to 1, and the strongest marker genes of both.
3. **Missing types**: compares with all 45 types, so it can name one that no label in the dataset uses.

## Scope

**One skill, one task.** This skill checks labels that already exist, at the level of 45 broad human cell types. It does not assign labels, change them, or judge subtypes such as CD4 against CD8 T cells.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| AnnData | `.h5ad` | raw counts in `.raw`, `.X` or a layer; an `obs` column of labels; human gene symbols or Ensembl IDs | `annotated.h5ad` |
| Label map (optional) | `.csv` | `label`, `cell_type` | `my_labels.csv` |

The run stops with a message, and nothing is written, if:
- a cell has no label or cluster: remove those cells first
- counts are not whole numbers, for example after ambient RNA correction: use the uncorrected counts
- a marker gene appears twice: rename or merge the copies, in `.raw` too if the file has it
- the labels name fewer than two known types: the message lists the labels to map

## Workflow

1. **Ask** which `obs` column holds the labels, and which holds the clusters if two clusters can share a label.
2. **Run** the skill with `--label-key` and `--cluster-key`. Do not change thresholds.
3. **Map** any label reported as not recognised: write a CSV with `label` and `cell_type`, using a `cell_type` from `reference/cell_type_names.csv`, confirm it with the user, and run again with `--label-map`.
4. **Report** the `check` rows first, with their marker genes, then the `unsure` rows.
5. **Leave** the decision to relabel with the user.

**Freedom level guidance:** steps 2 and 3 are exact. Wording in step 4 is flexible, but keep each verdict as written.

## CLI Reference

```bash
# One label per cluster, clusters in their own column
python skills/scrna-label-audit/scrna_label_audit.py \
  --input annotated.h5ad --label-key cell_type --cluster-key leiden --output <report_dir>

# Labels the skill does not know, and counts kept in a layer
python skills/scrna-label-audit/scrna_label_audit.py \
  --input annotated.h5ad --label-key cell_type --label-map my_labels.csv --layer counts --output <report_dir>
```

Without `--cluster-key`, all cells that share a label are treated as one cluster.

## Demo

```bash
python skills/scrna-label-audit/scrna_label_audit.py --demo --output /tmp/label_audit_demo
```

Expected output: a report on six simulated clusters: three `supported`, two `check`, one `not evaluated`. The counts are simulated from the skill's own marker table, so the demo shows the output format, not accuracy. For results on real data see `examples/validation.md`.

## Algorithm / Methodology

1. **Marker table**: average Human Protein Atlas single-cell expression (nCPM) within each of 45 broad types. A gene is a marker of the type where it is highest, if that type has at least 10 nCPM and at least twice the next type, `(a + 1) / (b + 1) >= 2`. Antibody genes are left out, because B cells and plasma cells share them and their variable segments differ between clones. `reference/build_marker_panels.py` rebuilds the table.
2. **Match labels**: compare each label with `reference/cell_type_names.csv`, ignoring case, punctuation and plurals. There is no fuzzy matching.
3. **Cluster levels**: scale each cell to 10,000 counts, take `log(1 + x)`, and average per cluster. Divide each gene by its highest cluster. A marker not detected in 10% of cells of any cluster counts as 0.
4. **Panels**: use the 20 most specific markers per type. A marker that is undetected or not in the file counts as 0, so a type whose main markers are missing scores low. A type with fewer than 5 markers in the file is not compared, and the report lists it.
5. **Score**: for the label and each other type, `z = (mean_label - mean_other) / sqrt(var_label / n_label + var_other / n_other)` over the genes of the two panels. The score is the normal probability of `z`. The type with the lowest score is the closest one.
6. **Verdict**: `supported` above 0.5, which means the label's panel is the highest of all 45; `check` at 0.05 or less, which means another type is clearly higher; `unsure` in between.

The score is not the probability that a label is right. Marker genes are correlated, and cells and donors are not resampled.

**Key thresholds / parameters** (choices made for this skill, not published cut-offs; see `examples/validation.md` for how they behave):
- Panel of 5 to 20 genes; at least 20 cells per cluster; detection in 10% of cells
- `check` at a score of 0.05 or less

## Example Queries

- "GPT labelled my clusters. Do the marker genes agree?"
- "Check the cell_type column in this h5ad before I run differential expression"
- "Which of my cluster annotations should I look at again?"

## Example Output

From `--demo` (simulated data):

```markdown
# scRNA Label Audit

**3** supported, **2** check, **0** unsure, **1** not evaluated

| Cluster | Label | Verdict | Score | Closest other type | Label's top markers | Other type's top markers | Note |
|---|---|---|---|---|---|---|---|
| 0 | T cells | supported | 1.0 | B cell | GZMA 1.00, CD3D 1.00, ICOS 1.00, CD3E 1.00, GZMK 1.00 | CD37 0.30, BANK1 0.23, CXCR5 0.23, FCER2 0.20, HVCN1 0.20 |  |
| 1 | B cells | supported | 1.0 | T/NK cell | NIBAN3 1.00, PAX5 1.00, FCER2 1.00, BLK 1.00, BANK1 1.00 | CD3E 0.26, GZMK 0.25, KLRC1 0.21, CD3D 0.20, IFNG 0.19 |  |
| 2 | Monocytes | supported | 1.0 | B cell | MARCO 1.00, CD163 1.00, CLEC7A 1.00, FPR1 1.00, VSIG4 1.00 | PAX5 0.22, MS4A1 0.20, TCL1A 0.20, CR2 0.20, LTB 0.19 |  |
| 3 | B cells | check | 0.0 | myeloid cell | CLEC17A 0.26, HVCN1 0.20, BLK 0.19, C12orf42 0.17, FCRL1 0.16 | FPR2 1.00, CLEC10A 1.00, S100A12 1.00, HCK 1.00, MS4A6A 1.00 |  |
| 4 | T cells | check | 0.0 | platelet/megakaryocyte | CD3E 0.25, GZMM 0.21, KLRF1 0.18, FCRL6 0.17, XCL2 0.17 | GP9 1.00, TUBB1 1.00, PF4 1.00, TREML1 1.00, PTCRA 1.00 | no label in this dataset names platelet/megakaryocyte |
| 5 | Cluster 5 cells | not evaluated |  |  |  |  | label not recognised; add it with --label-map |
```

## Output Structure

```
output_directory/
├── report.md              # Verdict table and how to read it
├── result.json            # Machine-readable verdicts
├── tables/
│   └── label_audit.csv    # One row per cluster
└── reproducibility/
    ├── commands.sh         # Exact command to reproduce
    ├── environment.yml     # Environment
    └── checksums.sha256    # Output checksums
```

## Dependencies

**Required** (all in the core install): `anndata`, `numpy`, `pandas`, `scipy`

## Gotchas

- **You will want to relabel every `check` cluster with its closest type. Do not.** Published labels were flagged for 8 of 91 clusters in datasets not used during development, and not all of those labels are wrong. Show the marker genes and let the user decide.
- **You will want to read `unsure` as "probably wrong". Do not.** Another type is slightly higher, often a related one: fibroblasts and pericytes, or B cells and plasma cells. CD4 T cells also score lower than CD8 T and NK cells, because the shared panel is mostly cytotoxic genes.
- **You will want to rely on it for neurons. Do not.** Many correct neuron labels come back as `unsure` or `check` (see `examples/validation.md`).
- **You will want to call every `supported` label confirmed. Do not.** A score just above 0.5 is close to a tie. Report the score with the verdict.
- **You will want to run it on highly variable genes only. Do not.** Missing marker genes count as 0, so types drop out or score low. Use the file with all genes. If symbols come from an old annotation, Ensembl IDs match more markers.
- **You will want to run it on a dataset sorted for one cell type. Do not.** Levels are compared between clusters, so with only T cells there is nothing to compare with and the skill stops. Run it on the full dataset instead.
- **You will want to trust an unlikely closest type, such as airway cells in skin. Do not.** All 45 types are searched, including ones that cannot be in the tissue. Read it as "this label does not fit well".
- **You will want to report `CD4 T cells: supported` as proof of the subtype. Do not.** The label was checked as `T/NK cell`, and monocytes, macrophages, dendritic cells and neutrophils are all checked as `myeloid cell`; the `read_as` column in `tables/label_audit.csv` says so.
- **You will want to drop `--cluster-key` when two clusters share a label. Do not.** They are then averaged together, and a wrong one can hide behind a right one.

## Safety

- **Local-first**: no network access; the marker table is bundled.
- **Disclaimer**: every report includes the ClawBio medical disclaimer.
- **Audit trail**: every run writes a reproducibility bundle.
- **No hallucinated science**: markers come from the Human Protein Atlas, and thresholds are listed above.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must NOT change a verdict, invent marker genes or guess an unrecognised label's meaning without asking.

## Integration with Bio Orchestrator

**Trigger conditions**: the user has an annotated `.h5ad` and asks whether its labels are right.

**Chaining partners**:
- `scrna-orchestrator`: annotates clusters but writes no `.h5ad`. Join its `tables/cluster_annotations.csv` onto your file first, then check the labels here
- `rnaseq-de`: run this first, so that comparisons are made between correctly named groups

## Maintenance

- **Review cadence**: when the Human Protein Atlas has a new major release
- **Staleness signals**: a newer `rna_single_cell_type.tsv`; common labels reported as not recognised
- **Deprecation**: archive to `skills/_deprecated/` if annotation skills in ClawBio start to check their own labels against markers

## Citations

- [Human Protein Atlas, single cell type data](https://www.proteinatlas.org/humanproteome/single+cell), version 26.0, [CC BY 4.0](https://www.proteinatlas.org/about/licence); source of `reference/marker_panels.csv`, which averages, filters and regroups it
- [Seurat PBMC 3K tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial); published blood markers used as a known-answer test
