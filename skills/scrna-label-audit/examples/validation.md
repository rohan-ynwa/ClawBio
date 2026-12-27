# Validation on public data

Run on 2026-12-27. These files are not bundled and the scoring script is not part of the skill, so CI does not repeat this.

## Twelve datasets not used during development

The code was frozen first. Twelve human CELLxGENE datasets were then drawn at random, one per collection, from files with 3,000 to 60,000 cells, under 150 MB, with labels for at least 3 known types and not used below. Each was run once, and the code was not changed afterwards.

| Label | supported | unsure | check |
|---|---:|---:|---:|
| Published (91 clusters) | 76 | 7 | 8 |
| Swapped for another label in the dataset (370) | 1 | 10 | 359 |

- All 12 files ran, but only 91 of 181 clusters were judged. Of the rest, 72 had a label the skill does not recognise, 14 had fewer than 20 cells and 4 had too few marker genes. Choosing files with 3 known types makes this look better than it would on any file.
- **Neurons did poorly**: 8 of 15 neuron clusters were `supported`, against 68 of 76 other clusters.
- Published labels can be wrong, so `check` on one is not always a mistake. A salivary gland "B cell" cluster (dataset 4a90bbba) was `check` against plasma cell: 94% of its cells have JCHAIN and under 1% have MS4A1.
- Whether these datasets are also in the Human Protein Atlas table was not checked.

## Datasets used during development

**The rest of this page is not an independent benchmark.** The method, the cut-offs and the list of label names were changed after seeing results on these data.

### Published labels, then swapped labels

Each cluster was judged with its published label, then with every other label used in that dataset. The baseline accepts a label if its panel has the highest mean among the types *labelled in the dataset*. "True type missing" repeats the swap with the true type absent from every label, for example platelets called T cells when nothing is called platelets. The skill always compares with all 45 types, so its verdict does not depend on this.

| Datasets | Label | supported | unsure | check | Baseline accepts | Baseline accepts, true type missing |
|---|---|---:|---:|---:|---:|---:|
| Pancreas, duodenum, kidney, lung | published (57) | 51 | 1 | 5 | 53 | |
| | swapped (413) | 3 | 2 | 408 | 4 | 57 |
| Ten later datasets: fetal, tumour, brain, blood, gut, heart, kidney, thymus | published (70) | 63 | 6 | 1 | 70 | |
| | swapped (325) | 0 | 2 | 323 | 0 | 59 of 314 |
| Liver, skin, retina, nine Tabula Sapiens organs | published (179) | 163 | 11 | 5 | 175 | |
| | swapped (1,437) | 4 | 17 | 1,416 | 4 | 179 |

The last group is an easier test, because the Human Protein Atlas lists those datasets as sources. Most swaps are easy, such as a T cell called a hepatocyte, and the rows are not independent: each cluster appears in many swaps. Clusters under 20 cells and labels the skill does not recognise are left out.

What this shows: comparing with every type, not only the labelled ones, is what catches a label whose true type is missing. The cost is that more correct labels are not `supported`.

Most common mistakes: fibroblasts or pericytes against related types, brain neurons against other types, and club cells and kidney duct cells against other epithelial cells. Blood monocytes were often taken for neutrophils, so both are now checked as `myeloid cell`. The cost is that a neutrophil cluster labelled as another myeloid type is no longer caught.

Published labels can be wrong too. The duodenum "B cell" cluster is `check` with plasma cell as the closest type, and it does look like plasma cells: most of its cells have JCHAIN and MZB1 and almost none have MS4A1.

An eleventh later dataset (eye, CELLxGENE ab5b2256-b209-48b5-a801-c5d9a8c0de56) is left out because six of its nine labels were `check` and its published labels appear to be shifted against the marker genes. This has not been confirmed with the authors.

### Labels written by GPT

Hou and Ji (2024) published labels from GPT-4 and GPT-3.5 (2023 versions) for Tabula Sapiens cell types. Nine organs were scored against the expert label.

| GPT label, at broad-type level | supported | unsure | check |
|---|---:|---:|---:|
| Agrees with the expert (109) | 100 | 8 | 1 |
| Disagrees (14) | 0 | 0 | 14 |

A further 227 labels could not be scored: 138 were for cell types not in the current Tabula Sapiens file, and 89 had a name that did not map to one of the 45 types. Tabula Sapiens is also one of the marker source's datasets. Both models often labelled the same clusters.

### Blood cells identified by surface protein

10x Genomics 5k PBMC with antibody counts. Cells were grouped by protein (CD3, CD4, CD8a, CD14, CD19, CD56), not by RNA. Each cluster was given each label in turn.

The right label was `supported` for all five groups (B, CD4 T, CD8 T, NK and CD14 monocyte). Each of the other broad types tried (T, B, plasma, myeloid, mast, platelet and erythroid) was `check`, except plasma cell for the CD4 T cells, which was `unsure`. The lowest score for a right label was 0.73, for CD4 T cells.

## Label names

In one random human dataset from each of 349 CELLxGENE collections, the skill recognised 69% of the cell type labels, and 79% of the datasets had at least two known types. The name list was extended with labels from CELLxGENE, so expect less elsewhere. Common labels it does not judge: plasmacytoid dendritic cells, tumour cells, thymocytes, stem and progenitor cells, and names with no single type, such as "epithelial cell".

## Data

| Dataset | Source |
|---|---|
| Pancreas | Muraro et al. (2016) Cell Systems, [doi:10.1016/j.cels.2016.09.002](https://doi.org/10.1016/j.cels.2016.09.002), CELLxGENE dataset b07e5164-baf6-43d2-bdba-5a249d0da879 |
| Duodenum | Yu et al. (2021) Cell, [doi:10.1016/j.cell.2021.04.028](https://doi.org/10.1016/j.cell.2021.04.028), CELLxGENE dataset ee195b7d-184d-4dfa-9b1c-51a7e601ac11 |
| Kidney | Zhang et al. (2021) Proc. Natl. Acad. Sci. U.S.A., [doi:10.1073/pnas.2103240118](https://doi.org/10.1073/pnas.2103240118), CELLxGENE dataset f801b7a9-80a6-4d09-9161-71474deb58ae |
| Lung | Travaglini et al. (2020) Nature, [doi:10.1038/s41586-020-2922-4](https://doi.org/10.1038/s41586-020-2922-4), CELLxGENE dataset e04daea4-4412-45b5-989e-76a9be070a89 |
| Liver | MacParland et al. (2018) Nat Commun, [doi:10.1038/s41467-018-06318-7](https://doi.org/10.1038/s41467-018-06318-7), CELLxGENE dataset a43aa46b-bd16-47fe-bc3e-19a052624e79 |
| Skin | Solé-Boldo et al. (2020) Commun Biol, [doi:10.1038/s42003-020-0922-4](https://doi.org/10.1038/s42003-020-0922-4), CELLxGENE dataset 124744b8-4681-474a-9894-683896122708 |
| Retina | Menon et al. (2019) Nat Commun, [doi:10.1038/s41467-019-12780-8](https://doi.org/10.1038/s41467-019-12780-8), CELLxGENE dataset 856c1b98-5727-49da-bf0f-151bdb8cb056 |
| Tabula Sapiens: skin, pancreas, liver, uterus, prostate, trachea, large intestine, bone marrow, eye | [CELLxGENE collection](https://cellxgene.cziscience.com/collections/e5f58829-1a66-40b5-a624-9046778e74f5) |
| Fetal lung endothelium | He et al. (2022) Cell, CELLxGENE dataset 810ac45f-8969-4698-b42c-652f802f75c2 |
| Breast cancer liver metastasis | Klughammer et al. (2024) Nat Med, CELLxGENE dataset 54d56674-e4e1-4e3c-9110-ea5cc2ac0eb5 |
| Kidney (2) | Stewart et al. (2019) Science, CELLxGENE dataset 9ea768a2-87ab-46b6-a73d-c4e915f25af3 |
| Heart lymphocytes, nuclei | Maatz et al. (2025) Nat Cardiovasc Res, CELLxGENE dataset 02474d5c-7faa-4567-80f8-56abc0a1df62 |
| Inflamed colon | Garrido-Trigo et al. (2023) Nat Commun, CELLxGENE dataset 9bfecd44-e6b5-4072-9b64-cb7f0a117f88 |
| Thymic organoid | Suo et al. (2022) Science, CELLxGENE dataset 8d73847b-33e7-48f0-837f-e3e6579bf12d |
| Fetal kidney, colon tumour, cortex nuclei, COVID-19 blood | CELLxGENE datasets 8dc29642-be06-46dc-a289-8075915745d4, 6a270451-b4d9-43e0-aa89-e33aac1ac74b, 07dd8c34-4625-480a-8ee4-273a06c3082b, 79ef1959-a6b4-4cac-82ca-30feaec48df1 |
| Twelve unseen datasets | CELLxGENE datasets bad6524a-f122-4e9f-927c-cc7776674d5e, 1f1c5c14-5949-4c81-b28e-b272e271b672, d5452b83-7c3d-4d7c-ab7a-c7fece7196c5, 7a419302-772d-4534-bffe-763c95b8c63d, 4a90bbba-df97-4a28-83ae-7386fe7d9167, 305c1196-76b3-42d1-818f-2694d01dbd97, d3566d6a-a455-4a15-980f-45eb29114cab, 24584be9-d3d5-49c3-a042-99c18fe324db, 2dc198e1-e0a6-4e88-b7a3-4b66be7e4a4a, 774c18c5-efa1-4dc5-9e5e-2c824bab2e34, 3e55180c-780a-4424-9434-5296640ffc0d, f43f70fc-0aa9-493e-8e5a-5649f090d433 |
| GPT labels | [Hou and Ji 2024](https://doi.org/10.1038/s41592-024-02235-4), [annotation table](https://github.com/Winnie09/GPTCelltype_Paper) |
| 5k PBMC with protein | [10x Genomics](https://cf.10xgenomics.com/samples/cell-exp/3.1.0/5k_pbmc_protein_v3/5k_pbmc_protein_v3_filtered_feature_bc_matrix.h5) |
