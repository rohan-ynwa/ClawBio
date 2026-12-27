from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st
from inline_snapshot import snapshot
from scipy.sparse import csr_matrix

SKILL_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL_DIR))

import scrna_label_audit as sla

from clawbio.common import demo_runner

PANELS = sla.load_panels()
TYPES = ["T/NK cell", "B cell", "myeloid cell", "platelet/megakaryocyte"]


def make_adata(true_types: list[str], labels: list[str]) -> ad.AnnData:
    clusters = [f"c{i}" for i in range(len(true_types))]
    return sla.simulate_counts(pd.DataFrame({"cluster": clusters, "simulated_type": true_types, "label": labels}))


def audit(adata: ad.AnnData, **kwargs) -> pd.DataFrame:
    return sla.audit_labels(adata, "label", "cluster", **kwargs)[0].set_index("cluster")


@pytest.mark.parametrize(
    ("symbol", "cell_type"),
    [
        ("MS4A1", "B cell"),
        ("LYZ", "myeloid cell"),
        ("GNLY", "T/NK cell"),
        ("NKG7", "T/NK cell"),
        ("CD8A", "T/NK cell"),
        ("PPBP", "platelet/megakaryocyte"),
    ],
)
def test_panels_agree_with_published_blood_markers(symbol, cell_type):
    """Expected types: the marker table in Seurat's PBMC 3K guided clustering tutorial.

    https://satijalab.org/seurat/articles/pbmc3k_tutorial (Assigning cell type identity to clusters)
    """
    row = PANELS[PANELS["symbol"] == symbol]
    assert row["cell_type"].tolist() == [cell_type]


@pytest.mark.parametrize(
    ("own", "other", "expected"),
    [
        ([0.9, 0.9], [0.1, 0.1], 1.0),
        ([0.1, 0.1], [0.9, 0.9], 0.0),
        ([0.5, 0.5], [0.5, 0.5], 0.5),
        ([0.4, 0.6], [0.3, 0.5], 0.7602),
    ],
)
def test_fit_score_matches_the_normal_table(own, other, expected):
    """Last case: gap 0.1, each variance 0.02 over 2 genes, so z = 0.1 / sqrt(0.02) = 0.7071.

    Phi(0.7071) = 0.7602 in a standard normal table.
    """
    assert sla.fit_score(pd.Series(own), pd.Series(other)) == pytest.approx(expected, abs=1e-4)


@pytest.mark.parametrize(
    ("score", "expected"),
    [(0.51, "supported"), (0.5, "unsure"), (0.06, "unsure"), (0.05, "check")],
)
def test_verdict_limits_are_the_documented_ones(score, expected):
    assert sla.grade(score) == expected


def test_swapped_labels_are_flagged_with_the_better_fit():
    result = audit(make_adata(TYPES, ["T cells", "Monocytes", "B cells", "Platelets"]))
    assert result["verdict"].to_dict() == {"c0": "supported", "c1": "check", "c2": "check", "c3": "supported"}
    assert result.loc["c1", "closest_type"] == "B cell"
    for column, cell_type in (("label_markers", "myeloid cell"), ("closest_markers", "B cell")):
        genes = [entry.split()[0] for entry in result.loc["c1", column].split(", ")]
        assert set(genes) <= set(PANELS.loc[PANELS["cell_type"] == cell_type, "symbol"])


def test_type_missing_from_every_label_is_named():
    result = audit(make_adata(TYPES, ["T cells", "B cells", "Monocytes", "T cells"]))
    assert result.loc["c3", ["verdict", "closest_type"]].tolist() == ["check", "platelet/megakaryocyte"]
    assert result.loc["c3", "note"] == "no label in this dataset names platelet/megakaryocyte"


@settings(deadline=None, max_examples=30)
@given(
    absent=st.sampled_from(["erythroid cell", "hepatocyte", "neuron"]),
    weak_level=st.integers(1, 20),
    cluster=st.integers(0, 3),
)
@example(absent="erythroid cell", weak_level=5, cluster=0)
def test_type_without_its_specific_markers_is_never_supported(absent, weak_level, cluster):
    """Weak, widely expressed panel genes must not stand in for the specific ones that are missing."""
    adata = make_adata(TYPES, ["T cells", "B cells", "Monocytes", "Platelets"])
    markers = PANELS.loc[PANELS["cell_type"] == absent, "symbol"].tolist()
    extra = np.zeros((adata.n_obs, len(markers)))
    extra[np.ix_(adata.obs["cluster"] == f"c{cluster}", range(20, len(markers)))] = weak_level
    counts = np.hstack([adata.X.toarray(), extra])
    wrong = ad.AnnData(counts, obs=adata.obs.copy(), var=pd.DataFrame(index=[*adata.var_names, *markers]))
    wrong.obs.loc[wrong.obs["cluster"] == f"c{cluster}", "label"] = absent
    assert audit(wrong).loc[f"c{cluster}", "verdict"] != "supported"


def test_counts_are_read_from_the_named_layer_then_raw_then_x():
    adata = make_adata(TYPES, ["T cells", "Monocytes", "B cells", "Platelets"])
    expected = audit(adata)
    processed = adata.copy()
    processed.layers["counts"] = adata.X.copy()
    processed.X = np.log1p(adata.X.toarray())
    pd.testing.assert_frame_equal(audit(processed, layer="counts"), expected)
    with pytest.raises(ValueError, match="raw counts"):
        audit(processed)
    processed.raw = adata
    pd.testing.assert_frame_equal(audit(processed), expected)


@pytest.mark.parametrize("min_cells", [1, 3])
def test_removing_undetected_genes_does_not_change_the_result(min_cells):
    adata = make_adata(TYPES, ["T cells", "B cells", "Monocytes", "hepatocyte"])
    liver = PANELS.loc[PANELS["cell_type"] == "hepatocyte", "symbol"].tolist()
    levels = np.zeros((adata.n_obs, len(liver)))
    levels[90:, 12:40] = 5
    counts = np.hstack([adata.X.toarray(), levels])
    full = ad.AnnData(counts, obs=adata.obs.copy(), var=pd.DataFrame(index=[*adata.var_names, *liver]))
    filtered = full[:, (counts > 0).sum(axis=0) >= min_cells].copy()
    assert filtered.n_vars < full.n_vars
    pd.testing.assert_frame_equal(audit(filtered), audit(full))


def test_markers_are_scaled_and_undetected_ones_count_as_zero():
    genes = [gene for name in ("B cell", "T/NK cell") for gene in PANELS.loc[PANELS["cell_type"] == name, "symbol"][:5]]
    genes += PANELS.loc[PANELS["cell_type"] == "hepatocyte", "symbol"][:4].tolist()
    means = pd.DataFrame({"a": 4.0, "b": 1.0}, index=genes)
    detected = pd.DataFrame({"a": 0.5, "b": 0.5}, index=genes)
    detected.loc[genes[0]] = 0.09
    detected.loc[genes[1], "b"] = 0.09
    scaled, panel_genes = sla.pick_markers(means, detected)
    assert scaled.loc[genes[0]].tolist() == [0.0, 0.0]
    assert scaled.loc[genes[1]].tolist() == [1.0, 0.25]
    assert scaled.loc[PANELS.loc[PANELS["cell_type"] == "B cell", "symbol"].iloc[5]].tolist() == [0.0, 0.0]
    assert set(panel_genes) == {"B cell", "T/NK cell"}


def test_levels_are_depth_normalised_before_the_log():
    """Two cells with 1 of 10 and 100 of 1,000 counts both reach log(1 + 1,000)."""
    counts = csr_matrix([[1, 9], [100, 900]])
    means, detected = sla.cluster_levels(counts, pd.Series(["X"]), pd.Series(["a", "b"]))
    assert means.loc["X"].tolist() == pytest.approx([6.9088, 6.9088], abs=1e-4)
    assert detected.loc["X"].tolist() == [1.0, 1.0]


def test_dataset_with_one_labelled_type_is_rejected():
    with pytest.raises(ValueError, match="at least 2 broad cell types"):
        audit(make_adata(TYPES, ["CD4 T cells", "CD8 T cells", "NK cells", "Tregs"]))


def test_unknown_label_is_not_evaluated_until_mapped():
    adata = make_adata(TYPES, ["T cells", "B cells", "Monocytes", "PLT-like"])
    assert audit(adata).loc["c3", "verdict"] == "not evaluated"
    assert audit(adata, label_map={"PLT-like": "platelet/megakaryocyte"}).loc["c3", "verdict"] == "supported"


@pytest.mark.parametrize(
    ("label", "cell_type"),
    [
        ("CD4+ T", "T/NK cell"),
        ("T_cells", "T/NK cell"),
        ("CD8 TEM", "T/NK cell"),
        ("CD14 Mono", "myeloid cell"),
        ("B naive", "B cell"),
        ("Beta cells", "pancreatic islet cell"),
        ("Plasma B cells", "plasma cell"),
        ("Oligodendrocytes", "oligodendrocyte"),
        ("OPC", "oligodendrocyte precursor cell"),
        ("Neutrophils", "myeloid cell"),
        ("lung goblet cell", "airway secretory cell"),
        ("Doublets", None),
        ("Epithelial cells", None),
        ("pDC", None),
    ],
)
def test_common_label_spellings(label, cell_type):
    assert sla.match_labels([label], {}) == {label: cell_type}


def test_unrecognised_labels_are_listed_when_nothing_can_be_compared():
    with pytest.raises(ValueError, match="Not recognised:.*PLT-like"):
        audit(make_adata(TYPES, ["T cells", "NK cells", "Tregs", "PLT-like"]))


@pytest.mark.parametrize(("cells", "expected"), [(19, "not evaluated"), (20, "supported")])
def test_cluster_needs_twenty_cells(cells, expected):
    adata = make_adata(TYPES, ["T cells", "B cells", "Monocytes", "Platelets"])
    assert audit(adata[: 90 + cells].copy()).loc["c3", "verdict"] == expected


def test_panels_leave_out_antibody_genes():
    assert not PANELS["symbol"].str.match("IG[HKL]").any()
    assert {"JCHAIN", "MZB1"} <= set(PANELS.loc[PANELS["cell_type"] == "plasma cell", "symbol"][:20])


def test_types_without_enough_marker_genes_are_reported():
    adata = make_adata(TYPES, ["T cells", "B cells", "Monocytes", "Platelets"])
    not_compared = sla.audit_labels(adata, "label", "cluster")[1]
    assert set(not_compared) == set(PANELS["cell_type"]) - set(TYPES)


@settings(deadline=None, max_examples=15)
@given(order=st.permutations(range(120)), names=st.permutations(["w", "x", "y", "z"]))
def test_result_ignores_cell_order_and_cluster_names(order, names):
    adata = make_adata(TYPES, ["T cells", "Monocytes", "Monocytes", "T cells"])
    expected = audit(adata)["verdict"].to_dict()
    renamed = dict(zip(["c0", "c1", "c2", "c3"], names, strict=True))
    shuffled = adata[list(order)].copy()
    shuffled.obs["cluster"] = shuffled.obs["cluster"].astype(str).map(renamed)
    result = audit(shuffled)["verdict"].to_dict()
    assert result == {renamed[cluster]: verdict for cluster, verdict in expected.items()}


@pytest.mark.parametrize("bad_value", [np.nan, np.inf, -1.0, 0.5])
def test_values_that_are_not_counts_are_rejected(bad_value):
    adata = make_adata(TYPES, ["T cells", "B cells", "Monocytes", "Platelets"])
    adata.X = adata.X.astype(float)
    adata.X.data[0] = bad_value
    with pytest.raises(ValueError, match="raw counts"):
        audit(adata)


def test_cells_without_a_label_are_rejected():
    adata = make_adata(TYPES, ["T cells", "B cells", "Monocytes", "Platelets"])
    adata.obs.loc["cell0", "label"] = np.nan
    with pytest.raises(ValueError, match="no value"):
        audit(adata)


def test_blank_cell_type_in_the_label_map_is_rejected(tmp_path):
    path = tmp_path / "map.csv"
    path.write_text("label,cell_type\nA,\nB,wizard\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Unknown cell_type.*wizard"):
        sla.match_labels(["A"], sla.load_label_map(path))


def test_cluster_with_two_labels_is_rejected():
    adata = make_adata(TYPES, ["T cells", "B cells", "Monocytes", "Platelets"])
    adata.obs["cluster"] = "same"
    with pytest.raises(ValueError, match="more than one label"):
        audit(adata)


def test_non_human_genes_are_rejected():
    adata = make_adata(TYPES, ["T cells", "B cells", "Monocytes", "Platelets"])
    adata.var_names = adata.var_names.str.capitalize()
    with pytest.raises(ValueError, match="human"):
        audit(adata)


def test_ensembl_ids_give_the_same_verdicts_as_symbols():
    adata = make_adata(TYPES, ["T cells", "Monocytes", "Monocytes", "T cells"])
    by_symbol = audit(adata)
    adata.var_names = PANELS.set_index("symbol").loc[adata.var_names, "gene_id"] + ".1"
    pd.testing.assert_frame_equal(audit(adata), by_symbol)


def test_every_known_name_points_to_a_panel():
    with (SKILL_DIR / "reference" / "cell_type_names.csv").open(encoding="utf-8", newline="") as handle:
        assert {row["cell_type"] for row in csv.DictReader(handle)} == set(PANELS["cell_type"])


def test_cli_writes_the_documented_files(tmp_path):
    source = tmp_path / "input.h5ad"
    make_adata(TYPES, ["T cells", "Monocytes", "B cells", "Platelets"]).write_h5ad(source)
    output = tmp_path / "out"
    assert (
        sla.main(["--input", str(source), "--output", str(output), "--label-key", "label", "--cluster-key", "cluster"])
        == 0
    )
    written = {path.relative_to(output).as_posix() for path in output.rglob("*") if path.is_file()}
    assert written == {
        "report.md",
        "result.json",
        "tables/label_audit.csv",
        "reproducibility/commands.sh",
        "reproducibility/environment.yml",
        "reproducibility/checksums.sha256",
    }
    result = json.loads((output / "result.json").read_text(encoding="utf-8"))
    assert result["summary"]["check"] == 2
    assert str(tmp_path) not in (output / "report.md").read_text(encoding="utf-8")


def test_demo_flags_the_two_wrong_labels(tmp_path):
    assert sla.main(["--demo", "--output", str(tmp_path / "out")]) == 0
    result = pd.read_csv(tmp_path / "out" / "tables" / "label_audit.csv")
    assert result["verdict"].tolist() == ["supported", "supported", "supported", "check", "check", "not evaluated"]
    assert result["closest_type"].tolist()[3:5] == ["myeloid cell", "platelet/megakaryocyte"]


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("scrna-label-audit", tmp_path) == snapshot({'report.md': """\
# scRNA Label Audit

**Date**: <TIMESTAMP> UTC
**Skill**: scrna-label-audit
**Version**: 0.1.0
**Mode**: Synthetic demo data

---

**3** supported, **2** check, **0** unsure, **1** not evaluated

| Cluster | Label | Verdict | Score | Closest other type | Label's top markers | Other type's top markers | Note |
|---|---|---|---|---|---|---|---|
| 0 | T cells | supported | 1.0 | B cell | GZMA 1.00, CD3D 1.00, ICOS 1.00, CD3E 1.00, GZMK 1.00 | CD37 0.30, BANK1 0.23, CXCR5 0.23, FCER2 0.20, HVCN1 0.20 |  |
| 1 | B cells | supported | 1.0 | T/NK cell | NIBAN3 1.00, PAX5 1.00, FCER2 1.00, BLK 1.00, BANK1 1.00 | CD3E 0.26, GZMK 0.25, KLRC1 0.21, CD3D 0.20, IFNG 0.19 |  |
| 2 | Monocytes | supported | 1.0 | B cell | MARCO 1.00, CD163 1.00, CLEC7A 1.00, FPR1 1.00, VSIG4 1.00 | PAX5 0.22, MS4A1 0.20, TCL1A 0.20, CR2 0.20, LTB 0.19 |  |
| 3 | B cells | check | 0.0 | myeloid cell | CLEC17A 0.26, HVCN1 0.20, BLK 0.19, C12orf42 0.17, FCRL1 0.16 | FPR2 1.00, CLEC10A 1.00, S100A12 1.00, HCK 1.00, MS4A6A 1.00 |  |
| 4 | T cells | check | 0.0 | platelet/megakaryocyte | CD3E 0.25, GZMM 0.21, KLRF1 0.18, FCRL6 0.17, XCL2 0.17 | GP9 1.00, TUBB1 1.00, PF4 1.00, TREML1 1.00, PTCRA 1.00 | no label in this dataset names platelet/megakaryocyte |
| 5 | Cluster 5 cells | not evaluated |  |  |  |  | label not recognised; add it with --label-map |

Cell types not compared, because this file has too few of their marker genes: Schwann cell, adipocyte, airway ciliated cell, airway secretory cell, alveolar type 1, alveolar type 2, amacrine cell, astrocyte/Müller glia, cardiomyocyte, cholangiocyte, collecting duct cell, cone photoreceptor, endothelial cell, enterocyte, enteroendocrine cell, erythroid cell, fibroblast, goblet cell, hepatocyte, intestinal stem cell, keratinocyte, loop of Henle/distal tubule, mast cell/basophil, melanocyte, mesothelial cell, neuron, oligodendrocyte, oligodendrocyte precursor cell, pancreatic acinar cell, pancreatic duct cell, pancreatic islet cell, pericyte/smooth muscle, plasma cell, podocyte, prostate luminal cell, proximal tubule cell, retinal bipolar cell, retinal ganglion cell, retinal horizontal cell, rod photoreceptor, skeletal muscle.

## How to read this

Each label is compared with the other type whose marker genes compete with it most. The score is near 1 when the label's markers are clearly higher and near 0 when the other type's are. The number after each gene is its level, where 1 is the cluster in this dataset that has the most of it, even if that is little.

- **supported** (above 0.5): the label fits better than every other type.
- **unsure**: another type fits slightly better, but the genes do not clearly separate the two.
- **check** (0.05 or less): another type fits clearly better. Compare the marker genes before changing anything.
- **not evaluated**: the check could not run, for the reason in the note.

Only broad cell types are checked: `CD4 T cells` is read as `T/NK cell`. A verdict is a prompt to look again, not a new label.

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "scrna-label-audit",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "",
  "datasets": [
    {
      "namespace": "https://www.proteinatlas.org",
      "name": "rna_single_cell_type.tsv",
      "version": "26.0"
    }
  ],
  "summary": {
    "supported": 3,
    "check": 2,
    "unsure": 0,
    "not evaluated": 1
  },
  "data": {
    "clusters": [
      {
        "cluster": "0",
        "label": "T cells",
        "read_as": "T/NK cell",
        "cells": 30,
        "verdict": "supported",
        "score": 1.0,
        "closest_type": "B cell",
        "label_markers": "GZMA 1.00, CD3D 1.00, ICOS 1.00, CD3E 1.00, GZMK 1.00",
        "closest_markers": "CD37 0.30, BANK1 0.23, CXCR5 0.23, FCER2 0.20, HVCN1 0.20",
        "note": ""
      },
      {
        "cluster": "1",
        "label": "B cells",
        "read_as": "B cell",
        "cells": 30,
        "verdict": "supported",
        "score": 1.0,
        "closest_type": "T/NK cell",
        "label_markers": "NIBAN3 1.00, PAX5 1.00, FCER2 1.00, BLK 1.00, BANK1 1.00",
        "closest_markers": "CD3E 0.26, GZMK 0.25, KLRC1 0.21, CD3D 0.20, IFNG 0.19",
        "note": ""
      },
      {
        "cluster": "2",
        "label": "Monocytes",
        "read_as": "myeloid cell",
        "cells": 30,
        "verdict": "supported",
        "score": 1.0,
        "closest_type": "B cell",
        "label_markers": "MARCO 1.00, CD163 1.00, CLEC7A 1.00, FPR1 1.00, VSIG4 1.00",
        "closest_markers": "PAX5 0.22, MS4A1 0.20, TCL1A 0.20, CR2 0.20, LTB 0.19",
        "note": ""
      },
      {
        "cluster": "3",
        "label": "B cells",
        "read_as": "B cell",
        "cells": 30,
        "verdict": "check",
        "score": 0.0,
        "closest_type": "myeloid cell",
        "label_markers": "CLEC17A 0.26, HVCN1 0.20, BLK 0.19, C12orf42 0.17, FCRL1 0.16",
        "closest_markers": "FPR2 1.00, CLEC10A 1.00, S100A12 1.00, HCK 1.00, MS4A6A 1.00",
        "note": ""
      },
      {
        "cluster": "4",
        "label": "T cells",
        "read_as": "T/NK cell",
        "cells": 30,
        "verdict": "check",
        "score": 0.0,
        "closest_type": "platelet/megakaryocyte",
        "label_markers": "CD3E 0.25, GZMM 0.21, KLRF1 0.18, FCRL6 0.17, XCL2 0.17",
        "closest_markers": "GP9 1.00, TUBB1 1.00, PF4 1.00, TREML1 1.00, PTCRA 1.00",
        "note": "no label in this dataset names platelet/megakaryocyte"
      },
      {
        "cluster": "5",
        "label": "Cluster 5 cells",
        "read_as": "",
        "cells": 30,
        "verdict": "not evaluated",
        "score": "",
        "closest_type": "",
        "label_markers": "",
        "closest_markers": "",
        "note": "label not recognised; add it with --label-map"
      }
    ],
    "types_not_compared": [
      "Schwann cell",
      "adipocyte",
      "airway ciliated cell",
      "airway secretory cell",
      "alveolar type 1",
      "alveolar type 2",
      "amacrine cell",
      "astrocyte/M\\u00fcller glia",
      "cardiomyocyte",
      "cholangiocyte",
      "collecting duct cell",
      "cone photoreceptor",
      "endothelial cell",
      "enterocyte",
      "enteroendocrine cell",
      "erythroid cell",
      "fibroblast",
      "goblet cell",
      "hepatocyte",
      "intestinal stem cell",
      "keratinocyte",
      "loop of Henle/distal tubule",
      "mast cell/basophil",
      "melanocyte",
      "mesothelial cell",
      "neuron",
      "oligodendrocyte",
      "oligodendrocyte precursor cell",
      "pancreatic acinar cell",
      "pancreatic duct cell",
      "pancreatic islet cell",
      "pericyte/smooth muscle",
      "plasma cell",
      "podocyte",
      "prostate luminal cell",
      "proximal tubule cell",
      "retinal bipolar cell",
      "retinal ganglion cell",
      "retinal horizontal cell",
      "rod photoreceptor",
      "skeletal muscle"
    ]
  }
}\
""", 'tables/label_audit.csv': """\
cluster,label,read_as,cells,verdict,score,closest_type,label_markers,closest_markers,note
0,T cells,T/NK cell,30,supported,1.0,B cell,"GZMA 1.00, CD3D 1.00, ICOS 1.00, CD3E 1.00, GZMK 1.00","CD37 0.30, BANK1 0.23, CXCR5 0.23, FCER2 0.20, HVCN1 0.20",
1,B cells,B cell,30,supported,1.0,T/NK cell,"NIBAN3 1.00, PAX5 1.00, FCER2 1.00, BLK 1.00, BANK1 1.00","CD3E 0.26, GZMK 0.25, KLRC1 0.21, CD3D 0.20, IFNG 0.19",
2,Monocytes,myeloid cell,30,supported,1.0,B cell,"MARCO 1.00, CD163 1.00, CLEC7A 1.00, FPR1 1.00, VSIG4 1.00","PAX5 0.22, MS4A1 0.20, TCL1A 0.20, CR2 0.20, LTB 0.19",
3,B cells,B cell,30,check,0.0,myeloid cell,"CLEC17A 0.26, HVCN1 0.20, BLK 0.19, C12orf42 0.17, FCRL1 0.16","FPR2 1.00, CLEC10A 1.00, S100A12 1.00, HCK 1.00, MS4A6A 1.00",
4,T cells,T/NK cell,30,check,0.0,platelet/megakaryocyte,"CD3E 0.25, GZMM 0.21, KLRF1 0.18, FCRL6 0.17, XCL2 0.17","GP9 1.00, TUBB1 1.00, PF4 1.00, TREML1 1.00, PTCRA 1.00",no label in this dataset names platelet/megakaryocyte
5,Cluster 5 cells,,30,not evaluated,,,,,label not recognised; add it with --label-map
"""})
