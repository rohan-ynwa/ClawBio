#!/usr/bin/env python3
"""Check whether each cluster's cell-type label fits its marker genes."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.special import ndtr

_PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.checksums import sha256_file  # noqa: E402
from clawbio.common.report import (  # noqa: E402
    Dataset,
    generate_report_footer,
    generate_report_header,
    skill_version,
    write_result_json,
)
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL_DIR = Path(__file__).resolve().parent
ATLAS = Dataset("https://www.proteinatlas.org", "rna_single_cell_type.tsv", "26.0")
VERDICTS = ["supported", "check", "unsure", "not evaluated"]
COLUMNS = [
    "cluster",
    "label",
    "read_as",
    "cells",
    "verdict",
    "score",
    "closest_type",
    "label_markers",
    "closest_markers",
    "note",
]

PANEL_SIZE = 20
MIN_PANEL_GENES = 5
MIN_CELLS = 20
MIN_DETECTED = 0.1
CHECK_LIMIT = 0.05


def load_panels() -> pd.DataFrame:
    return pd.read_csv(SKILL_DIR / "reference" / "marker_panels.csv")


def normalise_name(label: str) -> str:
    words = re.sub(r"[\W_]+", " ", label.lower()).split()
    return " ".join(word.removesuffix("s") for word in words)


def load_label_map(path: Path) -> dict[str, str]:
    table = pd.read_csv(path, dtype=str, keep_default_na=False)
    if not {"label", "cell_type"} <= set(table.columns):
        raise ValueError("--label-map needs the columns label and cell_type")
    return dict(zip(table["label"], table["cell_type"], strict=True))


def match_labels(labels: list[str], label_map: dict[str, str]) -> dict[str, str | None]:
    """Return the marker panel each label refers to, or None when it is not known."""
    names = pd.read_csv(SKILL_DIR / "reference" / "cell_type_names.csv")
    unknown = set(label_map.values()) - set(names["cell_type"])
    if unknown:
        raise ValueError(f"Unknown cell_type in the label map: {sorted(unknown)}. See reference/cell_type_names.csv")
    known = dict(zip(names["label"].map(normalise_name), names["cell_type"], strict=True))
    return {label: label_map.get(label, known.get(normalise_name(label))) for label in labels}


def raw_counts(adata: ad.AnnData, layer: str | None) -> tuple[csr_matrix, pd.Index]:
    if layer is not None and layer not in adata.layers:
        raise ValueError(f"Layer {layer!r} is not in the file")
    source = adata if layer is not None or adata.raw is None else adata.raw
    counts = csr_matrix(adata.layers[layer] if layer is not None else source.X)
    if not np.isfinite(counts.data).all() or (counts.data < 0).any() or (counts.data % 1 != 0).any():
        raise ValueError(
            "Expected raw counts (whole numbers, 0 or more). .raw is read first, then .X; "
            "use --layer to name another layer, or remove .raw to use .X"
        )
    return counts, source.var_names


def marker_symbols(gene_names: pd.Index, panels: pd.DataFrame) -> pd.Series:
    """Return the marker symbol for each gene column that is a marker, whether named by symbol or Ensembl ID."""
    by_id = dict(zip(panels["gene_id"], panels["symbol"], strict=True))
    names = pd.Series(gene_names.astype(str))
    from_ids = names.str.replace(r"\.\d+$", "", regex=True).map(by_id)
    from_symbols = names.where(names.isin(panels["symbol"]))
    symbols = max(from_ids, from_symbols, key=lambda found: found.notna().sum()).dropna()
    if symbols.duplicated().any():
        raise ValueError(f"Marker genes appear more than once: {sorted(symbols[symbols.duplicated()])[:5]}")
    return symbols


def cluster_levels(counts: csr_matrix, genes: pd.Series, clusters: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return mean log-normalised level and detection rate, one row per marker and one column per cluster."""
    depth = np.asarray(counts.sum(axis=1)).ravel()
    logged = csr_matrix(counts[:, genes.index].multiply(1e4 / np.maximum(depth, 1)[:, None]))
    logged.data = np.log1p(logged.data)
    logged.eliminate_zeros()
    members = {name: (clusters == name).to_numpy() for name in sorted(clusters.unique())}
    means = pd.DataFrame({name: np.asarray(logged[rows].mean(axis=0)).ravel() for name, rows in members.items()})
    detected = pd.DataFrame({name: logged[rows].getnnz(axis=0) / rows.sum() for name, rows in members.items()})
    return means.set_axis(genes.to_numpy()), detected.set_axis(genes.to_numpy())


def pick_markers(means: pd.DataFrame, detected: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """Scale each marker to its highest cluster and list the most specific markers per cell type."""
    panels = load_panels().groupby("cell_type").head(PANEL_SIZE)
    panel_genes = {
        name: genes.tolist()
        for name, genes in panels.groupby("cell_type")["symbol"]
        if genes.isin(means.index).sum() >= MIN_PANEL_GENES
    }
    if len(panel_genes) < 2:
        raise ValueError("Too few human marker genes found. Gene names must be human symbols or Ensembl gene IDs")
    # Undetected or missing markers stay in the panel at 0, so their absence counts against the type.
    seen = detected.max(axis=1) >= MIN_DETECTED
    scaled = means.div(means.max(axis=1), axis=0).where(seen, 0.0)
    return scaled.reindex(panels["symbol"], fill_value=0.0), panel_genes


def fit_score(own: pd.Series, other: pd.Series) -> float:
    """Return 1 if the label's markers are clearly higher than the other type's, 0 if clearly lower, 0.5 for a tie."""
    gap = own.mean() - other.mean()
    error = np.sqrt(own.var() / len(own) + other.var() / len(other))
    if error == 0:
        return float(np.sign(gap) / 2 + 0.5)
    return float(ndtr(gap / error))


def grade(score: float) -> str:
    if score > 0.5:
        return "supported"
    return "check" if score <= CHECK_LIMIT else "unsure"


def audit_cluster(cell_type: str, levels: dict[str, pd.Series]) -> dict[str, str | float]:
    scores = {name: fit_score(levels[cell_type], other) for name, other in levels.items() if name != cell_type}
    closest = min(sorted(scores), key=lambda name: (scores[name], -levels[name].mean()))
    return {"verdict": grade(scores[closest]), "score": round(scores[closest], 3), "closest_type": closest}


def audit_labels(
    adata: ad.AnnData,
    label_key: str,
    cluster_key: str,
    label_map: dict[str, str] | None = None,
    layer: str | None = None,
) -> tuple[pd.DataFrame, list[str]]:
    """Return one row per cluster with its verdict and evidence, and the types with too few marker genes to compare."""
    for key in (label_key, cluster_key):
        if key not in adata.obs:
            raise ValueError(f"Column {key!r} is not in the file. Available: {sorted(adata.obs.columns)}")
        if adata.obs[key].isna().any():
            raise ValueError(f"Column {key!r} has cells with no value")
    clusters = adata.obs[cluster_key].astype(str)
    pairs = pd.DataFrame({"cluster": clusters, "label": adata.obs[label_key].astype(str)}).drop_duplicates()
    if pairs["cluster"].duplicated().any():
        mixed = sorted(pairs.loc[pairs["cluster"].duplicated(), "cluster"].unique())
        raise ValueError(f"Clusters with more than one label: {mixed[:5]}. Each cluster needs a single label")

    counts, gene_names = raw_counts(adata, layer)
    symbols = marker_symbols(gene_names, load_panels())
    sizes = clusters.value_counts()
    big_enough = clusters.isin(sizes.index[sizes >= MIN_CELLS]).to_numpy()
    if clusters[big_enough].nunique() < 2:
        raise ValueError(f"Need at least 2 clusters of {MIN_CELLS} cells, because levels are compared between clusters")

    means, detected = cluster_levels(counts[big_enough], symbols, clusters[big_enough])
    scaled, panel_genes = pick_markers(means, detected)

    matched = match_labels(pairs["label"].unique().tolist(), label_map or {})
    named = {cell_type for cell_type in matched.values() if cell_type}
    if len(named & set(panel_genes)) < 2:
        unknown = sorted(label for label, cell_type in matched.items() if cell_type is None)
        raise ValueError(
            f"Need labels for at least 2 broad cell types with marker genes in the file. Not recognised: {unknown}"
        )
    rows = []
    for cluster, label in pairs.sort_values("cluster").itertuples(index=False):
        cell_type = matched[label]
        row = {"cluster": cluster, "label": label, "read_as": cell_type or "", "cells": int(sizes[cluster])}
        if cell_type is None:
            row |= {"verdict": "not evaluated", "note": "label not recognised; add it with --label-map"}
        elif sizes[cluster] < MIN_CELLS:
            row |= {"verdict": "not evaluated", "note": f"only {sizes[cluster]} cells; needs {MIN_CELLS}"}
        elif cell_type not in panel_genes:
            note = f"fewer than {MIN_PANEL_GENES} {cell_type} marker genes in the file"
            row |= {"verdict": "not evaluated", "note": note}
        else:
            row |= audit_cluster(cell_type, {name: scaled.loc[genes, cluster] for name, genes in panel_genes.items()})
            if row["closest_type"] not in named and row["verdict"] != "supported":
                row["note"] = f"no label in this dataset names {row['closest_type']}"
            for column, name in (("label_markers", cell_type), ("closest_markers", row["closest_type"])):
                highest = scaled.loc[panel_genes[name], cluster].nlargest(5)
                row[column] = ", ".join(f"{gene} {level:.2f}" for gene, level in highest.items())
        rows.append(row)
    not_compared = sorted(set(load_panels()["cell_type"]) - set(panel_genes))
    return pd.DataFrame(rows, columns=COLUMNS).astype(object).fillna(""), not_compared


def simulate_counts(design: pd.DataFrame, cells: int = 30) -> ad.AnnData:
    markers = load_panels().groupby("cell_type").head(PANEL_SIZE)
    markers = markers[markers["cell_type"].isin(design["simulated_type"])]
    rates = np.where(markers["cell_type"].to_numpy() == design["simulated_type"].to_numpy()[:, None], 5.0, 0.2)
    counts = np.random.default_rng(0).poisson(np.repeat(rates, cells, axis=0))
    obs = design.loc[design.index.repeat(cells), ["cluster", "label"]].astype(str)
    obs.index = [f"cell{i}" for i in range(len(obs))]
    return ad.AnnData(csr_matrix(counts), obs=obs, var=pd.DataFrame(index=markers["symbol"].to_numpy()))


def write_outputs(result: pd.DataFrame, not_compared: list[str], args: argparse.Namespace) -> None:
    (args.output / "tables").mkdir(parents=True, exist_ok=True)
    version = skill_version(__file__)
    summary = {verdict: int((result["verdict"] == verdict).sum()) for verdict in VERDICTS}
    table_path = args.output / "tables" / "label_audit.csv"
    result.to_csv(table_path, index=False, lineterminator="\n")

    columns = [name for name in COLUMNS if name not in ("read_as", "cells")]
    escaped = result[columns].astype(str).apply(lambda column: column.str.replace("|", r"\|", regex=False))
    lines = [
        generate_report_header(
            "scRNA Label Audit",
            "scrna-label-audit",
            version,
            [args.input] if args.input else None,
            {"Mode": "Synthetic demo data"} if args.demo else None,
        ),
        ", ".join(f"**{count}** {verdict}" for verdict, count in summary.items()),
        "",
        "| Cluster | Label | Verdict | Score | Closest other type | Label's top markers | Other type's top markers | Note |",
        "|---|---|---|---|---|---|---|---|",
        *("| " + " | ".join(row) + " |" for row in escaped.itertuples(index=False)),
        "",
        f"Cell types not compared, because this file has too few of their marker genes: {', '.join(not_compared) or 'none'}.",
        "",
        "## How to read this",
        "",
        "Each label is compared with the other type whose marker genes compete with it most. "
        "The score is near 1 when the label's markers are clearly higher and near 0 when the other type's are. "
        "The number after each gene is its level, where 1 is the cluster in this dataset that has the most of it, even if that is little.",
        "",
        "- **supported** (above 0.5): the label fits better than every other type.",
        "- **unsure**: another type fits slightly better, but the genes do not clearly separate the two.",
        "- **check** (0.05 or less): another type fits clearly better. Compare the marker genes before changing anything.",
        "- **not evaluated**: the check could not run, for the reason in the note.",
        "",
        "Only broad cell types are checked: `CD4 T cells` is read as `T/NK cell`. A verdict is a prompt to look again, not a new label.",
        generate_report_footer(),
    ]
    (args.output / "report.md").write_text("\n".join(lines), encoding="utf-8")
    write_result_json(
        args.output,
        "scrna-label-audit",
        version,
        summary,
        {"clusters": result.to_dict("records"), "types_not_compared": not_compared},
        input_checksum=sha256_file(args.input) if args.input else "",
        datasets=[ATLAS],
    )

    command: list[str | ReproPath] = ["--demo"] if args.demo else ["--input", ReproPath(args.input.resolve())]
    for flag, value in (("--label-key", args.label_key), ("--cluster-key", args.cluster_key), ("--layer", args.layer)):
        if value and not args.demo:
            command += [flag, value]
    if args.label_map and not args.demo:
        command += ["--label-map", ReproPath(args.label_map.resolve())]
    command += ["--output", ReproPath(args.output, "output_dir")]
    script = Path("skills/scrna-label-audit/scrna_label_audit.py")
    write_portable_commands_sh(args.output, ReproCommand(script, command), repo_root=_PROJECT_ROOT)
    write_environment_yml(args.output, "clawbio-scrna-label-audit", ["anndata>=0.13", "pandas>=3.1.1", "scipy>=1.18.1"])
    write_checksums([args.output / "report.md", args.output / "result.json", table_path], args.output, args.output)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help=".h5ad file with raw counts and cluster labels")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--demo", action="store_true", help="run on simulated clusters")
    parser.add_argument("--label-key", help="obs column with the cell-type labels")
    parser.add_argument("--cluster-key", help="obs column with the clusters (default: the label column)")
    parser.add_argument(
        "--label-map", type=Path, help="CSV with columns label,cell_type for labels the skill does not know"
    )
    parser.add_argument("--layer", help="layer with raw counts (default: .raw if present, else .X)")
    args = parser.parse_args(argv)
    if not args.demo and not (args.input and args.label_key):
        parser.error("--input and --label-key are required unless --demo is used")
    if args.output.exists() and any(args.output.iterdir()):
        print(f"WARNING: {args.output} is not empty; files may be overwritten", file=sys.stderr)
    try:
        if args.demo:
            args.input = None
            adata = simulate_counts(pd.read_csv(SKILL_DIR / "examples" / "synthetic_demo_clusters.csv"))
            result, not_compared = audit_labels(adata, "label", "cluster")
        else:
            label_map = load_label_map(args.label_map) if args.label_map else None
            result, not_compared = audit_labels(
                ad.read_h5ad(args.input), args.label_key, args.cluster_key or args.label_key, label_map, args.layer
            )
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    write_outputs(result, not_compared, args)
    print(f"Wrote {args.output / 'report.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
