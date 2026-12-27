#!/usr/bin/env python3
"""Rebuild marker_panels.csv from the Human Protein Atlas table rna_single_cell_type.tsv.

Download: https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

MIN_NCPM = 10
MIN_LOG2_FOLD = 1
# Antibody genes: B cells have them too, and the V, D and J segments differ between clones.
ANTIBODY_GENES = r"IG[HKL]"

ATLAS_TYPES = {
    "T/NK cell": ["t-cells", "nk-cells", "innate lymphoid cells"],
    "B cell": ["b-cells"],
    "plasma cell": ["plasma cells"],
    "myeloid cell": ["monocytes", "macrophages", "kupffer cells", "cdcs", "microglia", "neutrophils"],
    "mast cell/basophil": ["mast cells", "basophils"],
    "erythroid cell": ["erythrocytes", "erythrocyte progenitors"],
    "platelet/megakaryocyte": ["megakaryocytes", "platelets"],
    "endothelial cell": ["vascular endothelial cells", "lymphatic endothelial cells"],
    "fibroblast": ["fibroblasts", "fibro-adipogenic progenitors"],
    "pericyte/smooth muscle": ["pericytes", "smooth muscle cells", "vascular smooth muscle cells"],
    "skeletal muscle": ["myonuclei"],
    "adipocyte": ["adipocytes"],
    "cardiomyocyte": ["cardiomyocytes"],
    "mesothelial cell": ["mesothelial cells"],
    "hepatocyte": ["hepatocytes"],
    "cholangiocyte": ["cholangiocytes"],
    "pancreatic acinar cell": ["pancreatic acinar cells"],
    "pancreatic duct cell": ["pancreatic duct cells"],
    "pancreatic islet cell": ["pancreatic islet cells"],
    "proximal tubule cell": ["proximal tubule cells"],
    "loop of Henle/distal tubule": ["loop of henle epithelial cells", "distal convoluted tubule cells"],
    "collecting duct cell": ["renal collecting duct principal cells", "renal collecting duct intercalated cells"],
    "podocyte": ["podocytes"],
    "keratinocyte": ["basal keratinocytes", "suprabasal keratinocytes"],
    "melanocyte": ["melanocytes"],
    "alveolar type 1": ["alveolar cells type 1"],
    "alveolar type 2": ["alveolar cells type 2"],
    "airway secretory cell": ["respiratory secretory cells"],
    "airway ciliated cell": ["respiratory ciliated cells"],
    "enterocyte": ["enterocytes", "colonocytes"],
    "intestinal stem cell": ["enteric stem cells", "enteric transient amplifying cells"],
    "goblet cell": ["goblet cells"],
    "enteroendocrine cell": ["enteroendocrine cells"],
    "rod photoreceptor": ["rod photoreceptor cells"],
    "cone photoreceptor": ["cone photoreceptor cells"],
    "retinal bipolar cell": ["retinal bipolar cells"],
    "amacrine cell": ["retinal amacrine cells"],
    "retinal horizontal cell": ["retinal horizontal cells"],
    "retinal ganglion cell": ["retinal ganglion cells"],
    "astrocyte/Müller glia": ["müller glia", "astrocytes"],
    "neuron": ["brain excitatory neurons", "brain inhibitory neurons"],
    "oligodendrocyte": ["oligodendrocytes"],
    "oligodendrocyte precursor cell": ["oligodendrocyte progenitor cells"],
    "Schwann cell": ["schwann cells"],
    "prostate luminal cell": ["prostatic glandular cells"],
}


def build_panels(atlas: pd.DataFrame) -> pd.DataFrame:
    """Assign each specific gene to the one cell type where it is at least 2-fold highest."""
    levels = atlas.pivot(index="Gene", columns="Cell type", values="nCPM")
    levels = pd.DataFrame({name: levels[types].mean(axis=1) for name, types in ATLAS_TYPES.items()})
    ranked = np.sort(levels.to_numpy(), axis=1)
    panels = pd.DataFrame(
        {
            "gene_id": levels.index,
            "symbol": atlas.drop_duplicates("Gene").set_index("Gene")["Gene name"].loc[levels.index].to_numpy(),
            "cell_type": levels.idxmax(axis=1).to_numpy(),
            "log2_fold": np.log2((ranked[:, -1] + 1) / (ranked[:, -2] + 1)).round(4),
        }
    )
    specific = (ranked[:, -1] >= MIN_NCPM) & (panels["log2_fold"] >= MIN_LOG2_FOLD)
    specific &= ~panels["symbol"].str.match(ANTIBODY_GENES)
    return panels[specific].sort_values(["cell_type", "log2_fold", "gene_id"], ascending=[True, False, True])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atlas_tsv", type=Path)
    args = parser.parse_args()
    panels = build_panels(pd.read_csv(args.atlas_tsv, sep="\t"))
    panels.to_csv(Path(__file__).with_name("marker_panels.csv"), index=False, lineterminator="\n")


if __name__ == "__main__":
    main()
