"""Export one row per AnnData observation, including only available coordinates."""
import csv
import re

import numpy as np


def write_cell_table(obj, path):
    cells = obj.obs.copy()
    # Keep external metadata unambiguously separate from the workbench join key and coordinates.
    for name in list(cells.columns):
        if name == "cell_id" or re.fullmatch(r"UMAP\d+", name):
            preserved = "source_" + name
            while preserved in cells.columns:
                preserved = "source_" + preserved
            cells.rename(columns={name: preserved}, inplace=True)
    if "X_umap" in obj.obsm:
        coords = np.asarray(obj.obsm["X_umap"])
        for dim in range(coords.shape[1]):
            cells[f"UMAP{dim + 1}"] = coords[:, dim]
    cells.to_csv(path, sep="\t", index_label="cell_id", encoding="utf-8")


def has_umap_coordinates(path):
    if not path.is_file():
        return False
    with path.open(encoding="utf-8-sig", newline="") as stream:
        columns = next(csv.reader(stream, delimiter="\t"), [])
    return {"cell_id", "UMAP1", "UMAP2"} <= set(columns)
