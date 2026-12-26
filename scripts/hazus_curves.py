#!/usr/bin/env python3
"""
Extract Hazus 6.1 wind building-loss curves, as PhysRisk packages them, into a small CSV.

Source: ``HazusWindDamFunctions_Hazus61.xlsx`` (public; PhysRisk's copy, staged git-ignored in
``data/inputs/hazus_nsi/``):
    https://os-climate-physical-risk.s3.amazonaws.com/vulnerability/HazusWindDamFunctions_Hazus61.xlsx

What it takes from the workbook:
  * sheet ``huListOfWindBldgTypes``: wbID -> Hazus specific building type (``sbtName``);
  * sheet ``huDamLossFun``: loss ratio at 3-s gusts WS50 ... WS250 mph, one row per
    (wbID, terrain, damage/loss measure). Only DamLossDescID 5 (Building Loss) is used.

Each building type has several wbIDs (wind-characteristic variants: roof shape, shutters, ...) and five
terrains (TERRAINID 1-5). The output has, per type:
  * ``terrain_id`` 1-5: the mean over the type's wbIDs on that terrain;
  * ``terrain_id`` 0: the mean over all five terrains, PhysRisk's default and the curve the model uses.
Values are unrounded (PhysRisk >= 1.10 rounds its stored curves to two decimals).

The workbook is ~0.5 GB of XML once unzipped, so it is streamed with the standard library rather than
loaded with openpyxl. Takes about a minute. Needs only numpy and pandas (no other repo code).

Usage:
    python scripts/hazus_curves.py data/inputs/hazus_nsi/HazusWindDamFunctions_Hazus61.xlsx \\
        --out data/outputs/hazus_nsi/hazus_wind_building_loss_curves.csv
"""
from __future__ import annotations

import argparse
import zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from typing import Iterator

import numpy as np
import pandas as pd

BUILDING_LOSS_ID = "5"  # DamLossDescID for "Building Loss"
TERRAIN_MEAN = 0        # terrain_id written for the mean over the five terrains
XL = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL_ID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"


# --------------------------------------------------------------------------------------------------
# Reading the .xlsx (a zip of XML files)
# --------------------------------------------------------------------------------------------------

def sheet_paths(z: zipfile.ZipFile) -> dict[str, str]:
    """Sheet name -> path of its XML inside the archive."""
    workbook = ET.fromstring(z.read("xl/workbook.xml"))
    rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
    return {s.get("name"): "xl/" + rels[s.get(REL_ID)].lstrip("/") for s in workbook.iter(XL + "sheet")}


def shared_strings(z: zipfile.ZipFile) -> list[str]:
    """Text cells are stored once here and referenced by index."""
    root = ET.fromstring(z.read("xl/sharedStrings.xml"))
    return ["".join(t.text or "" for t in si.iter(XL + "t")) for si in root.findall(XL + "si")]


def iter_records(z: zipfile.ZipFile, xml_path: str, strings: list[str]) -> Iterator[dict[str, str]]:
    """Stream a worksheet whose first row is a header, one dict per complete row."""
    header: list[str] | None = None
    with z.open(xml_path) as f:
        for _, el in ET.iterparse(f, events=("end",)):
            if el.tag != XL + "row":
                continue
            row = []
            for cell in el.findall(XL + "c"):
                v = cell.find(XL + "v")
                text = v.text if v is not None else ""
                row.append(strings[int(text)] if cell.get("t") == "s" else text)
            el.clear()
            if header is None:
                header = row
            elif len(row) == len(header):
                yield dict(zip(header, row))


# --------------------------------------------------------------------------------------------------
# Curves
# --------------------------------------------------------------------------------------------------

def extract_curves(xlsx_path: str) -> pd.DataFrame:
    """Building-loss curve per (Hazus type, terrain), plus the mean over terrains as ``terrain_id`` 0."""
    with zipfile.ZipFile(xlsx_path) as z:
        strings, paths = shared_strings(z), sheet_paths(z)
        type_of_wbid = {r["wbID"]: r["sbtName"].strip()
                        for r in iter_records(z, paths["huListOfWindBldgTypes"], strings)}

        curves = defaultdict(list)  # (Hazus type, terrain) -> one curve per wbID
        ws_cols: list[str] = []
        for r in iter_records(z, paths["huDamLossFun"], strings):
            if r["DamLossDescID"] != BUILDING_LOSS_ID:
                continue
            ws_cols = ws_cols or [c for c in r if c.upper().startswith("WS")]
            curves[(type_of_wbid[r["wbID"]], int(r["TERRAINID"]))].append([float(r[c]) for c in ws_cols])

    by_terrain = pd.DataFrame([{"hazus_type": t, "terrain_id": terrain, "n_wbid": len(c),
                                **dict(zip(ws_cols, np.mean(c, axis=0)))}
                               for (t, terrain), c in sorted(curves.items())])

    # Mean over terrains. Every terrain has the same wbIDs, so this equals the mean over all curves of the type.
    if (by_terrain.groupby("hazus_type")["n_wbid"].nunique() > 1).any():
        raise ValueError("a Hazus type has different numbers of wbIDs on different terrains")
    mean = by_terrain.groupby("hazus_type")[ws_cols].mean().reset_index()
    mean["terrain_id"] = TERRAIN_MEAN
    mean["n_wbid"] = by_terrain.groupby("hazus_type")["n_wbid"].first().to_numpy()

    return pd.concat([mean, by_terrain], ignore_index=True)[["hazus_type", "terrain_id", "n_wbid"] + ws_cols]


def main() -> int:
    ap = argparse.ArgumentParser(description="Extract Hazus 6.1 wind building-loss curves to CSV.")
    ap.add_argument("xlsx", help="HazusWindDamFunctions_Hazus61.xlsx")
    ap.add_argument("--out", default="hazus_wind_building_loss_curves.csv")
    args = ap.parse_args()

    df = extract_curves(args.xlsx)
    df.to_csv(args.out, index=False)
    print(f"{df.hazus_type.nunique()} building types -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
