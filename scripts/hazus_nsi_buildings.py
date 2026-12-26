#!/usr/bin/env python3
"""
Rebuild the delivered Hazus-NSI mapped-buildings file from the public National Structure Inventory (NSI 2022, Florida).

``data/inputs/hazus_nsi/hazus_nsi_mapped_buildings.csv`` (692 MB) is the NSI 2022 Florida inventory, row for row, plus a Hazus wind
building type per building. The mapping code was not delivered, so the rule below is inferred from the file.
It reproduces all 8,373,586 types, coordinates and values, so the file does not need to be deposited.

**The rule** (from the NSI fields ``bldgtype``, ``occtype``, ``num_story`` and the four population fields):
  H  manufactured      MH94HUD-III
  W  wood              multi-unit WMUH1/2/3 (1, 2, 3+ stories), otherwise WSF1/WSF2 (1, 2+ stories)
  M  masonry           residential: multi-unit MMUH1/2/3, otherwise MSF1/MSF2
                       commercial (COM*): MECBL/MECBM (1-2, 3+ stories); industrial (IND*): MLRI; all others: UNKNOWN
  C  concrete          residential CERB*, otherwise CECB*;  L/M/H = 1-2, 3-5, 6+ stories
  S  steel             residential SERB*, otherwise SECB*;  same height classes
  multi-unit           occupancy RES3*, or total NSI population (under and over 65, day plus night) above 8

Source (760 MB zip, 2.3 GB unpacked; dated 2022-09-30):
  https://nsi.sec.usace.army.mil/downloads/nsi_2022/nsi_2022_12.gpkg.zip
  SHA-256 of the zip: d4a967872879e17e2aebcc602d2f5ff07eb200ee0d493e184685d0b5f5bb10a5
The live NSI API serves a later edition with different buildings and values, so it cannot be used.

Usage:
  python scripts/hazus_nsi_buildings.py --gpkg nsi_2022_12.gpkg --out data/inputs/hazus_nsi/hazus_nsi_mapped_buildings.csv
  python scripts/hazus_nsi_buildings.py --gpkg nsi_2022_12.gpkg --check data/inputs/hazus_nsi/hazus_nsi_mapped_buildings.csv
"""
from __future__ import annotations

import argparse
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd

COLUMNS = ["x", "y", "occtype", "bldgtype", "val_struct", "val_cont", "grnd_elv_m", "hazus_type"]   # the delivered file's columns
POPULATION = ["pop2amu65", "pop2amo65", "pop2pmu65", "pop2pmo65"]
MULTI_UNIT_POPULATION = 8          # total population above this makes a building multi-unit


def read_nsi(gpkg: Path) -> pd.DataFrame:
    """NSI buildings in file order (a GeoPackage is an SQLite database, so no GIS library is needed)."""
    fields = [c for c in COLUMNS if c != "hazus_type"] + ["num_story", *POPULATION]
    with sqlite3.connect(f"file:{Path(gpkg).resolve()}?mode=ro", uri=True) as con:
        return pd.read_sql(f"SELECT {', '.join(fields)} FROM nsi ORDER BY fid", con)


def hazus_types(nsi: pd.DataFrame) -> np.ndarray:
    """Hazus wind building type of each NSI building (the rule in the module docstring)."""
    material, occupancy, stories = nsi["bldgtype"], nsi["occtype"], nsi["num_story"].to_numpy()
    residential = occupancy.str.startswith("RES").to_numpy()
    commercial = occupancy.str.startswith("COM").to_numpy()
    industrial = occupancy.str.startswith("IND").to_numpy()
    multi = occupancy.str.startswith("RES3").to_numpy() | (nsi[POPULATION].sum(axis=1).to_numpy() > MULTI_UNIT_POPULATION)

    height = np.select([stories <= 2, stories <= 5], ["L", "M"], "H").astype(object)
    units = np.clip(stories, 1, 3).astype(int).astype(str).astype(object)      # 1, 2, 3+ stories
    single = np.clip(stories, 1, 2).astype(int).astype(str).astype(object)     # 1, 2+ stories

    wood = np.where(multi, "WMUH" + units, "WSF" + single)
    masonry = np.select(
        [residential & multi, residential, commercial, industrial],
        ["MMUH" + units, "MSF" + single, np.where(stories <= 2, "MECBL", "MECBM"), "MLRI"], "UNKNOWN")
    concrete = np.where(residential, "CERB", "CECB").astype(object) + height
    steel = np.where(residential, "SERB", "SECB").astype(object) + height

    out = np.select([material == k for k in "HWMCS"], ["MH94HUD-III", wood, masonry, concrete, steel], "")
    if (out == "").any():
        raise ValueError(f"unmapped NSI materials: {sorted(set(material[out == '']))}")
    return out


def check(built: pd.DataFrame, path: Path) -> None:
    """Stop unless ``built`` matches the delivered file row for row."""
    ref = pd.read_csv(path)
    if list(ref.columns) != COLUMNS or len(ref) != len(built):
        raise SystemExit(f"FAIL: {path} has {len(ref)} rows, rebuilt {len(built)}")
    for c in COLUMNS:
        a, b = built[c].to_numpy(), ref[c].to_numpy()
        bad = ~np.isclose(a, b, rtol=0, atol=1e-9, equal_nan=True) if a.dtype.kind == "f" else a != b
        print(f"{c:11s} {int(bad.sum())} of {len(ref)} rows differ")
        if bad.any():
            raise SystemExit(f"FAIL: column {c} does not match")
    print("OK: the rebuilt file matches")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gpkg", type=Path, required=True, help="unpacked nsi_2022_12.gpkg")
    ap.add_argument("--out", type=Path, help="write the mapped-buildings CSV here (never overwrites)")
    ap.add_argument("--check", type=Path, help="compare with an existing mapped-buildings CSV")
    args = ap.parse_args()
    if not (args.out or args.check):
        ap.error("give --out and/or --check")
    if args.out and args.out.exists():
        ap.error(f"{args.out} exists; move it aside first")
    nsi = read_nsi(args.gpkg)
    built = nsi.assign(hazus_type=hazus_types(nsi))[COLUMNS]
    print(f"{len(built)} buildings; {(built.hazus_type == 'UNKNOWN').sum()} UNKNOWN")
    if args.check:
        check(built, args.check)
    if args.out:
        built.to_csv(args.out, index=False)
        print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
