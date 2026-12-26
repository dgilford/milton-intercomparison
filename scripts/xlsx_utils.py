"""Read a simple .xlsx sheet with the standard library only (the environment has no openpyxl)."""
from __future__ import annotations

import zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path


def _col_to_index(col: str) -> int:
    idx = 0
    for ch in col:
        if not ch.isalpha():
            break
        idx = idx * 26 + (ord(ch.upper()) - 64)
    return idx - 1


def _cell_ref_to_rc(ref: str) -> tuple[int, int]:
    col = "".join([c for c in ref if c.isalpha()])
    row = "".join([c for c in ref if c.isdigit()])
    return int(row) - 1, _col_to_index(col)


def _read_shared_strings(z: zipfile.ZipFile) -> list[str]:
    try:
        xml = z.read("xl/sharedStrings.xml")
    except KeyError:
        return []
    root = ET.fromstring(xml)
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    strings: list[str] = []
    for si in root.findall("m:si", ns):
        texts = [(t.text or "") for t in si.findall(".//m:t", ns)]
        strings.append("".join(texts))
    return strings


def _sheet_name_to_xml_path(z: zipfile.ZipFile) -> dict[str, str]:
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    rel_ns = {"r": "http://schemas.openxmlformats.org/package/2006/relationships"}

    sheets: list[tuple[str, str]] = []
    for s in wb.findall("m:sheets/m:sheet", ns):
        rel_id = s.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
        sheets.append((s.get("name"), rel_id))

    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    relmap = {r.get("Id"): r.get("Target") for r in rels.findall("r:Relationship", rel_ns)}

    out: dict[str, str] = {}
    for name, rel_id in sheets:
        target = relmap.get(rel_id)
        if not target:
            continue
        out[name] = "xl/" + target.lstrip("/")
    return out


def read_xlsx_sheet(
    path: Path,
    sheet_name: str,
    *,
    max_rows: int = 250,
    max_cols: int = 80,
) -> list[list[str]]:
    """
    Minimal XLSX reader for simple tables without adding a pandas/openpyxl dependency.

    Notes:
    - Returns a rectangular `list[list[str]]` grid of string values.
    - Supports shared string tables (`t="s"`). Other cell types are returned as raw text.
    """
    with zipfile.ZipFile(path) as z:
        shared_strings = _read_shared_strings(z)
        sheet_map = _sheet_name_to_xml_path(z)
        if sheet_name not in sheet_map:
            raise KeyError(f"Sheet {sheet_name!r} not found; available: {sorted(sheet_map)}")

        root = ET.fromstring(z.read(sheet_map[sheet_name]))
        ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}

        grid: dict[tuple[int, int], str] = defaultdict(str)
        max_r = 0
        max_c = 0
        for row in root.findall(".//m:sheetData/m:row", ns):
            for c in row.findall("m:c", ns):
                ref = c.get("r")
                if not ref:
                    continue
                r, cc = _cell_ref_to_rc(ref)
                t = c.get("t")
                v = c.find("m:v", ns)
                if v is None:
                    continue
                val = v.text or ""
                if t == "s":
                    val = shared_strings[int(val)]   # an index into the shared strings, never a value itself
                grid[(r, cc)] = val
                max_r = max(max_r, r)
                max_c = max(max_c, cc)

        if max_r >= max_rows or max_c >= max_cols:
            raise ValueError(f"{path} sheet {sheet_name!r} is {max_r + 1} × {max_c + 1} cells, over the limit of "
                             f"{max_rows} × {max_cols}; raise max_rows or max_cols")
        return [[grid[(r, c)] for c in range(max_c + 1)] for r in range(max_r + 1)]
