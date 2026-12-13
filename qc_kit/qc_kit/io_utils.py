"""Tiny parsers and geometry helpers (no external dependency)."""
from __future__ import annotations

import math

PERIODIC = {
    "H", "HE", "LI", "BE", "B", "C", "N", "O", "F", "NE", "NA", "MG", "AL", "SI",
    "P", "S", "CL", "AR", "K", "CA", "SC", "TI", "V", "CR", "MN", "FE", "CO", "NI",
    "CU", "ZN", "GA", "GE", "AS", "SE", "BR", "KR", "RB", "SR", "Y", "ZR", "NB",
    "MO", "TC", "RU", "RH", "PD", "AG", "CD", "IN", "SN", "SB", "TE", "I", "XE",
    "CS", "BA", "LA", "CE", "PR", "ND", "PM", "SM", "EU", "GD", "TB", "DY", "HO",
    "ER", "TM", "YB", "LU", "HF", "TA", "W", "RE", "OS", "IR", "PT", "AU", "HG",
    "TL", "PB", "BI", "PO", "AT", "RN",
}
WATER = {"HOH", "WAT", "DOD", "H2O"}


def _f(s):
    try:
        return float(s)
    except ValueError:
        return None


def parse_pdbqt(path):
    """Return list of dicts with x,y,z,element,chain,resname,resid,name,record.

    Coordinates are columns 31-54 (0-based 30:54); element is columns 78-79.
    """
    atoms = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            rec = ln[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            x = _f(ln[30:38])
            y = _f(ln[38:46])
            z = _f(ln[46:54])
            if x is None or y is None or z is None:
                continue
            el = ln[76:78].strip().upper() if len(ln) >= 78 else ""
            if not el:
                el = _element_from_name(ln[12:16].strip())
            name = ln[12:16].strip()
            resn = ln[17:20].strip()
            ch = ln[21:22].strip() or "_"
            rid = ln[22:26].strip()
            atoms.append({"x": x, "y": y, "z": z, "element": el, "chain": ch,
                          "resname": resn, "resid": rid, "name": name,
                          "record": rec, "raw": ln.rstrip("\n")})
    return atoms


def parse_pdb(path):
    """Parse a PDB file (ATOM/HETATM) with the same dict layout as parse_pdbqt."""
    atoms = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            rec = ln[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            x = _f(ln[30:38])
            y = _f(ln[38:46])
            z = _f(ln[46:54])
            if x is None:
                continue
            name = ln[12:16].strip()
            el = ln[76:78].strip().upper() if len(ln) >= 78 else ""
            if el not in PERIODIC:
                el = _element_from_name(name)
            alt = ln[16:17]
            if alt not in (" ", "", "A"):
                continue
            atoms.append({"x": x, "y": y, "z": z, "element": el,
                          "chain": ln[21:22].strip() or "_",
                          "resname": ln[17:20].strip(),
                          "resid": ln[22:26].strip(), "name": name,
                          "record": rec, "raw": ln.rstrip("\n")})
    return atoms


def _element_from_name(name):
    """Best effort element guess from the PDB atom name."""
    s = "".join(ch for ch in name if ch.isalpha())
    if not s:
        return ""
    s = s.upper()
    if s[:2] in PERIODIC:
        return s[:2]
    if s[:1] in PERIODIC:
        return s[:1]
    return ""


def is_heavy(a):
    return a["element"] not in ("H", "D", "")


def centroid(atoms):
    n = len(atoms)
    if n == 0:
        return None
    return (sum(a["x"] for a in atoms) / n,
            sum(a["y"] for a in atoms) / n,
            sum(a["z"] for a in atoms) / n)


def dist(a, b):
    return math.dist((a["x"], a["y"], a["z"]), b)


def select_site(atoms, resnames, chain=None, resid=None, exclude_water=True):
    """Pick site defining ligand atoms: HETATM of resnames, heavy atoms, not water."""
    want = {r.upper() for r in resnames}
    out = []
    for a in atoms:
        if a["record"] != "HETATM":
            continue
        if a["resname"].upper() not in want:
            continue
        if exclude_water and a["resname"].upper() in WATER:
            continue
        if chain and a["chain"] != chain:
            continue
        if resid and str(a["resid"]).strip() != str(resid).strip():
            continue
        if not is_heavy(a):
            continue
        out.append(a)
    return out
