"""Box geometry audit.

Definition frozen for the N1p audit (see 00_SOP/protocol.md and the paper's Table 1):
    centre      = geometric centre of all receptor atoms in the Vina receptor PDBQT
    cover_pct   = % of receptor heavy atoms within R_IN_BOX of that centre
    site_d      = distance(centre, centroid of heavy atoms of the crystallographic ligand)
    site_max    = max distance(centre, any heavy atom of that ligand)
    in_box      = site_max <= R_IN_BOX      (strict "site fits the box" test)
"""
from __future__ import annotations

import math

from .io_utils import centroid, dist, is_heavy, parse_pdbqt

R_IN_BOX = 15.0  # Angstrom, frozen for all targets


def box_centre(receptor_pdbqt):
    atoms = parse_pdbqt(receptor_pdbqt)
    if not atoms:
        raise ValueError(f"no atoms parsed from {receptor_pdbqt}")
    return centroid(atoms), atoms


def box_geometry(receptor_pdbqt, site_atoms=None, r_in_box=R_IN_BOX, box_size=None):
    """Compute the four box-geometry numbers.  site_atoms may be None -> 不可判定."""
    c, rec = box_centre(receptor_pdbqt)
    heavy = [a for a in rec if is_heavy(a)]
    inside = [a for a in heavy if dist(a, c) <= r_in_box]
    n_heavy = len(heavy)
    out = {
        "n_receptor_atoms": len(rec),
        "n_receptor_heavy": n_heavy,
        "centre_x": round(c[0], 3), "centre_y": round(c[1], 3), "centre_z": round(c[2], 3),
        "cover_pct": round(100.0 * len(inside) / n_heavy, 2) if n_heavy else None,
        "cover_all_pct": round(100.0 * len(inside) / len(rec), 2) if rec else None,
        "box_size": box_size,
        "r_in_box": r_in_box,
        "site_d": None, "site_max": None, "in_box": None, "site_n_atoms": 0,
        "judgement": None,
    }
    if not site_atoms:
        out["judgement"] = "undefined: no drug-like site ligand"
        return out
    if box_size is not None:
        margin = box_size / 2.0
        inside_box = all(abs(a[k] - c[i]) <= margin for a in site_atoms
                         for i, k in enumerate(("x", "y", "z")))
        out["in_cube"] = bool(inside_box)
    sl = centroid(site_atoms)
    out["site_d"] = round(math.dist(sl, c), 2)
    out["site_max"] = round(max(dist(a, c) for a in site_atoms), 2)
    out["site_n_atoms"] = len(site_atoms)
    out["in_box"] = bool(out["site_max"] <= r_in_box)
    out["judgement"] = classify(out["cover_pct"], out["site_d"], out["site_max"], r_in_box)
    return out


def classify(cover_pct, site_d, site_max, r_in_box=R_IN_BOX):
    flags = []
    if cover_pct is not None and cover_pct < 30:
        flags.append("box covers only a local patch (<30%)")
    if cover_pct is not None and cover_pct > 70:
        flags.append("box is small relative to the receptor (>70% inside)")
    if site_d is not None and site_d > r_in_box:
        flags.append("site centroid outside the 15 A sphere")
    if site_max is not None and site_max > r_in_box:
        flags.append("site clipped by the 15 A sphere")
    if not flags:
        return "ok"
    return "warn: " + "; ".join(flags)
