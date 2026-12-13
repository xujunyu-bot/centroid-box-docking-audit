"""Positive control: can the protocol reproduce the crystallographic pose at all?

Rule frozen in the SOP: re-dock the crystallographic ligand into its own receptor and
compute RMSD to the crystal pose (reference frame, symmetry-aware).  A positive control
above the threshold means the protocol cannot reproduce a known pose on that target,
so any "no hit" conclusion there is uninterpretable.
"""
from __future__ import annotations

from .pose_rmsd import pose_rmsd

PC_THRESHOLD = 2.0  # Angstrom


def positive_control(receptor_pdbqt, cocrystal_ligand, redocked_pose, threshold=PC_THRESHOLD):
    """Return dict(pc_rmsd, pc_threshold, pass, note)."""
    out = {"pc_rmsd": None, "pc_threshold": threshold, "pass": None, "note": None}
    if redocked_pose is None:
        out["note"] = "no re-docked pose supplied: positive control not run"
        return out
    r = pose_rmsd(redocked_pose, cocrystal_ligand)
    val = r.get("rmsd_sym")
    if val is None:
        val = r.get("rmsd_raw")
    out["pc_rmsd"] = val
    if val is None:
        out["note"] = "positive control not computable: " + (r.get("note") or "unknown")
        return out
    out["pass"] = bool(val <= threshold)
    out["method"] = r.get("method")
    if not out["pass"]:
        out["note"] = (f"re-docking RMSD {val:.2f} A > {threshold} A: the protocol cannot "
                       "reproduce a known pose on this target")
    return out
