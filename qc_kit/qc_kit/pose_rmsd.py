"""Pose RMSD without superposition (reference frame of the crystal ligand).

The audit's rule: docked poses and the crystallographic ligand share one coordinate
frame, so RMSD is computed directly on coordinates - never after a Kabsch/Procrustes
alignment, which would hide translations.  Symmetry is handled by a generic-query
substructure match giving the minimal assignment among symmetry-equivalent atoms.

Requires RDKit for the symmetry-aware value; without RDKit only rmsd_raw (same atom
order of the two files) is returned and rmsd_sym is None.
"""
from __future__ import annotations

try:
    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms  # noqa: F401
    from rdkit.Chem.rdMolDescriptors import CalcNumHeavyAtoms  # noqa: F401
    _HAS_RDKIT = True
except Exception:  # pragma: no cover
    _HAS_RDKIT = False


def _strip_h(mol):
    if mol is None:
        return None
    try:
        return Chem.RemoveHs(mol, sanitize=False)
    except Exception:
        return mol


def _read_mol(path):
    p = str(path)
    if p.lower().endswith(".sdf"):
        # OpenBabel/Vina SDFs can carry a path as the title line (spaces) and several
        # models; parse the first block textually instead of via SDMolSupplier.
        with open(p, "r", encoding="utf-8", errors="replace") as fh:
            txt = fh.read()
        first = txt.split("$$$$")[0].rstrip("\r\n")
        return _strip_h(Chem.MolFromMolBlock(first, sanitize=False, removeHs=False))
    if p.lower().endswith(".mol"):
        m = Chem.MolFromMolFile(p, removeHs=True, sanitize=True)
        if m is None:
            m = Chem.MolFromMolFile(p, removeHs=True, sanitize=False)
        return _strip_h(m)
    if p.lower().endswith(".pdbqt"):
        m = Chem.MolFromPDBFile(p, removeHs=True, sanitize=False)
        # PDBQT bond orders are unreliable; generic matching makes them irrelevant.
        return _strip_h(m)
    if p.lower().endswith(".pdb"):
        # MolFromPDBFile rejects HETATM-only ligand extracts; the block reader is lenient.
        with open(p, "r", encoding="utf-8", errors="replace") as fh:
            txt = fh.read()
        return _strip_h(Chem.MolFromPDBBlock(txt, removeHs=False, sanitize=False))
    raise ValueError(f"unsupported pose format: {path}")


def _generic_query(mol):
    params = Chem.AdjustQueryParameters()
    params.makeAtomsGeneric = True
    params.makeBondsGeneric = True
    return Chem.AdjustQueryProperties(mol, params)


def _rmsd(coords_ref, coords_pose):
    n = len(coords_ref)
    s = 0.0
    for a, b in zip(coords_ref, coords_pose):
        s += (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
    return (s / n) ** 0.5


def pose_rmsd(pose_path, ref_path, tol=1e-6):
    """Return dict(rmsd_sym, rmsd_raw, n_atoms, n_matches, method, note)."""
    out = {"rmsd_sym": None, "rmsd_raw": None, "n_atoms": None,
           "n_matches": 0, "method": None, "note": None}
    if not _HAS_RDKIT:
        out["note"] = "RDKit not available: symmetry-aware RMSD not computed"
        return out
    ref = _read_mol(ref_path)
    pose = _read_mol(pose_path)
    if ref is None or pose is None:
        out["note"] = "could not parse one of the molecules (or different molecules)"
        return out
    nref = ref.GetNumAtoms()
    npose = pose.GetNumAtoms()
    out["n_atoms"] = npose
    c_ref = ref.GetConformer()
    c_pose = pose.GetConformer()

    if nref == npose:
        r_ref = [tuple(c_ref.GetAtomPosition(i)) for i in range(nref)]
        r_pose = [tuple(c_pose.GetAtomPosition(i)) for i in range(npose)]
        out["rmsd_raw"] = round(_rmsd(r_ref, r_pose), 3)

    q = _generic_query(ref)
    matches = pose.GetSubstructMatches(q, uniquify=False, maxMatches=5000)
    if matches:
        best = None
        for m in matches:
            rp = [tuple(c_pose.GetAtomPosition(i)) for i in m]
            rr = [tuple(c_ref.GetAtomPosition(i)) for i in range(nref)]
            v = _rmsd(rr, rp)
            if best is None or v < best:
                best = v
        out["rmsd_sym"] = round(best, 3)
        out["n_matches"] = len(matches)
        out["method"] = "generic substructure, no superposition"
    else:
        out["note"] = "no symmetry-consistent match: molecules differ (same-molecule check failed)"
        if out["rmsd_raw"] is None:
            out["method"] = "not computable"
    return out
