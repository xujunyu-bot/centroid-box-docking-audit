"""Assembly audit: does the docked receptor contain the interface the pose needs?

The audit's rule: a receptor prepared from a crystal dimer/oligomer must keep the
partner chain that forms the binding site; a monomer truncation can silently delete
the interface, in which case a "site" box has nothing to enclose.

Output flags (kept deliberately simple and verifiable from the PDB ATOM records):
    chains_in_file      distinct chain IDs in the source PDB
    chains_in_receptor  distinct chain IDs in the prepared receptor (PDBQT)
    assembly            'monomer', 'multi-chain', 'truncated'
    interface_cut       True when >=1 chain present in the source PDB but absent in
                        the receptor (potential interface removal)
    judgement           human-readable sentence, plus "undefined" when no site ligand
"""
from __future__ import annotations

from .io_utils import parse_pdb, parse_pdbqt

CONTACT_CUT = 10.0  # Angstrom: removed chain within 10 A of the site could form an interface


def assembly_audit(source_pdb, receptor_pdbqt, site_atoms=None):
    pdb_atoms = parse_pdb(source_pdb)
    rec_atoms = parse_pdbqt(receptor_pdbqt)
    ch_src = sorted({a["chain"] for a in pdb_atoms}) if pdb_atoms else []
    ch_rec = sorted({a["chain"] for a in rec_atoms}) if rec_atoms else []
    out = {
        "chains_in_file": "-".join(ch_src),
        "chains_in_receptor": "-".join(ch_rec),
        "n_chains_file": len(ch_src),
        "n_chains_receptor": len(ch_rec),
        "assembly": None,
        "interface_cut": None,
        "judgement": None,
    }
    removed = [c for c in ch_src if c not in ch_rec]
    out["interface_cut"] = bool(removed) if ch_src else None
    if out["n_chains_file"] <= 1:
        out["assembly"] = "monomer"
    elif not removed:
        out["assembly"] = "multi-chain"
    else:
        out["assembly"] = "truncated"

    if site_atoms and removed:
        near = False
        for a in pdb_atoms:
            if a["chain"] not in removed:
                continue
            for s in site_atoms[:40]:
                d = ((a["x"] - s["x"]) ** 2 + (a["y"] - s["y"]) ** 2 + (a["z"] - s["z"]) ** 2) ** 0.5
                if d <= CONTACT_CUT:
                    near = True
                    break
            if near:
                break
        out["removed_chain_near_site"] = near
        if near:
            out["judgement"] = ("truncated: a crystallographic partner chain was removed and sits "
                                "within 10 A of the site - interface may be deleted")
        else:
            out["judgement"] = "truncated: a partner chain was removed but is >10 A from the site"
    elif out["n_chains_file"] > 1:
        out["judgement"] = f"multi-chain: {out['n_chains_receptor']} of {out['n_chains_file']} chains kept"
    else:
        out["judgement"] = "monomer in the crystallographic file"
    return out
