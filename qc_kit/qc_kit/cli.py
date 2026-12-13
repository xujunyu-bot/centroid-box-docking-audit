"""Command line interface: `qc-kit run` and `qc-kit selftest`.

`qc-kit run --cases cases.csv --out out_dir`
    one row per case: box geometry, assembly audit, optional positive control.
`qc-kit selftest --cases cases.csv --expected expected.csv --out out_dir`
    runs the cases and compares the frozen numeric expectations; exit code 0 when
    every comparison is within tolerance.

Paths in cases.csv may be absolute or relative to $QC_KIT_DATA (default: repo root
of the audit project); this keeps large receptors out of the package.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path

from .box_geometry import box_geometry
from .assembly_audit import assembly_audit
from .positive_control import positive_control
from .io_utils import parse_pdb, select_site

TOL = 0.05  # Angstrom / percentage points accepted in selftest


def _resolve(p, base):
    if not p:
        return None
    p = Path(p)
    if p.is_absolute():
        return p
    return Path(base) / p


def load_cases(path, base=None):
    base = base or os.environ.get("QC_KIT_DATA", os.getcwd())
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))
    out = []
    for r in rows:
        rr = dict(r)
        for k in ("receptor", "source_pdb", "site_pdb", "pose", "pose_ref"):
            rr[k] = _resolve(r.get(k, ""), base)
        out.append(rr)
    return out


def run_case(case):
    receptor = case["receptor"]
    source_pdb = case["source_pdb"]
    site_pdb = case["site_pdb"]
    resnames = [s for s in (case.get("site_resname") or "").split(";") if s and s != "NA"]
    chain = case.get("site_chain") or None
    resid = case.get("site_resid") or None
    site_atoms = None
    if site_pdb and resnames:
        site_atoms = select_site(parse_pdb(site_pdb), resnames, chain=chain, resid=resid)
        if not site_atoms and resid:
            site_atoms = select_site(parse_pdb(site_pdb), resnames, chain=chain)
    box_size = float(case["box_size"]) if case.get("box_size") else None

    geo = box_geometry(receptor, site_atoms, box_size=box_size)
    asm = assembly_audit(source_pdb, receptor, site_atoms) if source_pdb else {}
    pc = {}
    if case.get("pose"):
        pc = positive_control(receptor, case.get("pose_ref"), case.get("pose"))

    row = {
        "case_id": case["case_id"],
        "gene": case.get("gene", ""),
        "pdb_id": case.get("pdb_id", case["case_id"]),
        "n_receptor_atoms": geo["n_receptor_atoms"],
        "n_receptor_heavy": geo["n_receptor_heavy"],
        "centre_x": geo["centre_x"], "centre_y": geo["centre_y"], "centre_z": geo["centre_z"],
        "cover_pct": geo["cover_pct"], "cover_all_pct": geo["cover_all_pct"],
        "site_n_atoms": geo["site_n_atoms"],
        "site_d": geo["site_d"], "site_max": geo["site_max"], "in_box": geo["in_box"],
        "geometry_judgement": geo["judgement"],
        "assembly": asm.get("assembly"),
        "chains_in_file": asm.get("chains_in_file"),
        "interface_cut": asm.get("interface_cut"),
        "assembly_judgement": asm.get("judgement"),
        "pc_rmsd": pc.get("pc_rmsd"), "pc_pass": pc.get("pass"), "pc_note": pc.get("note"),
    }
    return row


FIELDS = ["case_id", "gene", "pdb_id", "n_receptor_atoms", "n_receptor_heavy",
          "centre_x", "centre_y", "centre_z", "cover_pct", "cover_all_pct",
          "site_n_atoms", "site_d", "site_max", "in_box", "geometry_judgement",
          "assembly", "chains_in_file", "interface_cut", "assembly_judgement",
          "pc_rmsd", "pc_pass", "pc_note"]


def _fmt(v):
    if isinstance(v, bool):
        return "TRUE" if v else "FALSE"
    return "" if v is None else v


def cmd_run(args):
    cases = load_cases(args.cases)
    rows = [run_case(c) for c in cases]
    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)
    csv_path = outdir / "qc_summary.csv"
    with open(csv_path, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: _fmt(r.get(k)) for k in FIELDS})
    if args.json:
        with open(outdir / "qc_summary.json", "w", encoding="utf-8") as fh:
            json.dump(rows, fh, ensure_ascii=False, indent=1)
    print(f"cases: {len(rows)}  ->  {csv_path}")
    return 0


def _close(a, b, tol=TOL):
    if a in (None, "", "NA", "nan") and b in (None, "", "NA", "nan"):
        return True
    try:
        return abs(float(a) - float(b)) <= tol
    except (TypeError, ValueError):
        return str(a).strip().lower() == str(b).strip().lower()


def cmd_selftest(args):
    cases = load_cases(args.cases)
    rows = {c["case_id"]: run_case(c) for c in cases}
    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)
    with open(args.expected, "r", encoding="utf-8-sig", newline="") as fh:
        exp = list(csv.DictReader(fh))
    keys = [k for k in exp[0].keys() if k not in ("case_id", "gene", "pdb_id")] if exp else []
    n_ok = n_bad = 0
    lines = []
    with open(outdir / "qc_summary.csv", "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for r in rows.values():
            w.writerow({k: _fmt(r.get(k)) for k in FIELDS})
    alias = {"cover_heavy_pct": "cover_pct", "site_d_centroid_A": "site_d",
             "site_max_A": "site_max", "in_box_15A": "in_box",
             "cover_all_pct": "cover_all_pct"}
    for e in exp:
        cid = e["case_id"]
        got = rows.get(cid)
        if got is None:
            n_bad += 1
            lines.append(f"[FAIL] {cid}: case missing from run")
            continue
        bad = []
        for k in keys:
            gk = alias.get(k, k)
            gv = got.get(gk)
            if k in ("in_box", "in_box_15A"):
                empty = gv in (None, "") and str(e[k]).strip() in ("", "NA")
                if not empty and str(gv).upper() != str(e[k]).upper():
                    bad.append(k)
            elif not _close(gv, e[k]):
                bad.append(k)
        if bad:
            n_bad += 1
            detail = "; ".join(f"{k}: got {got.get(alias.get(k, k))!r} vs expected {e[k]!r}" for k in bad)
            lines.append(f"[FAIL] {cid}: {detail}")
        else:
            n_ok += 1
            lines.append(f"[ OK ] {cid}")
    print("\n".join(lines))
    print(f"\nselftest: {n_ok} ok, {n_bad} failed  (tolerance {TOL})")
    return 0 if n_bad == 0 else 1


def main(argv=None):
    ap = argparse.ArgumentParser(prog="qc-kit", description="docking QC kit (box geometry, pose RMSD, assembly, positive control)")
    ap.add_argument("--version", action="version", version="qc_kit 0.1.0")
    sub = ap.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("run", help="run every case in cases.csv")
    r.add_argument("--cases", required=True)
    r.add_argument("--out", default="qc_out")
    r.add_argument("--json", action="store_true")
    r.set_defaults(func=cmd_run)

    s = sub.add_parser("selftest", help="run cases and compare with frozen expectations")
    s.add_argument("--cases", required=True)
    s.add_argument("--expected", required=True)
    s.add_argument("--out", default="qc_out")
    s.set_defaults(func=cmd_selftest)

    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
