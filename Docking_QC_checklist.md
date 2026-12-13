# Docking QC checklist (one page)

Use this before reporting a docking result. Every item can be checked from files you already have.

## 1. Search box

- [ ] **Where is the box?** Report the centre in coordinates and how it was defined
      (receptor geometric centre, a residue, a co-crystal ligand, a predicted pocket).
- [ ] **What does it contain?** Report the fraction of receptor heavy atoms inside the box
      and, if a crystal or reference ligand exists, the fraction of its atoms inside the box.
- [ ] **How big is it?** Report the box edge lengths and volume. A 30 Å cube is 27,000 Å³,
      roughly 2.5× a 22 Å cube.
- [ ] If the site is unknown, say **site undeterminable**; do not present the centroid box
      as a validated site definition.

## 2. Pose validity, not just score plausibility

- [ ] Report top-1 RMSD to the reference ligand, and the best RMSD over all returned modes.
- [ ] Distinguish **ranking failure** (correct pose present but not ranked first) from
      **sampling failure** (no mode within threshold).
- [ ] Run a geometry sanity check (PoseBusters or equivalent) and state that it does not
      test whether the pose is correct.

## 3. Positive control

- [ ] Re-dock the co-crystal ligand and report the ligand identity used, the RMSD cut-off,
      and whether symmetry-corrected RMSD was used.
- [ ] If the prepared ligand differs from the deposited ligand (salt, protonation, missing
      atoms), report the control as **not assessable** rather than quoting an RMSD.

## 4. Score interpretation

- [ ] Do not read a passing score as evidence of a correct pose. Report the joint outcome:
      score passed and pose within threshold, score passed and pose outside, etc.
- [ ] State the score threshold, the RMSD threshold and the denominator.

## 5. Reporting

- [ ] Software and version, scoring function, exhaustiveness, number of modes, seed, CPU/GPU.
- [ ] Receptor preparation: protonation, charges, waters, metals, cofactors.
- [ ] Ligand preparation: tautomer, protonation, conformers, stereochemistry.
