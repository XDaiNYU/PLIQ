#!/usr/bin/env python3
"""PLIQ ver7 input repair for reference receptors that hold several identical copies of one chain.

Runs N' Poses references such as ``7gbd__1__1.A_2.A__2.E`` were written with both chains on chain A
and both numbered 1..M, so every atom appears twice with the same identity. BINANA keeps only the
first copy; when the ligand sits on the second, the reference shows zero interactions.

Rule (the same one used for the predicted protein): keep the copy whose CA atoms come closest to the
reference ligand. Residue numbering 1..M is kept unchanged. Inputs are never modified; repaired files
go to ``--out-dir/<case>/`` (protein rewritten, ligand copied) with a TSV report.

The same duplication also broke the superposition of the predicted complexes (``superimpose_dock.py``
paired CA atoms by residue number, so the last copy overwrote the others): every predicted model was
superposed onto the LAST copy. When the ligand sits on another copy, the predicted ligand lands in a
symmetry-equivalent pocket ~40 Å away (e.g. 7gb6: ligand RMSD 48.7 Å for all 25 models). With
``--docked-out-dir`` each predicted model that best fits a copy other than the kept one is
re-superposed onto the kept copy with the original method (Kabsch on matched CA 1..M, the same rigid
transform applied to protein + ligand, only x/y/z rewritten). Cases needing no change are symlinked
to the original docked folder, so their files stay byte-identical.

Atoms are assigned to copies by geometry, not by line order: each residue's CA copies define the
slots and every atom joins the nearest CA. Residues present in only some copies are placed by the
nearest CA of a neighbouring residue. Checks reported per case:
  * every atom lies within 8 Å of its own CA (copies not mixed);
  * consecutive residues of the kept copy are bonded (C–N ≤ 2.0 Å) except at chain gaps;
  * the kept copy is the one that superposes on the predicted protein (lowest CA RMSD, model 0);
  * heavy atoms of each copy within 4 Å of the ligand (ligands touching both copies).
"""
from __future__ import annotations

import argparse
import csv
import math
import shutil
from collections import defaultdict
from pathlib import Path


def atoms(path):
    out = []
    for ln in Path(path).read_text().splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            out.append(ln)
    return out


def xyz(ln):
    return float(ln[30:38]), float(ln[38:46]), float(ln[46:54])


def heavy(ln):
    el = ln[76:78].strip().upper()
    name = ln[12:16].strip()
    return not (el == "H" or (not el and name[:1] == "H"))


def split_copies(lines):
    """Return (n_copies, list of atom-line lists per copy, unassigned lines)."""
    res = defaultdict(list)  # (resSeq, iCode, resName) -> line indices, file order
    order = []
    for i, ln in enumerate(lines):
        k = (int(ln[22:26]), ln[26:27], ln[17:20])
        if k not in res:
            order.append(k)
        res[k].append(i)
    ca = {k: [i for i in idx if lines[i][12:16].strip() == "CA"] for k, idx in res.items()}
    n = max((len(v) for v in ca.values()), default=1)
    if n <= 1:
        return 1, [lines], []
    full = {k for k, v in ca.items() if len(v) == n}
    slot_ca = {k: [xyz(lines[i]) for i in ca[k]] for k in full}  # copy slot -> CA position
    nums = sorted({k[0] for k in full})

    def slot_for(point, k):
        if k in slot_ca:
            cands = slot_ca[k]
        else:  # residue missing from some copies: use the nearest fully present neighbour
            near = min(nums, key=lambda r: abs(r - k[0]))
            kk = next(x for x in full if x[0] == near)
            cands = slot_ca[kk]
        d = [math.dist(point, c) for c in cands]
        return d.index(min(d)), min(d)

    copies = [[] for _ in range(n)]
    worst = 0.0
    for k in order:
        for i in res[k]:
            s, d = slot_for(xyz(lines[i]), k)
            if k in slot_ca:
                worst = max(worst, d)
            copies[s].append(lines[i])
    return n, copies, worst


def peptide_breaks(copy):
    c_at, n_at = {}, {}
    for ln in copy:
        r = int(ln[22:26])
        if ln[12:16].strip() == "C":
            c_at[r] = xyz(ln)
        elif ln[12:16].strip() == "N":
            n_at[r] = xyz(ln)
    return sum(1 for r in c_at if r + 1 in n_at and math.dist(c_at[r], n_at[r + 1]) > 2.0)


def ca_rmsd(copy, dock):
    a = {int(l[22:26]): xyz(l) for l in copy if l[12:16].strip() == "CA"}
    b = {int(l[22:26]): xyz(l) for l in dock if l[12:16].strip() == "CA"}
    common = sorted(set(a) & set(b))
    if not common:
        return float("nan"), 0
    return math.sqrt(sum(math.dist(a[r], b[r]) ** 2 for r in common) / len(common)), len(common)


def kabsch_apply(mobile_ca, target_ca, files_in, files_out):
    """Superpose mobile CA onto target CA (matched by resSeq); apply the transform to whole files."""
    import numpy as np

    common = sorted(set(mobile_ca) & set(target_ca))
    P = np.array([mobile_ca[r] for r in common])
    Q = np.array([target_ca[r] for r in common])
    pm, qm = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pm).T @ (Q - qm))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    rmsd = float(np.sqrt((((P - pm) @ R.T + qm - Q) ** 2).sum(1).mean()))
    for fin, fout in zip(files_in, files_out):
        out = []
        for ln in Path(fin).read_text().splitlines():
            if ln.startswith(("ATOM", "HETATM")):
                x = R @ (np.array(xyz(ln)) - pm) + qm
                ln = f"{ln[:30]}{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}{ln[54:]}"
            out.append(ln)
        Path(fout).write_text("\n".join(out) + "\n")
    return rmsd, len(common)


def realign_docked(case, copies, keep, docked_dir, out_dir, n_models):
    """Re-superpose every model that best fits a copy other than ``keep``. Returns per-case stats."""
    src = (Path(docked_dir) / f"posebusters_{case}").resolve()
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    dst = Path(out_dir).resolve() / f"posebusters_{case}"
    copy_ca = [{int(l[22:26]): xyz(l) for l in cp if l[12:16].strip() == "CA"} for cp in copies]
    plan = []
    for k in range(n_models):
        prot = src / f"posebusters_{case}_model_{k}_aligned_protein.pdb"
        if not prot.is_file():
            continue
        dock = atoms(prot)
        rms = [ca_rmsd(cp, dock)[0] for cp in copies]
        plan.append((k, rms, min(range(len(copies)), key=lambda i: rms[i])))
    need = [p for p in plan if p[2] != keep]
    if dst.is_symlink() or dst.exists():
        if dst.is_symlink():
            dst.unlink()
        else:
            shutil.rmtree(dst)
    if not need:
        dst.symlink_to(src.resolve(), target_is_directory=True)
        return {"models_realigned": 0, "models_checked": len(plan)}
    dst.mkdir(parents=True)
    for f in src.iterdir():  # start from byte-identical copies, then overwrite re-aligned models
        shutil.copy2(f, dst / f.name)
    after = []
    for k, rms, best in need:
        names = [f"posebusters_{case}_model_{k}_aligned_{p}.pdb" for p in ("protein", "ligand")]
        dock_ca = {int(l[22:26]): xyz(l) for l in atoms(src / names[0]) if l[12:16].strip() == "CA"}
        r, _ = kabsch_apply(dock_ca, copy_ca[keep], [src / n for n in names], [dst / n for n in names])
        after.append((rms[keep], r))
    return {"models_realigned": len(need), "models_checked": len(plan),
            "rmsd_to_kept_before_max": round(max(b for b, _ in after), 2),
            "rmsd_to_kept_after_max": round(max(x for _, x in after), 2)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref-dir", required=True, help="references root: <case>/<case>_protein_renum.pdb")
    ap.add_argument("--docked-dir", required=True, help="docked root: posebusters_<case>/..._model_<k>_aligned_protein.pdb")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--docked-out-dir", help="write re-superposed predicted models here (needs numpy)")
    ap.add_argument("--n-models", type=int, default=25)
    ap.add_argument("--cases", nargs="+", required=True, help="case ids, or @file with one id per line")
    ap.add_argument("--model", type=int, default=0)
    a = ap.parse_args()
    cases = []
    for c in a.cases:
        cases += Path(c[1:]).read_text().split() if c.startswith("@") else [c]
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for c in cases:
        src = Path(a.ref_dir) / c
        prot, lig = src / f"{c}_protein_renum.pdb", src / f"{c}_ligand_chainB.pdb"
        lines = atoms(prot)
        ligx = [xyz(l) for l in atoms(lig) if heavy(l)]
        n, copies, worst = split_copies(lines)
        dst = out / c
        dst.mkdir(exist_ok=True)
        shutil.copy2(lig, dst / lig.name)
        row = {"case": c, "atoms_in": len(lines), "n_copies": n}
        if n == 1:
            shutil.copy2(prot, dst / prot.name)
            row.update(status="single_copy_unchanged")
            if a.docked_out_dir:
                row.update(realign_docked(c, [lines], 0, a.docked_dir, a.docked_out_dir, a.n_models))
            rows.append(row)
            continue
        dock = atoms(Path(a.docked_dir) / f"posebusters_{c}" / f"posebusters_{c}_model_{a.model}_aligned_protein.pdb")
        info = []
        for k, cp in enumerate(copies):
            cas = [xyz(l) for l in cp if l[12:16].strip() == "CA"]
            hv = [xyz(l) for l in cp if heavy(l)]
            info.append({
                "atoms": len(cp),
                "ca_lig_min": min(math.dist(p, q) for p in cas for q in ligx),
                "near4": sum(1 for p in hv if min(math.dist(p, q) for q in ligx) <= 4.0),
                "rmsd_dock": ca_rmsd(cp, dock)[0],
                "breaks": peptide_breaks(cp),
            })
        keep = min(range(n), key=lambda k: info[k]["ca_lig_min"])
        best_fit = min(range(n), key=lambda k: info[k]["rmsd_dock"])
        (dst / prot.name).write_text("\n".join(copies[keep]) + "\nEND\n")
        row.update(
            status="repaired", kept_copy=keep + 1, atoms_out=len(copies[keep]),
            max_atom_to_own_CA=round(worst, 2),
            kept_matches_predicted=keep == best_fit,
            **{f"copy{k+1}_{f}": (round(v, 2) if isinstance(v, float) else v)
               for k, d in enumerate(info) for f, v in d.items()},
        )
        if a.docked_out_dir:
            row.update(realign_docked(c, copies, keep, a.docked_dir, a.docked_out_dir, a.n_models))
        rows.append(row)
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(out / "repair_report.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
