"""Tests for the PLIQ ver7 fixes: BINANA resSeq >= 1000, duplicate receptor atoms, B6/H edge cases."""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pliq.config import resolve_binana_python  # noqa: E402
from pliq.edockq import binana_recall as BR  # noqa: E402
import pliq_edockq_scoring as S  # noqa: E402

BINANA = resolve_binana_python()


def _pdbqt_line(serial, name, resname, chain, resseq, x, el="C"):
    return (f"ATOM  {serial:5d} {name:<4s} {resname:>3s} {chain}{resseq:4d}    "
            f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}  0.00  0.00    +0.000 {el:<2s}")


def test_binana_reads_four_digit_resseq():
    sys.path.insert(0, str(BINANA))
    from binana._structure.point import Point  # noqa: F401
    from binana._structure.atom import Atom

    a = Atom()
    a.read_pdb_line(_pdbqt_line(1, "CA", "ALA", "A", 1040, 1.0))
    assert a.resid == 1040
    b = Atom()
    b.read_pdb_line(_pdbqt_line(2, "CA", "ALA", "A", 40, 1.0))
    assert b.resid == 40


def _write(path, lines):
    Path(path).write_text("\n".join(lines) + "\nEND\n")


def test_key_check_passes_for_resseq_1000(tmp_path):
    lines = [_pdbqt_line(i + 1, "CA", "ALA", "A", r, float(i)) for i, r in enumerate((999, 1000, 1001))]
    _write(tmp_path / "r.pdb", lines)
    _write(tmp_path / "r.pdbqt", lines)
    BR.verify_pdbqt_preserves_residue_keys(str(tmp_path / "r.pdb"), str(tmp_path / "r.pdbqt"), BINANA)


def test_key_check_rejects_duplicate_receptor_copy(tmp_path):
    # the same residue twice (two identical copies on chain A) -> BINANA would drop the second
    lines = [_pdbqt_line(1, "CA", "ALA", "A", 1, 0.0), _pdbqt_line(2, "CA", "ALA", "A", 1, 20.0)]
    _write(tmp_path / "r.pdb", lines)
    _write(tmp_path / "r.pdbqt", lines)
    with pytest.raises(ValueError, match="BINANA dropped duplicate atoms"):
        BR.verify_pdbqt_preserves_residue_keys(str(tmp_path / "r.pdb"), str(tmp_path / "r.pdbqt"), BINANA)


def test_altloc_twins_collapsed_but_second_copy_kept(tmp_path):
    names = BR._binana_protein_resnames()
    twins = [_pdbqt_line(1, "N", "GLU", "A", 91, 0.0), _pdbqt_line(2, "CA", "GLU", "A", 91, 1.4),
             _pdbqt_line(3, "CA", "GLU", "A", 91, 1.41)]          # stripped-altloc twin, 0.01 A
    _write(tmp_path / "a.pdb", twins)
    assert BR.collapse_altloc_twins(str(tmp_path / "a.pdb"), str(tmp_path / "a2.pdb"), names) == 1
    copy2 = [_pdbqt_line(1, "CA", "SER", "A", 1, 0.0), _pdbqt_line(2, "CA", "SER", "A", 1, 30.0)]
    _write(tmp_path / "b.pdb", copy2)                               # second receptor copy, 30 A away
    assert BR.collapse_altloc_twins(str(tmp_path / "b.pdb"), str(tmp_path / "b2.pdb"), names) == 0
    lig = [_pdbqt_line(i + 1, "C", "LIG", "B", 1, float(i)) for i in range(4)]  # non-unique ligand names
    _write(tmp_path / "l.pdb", lig)
    assert BR.collapse_altloc_twins(str(tmp_path / "l.pdb"), str(tmp_path / "l2.pdb"), names) == 0


def _rows(six_ref, hyd_ref, hyd_tp=0, err=""):
    """Minimal raw PLIQ row: perfect geometry, all PoseBusters checks pass, TM = 1."""
    row = {"binana_error": err, "ligand_rmsd": 0.0, "interface_rmsd": 0.0, "tm_TMscore": 1.0}
    for c in ("ref_contacts_all_list", "pred_contacts_all_list", "ref_contacts_backbone_list",
              "pred_contacts_backbone_list", "ref_contacts_sidechain_list", "pred_contacts_sidechain_list",
              "residue_ref_contacts_list", "residue_pred_contacts_list"):
        row[c] = "r1"
    for short, col in S.PB_SOURCE.items():
        row[col] = 1.0 if short == "energy_ratio" else (2.0 if short == "minimum_distance_to_protein" else True)
    for sfx in ("", "_rxidx", "_rxatm", "_rxres"):
        for t in S.BINANA_TYPES:
            row[f"binana_{t}_ref_n{sfx}"] = six_ref if t == "hbond" else 0
            row[f"binana_{t}_dock_n{sfx}"] = six_ref if t == "hbond" else 0
            row[f"binana_{t}_tp_n{sfx}"] = six_ref if t == "hbond" else 0
        row[f"binana_hydrophobic_ref_n{sfx}"] = hyd_ref
        row[f"binana_hydrophobic_dock_n{sfx}"] = max(hyd_tp, 1)
        row[f"binana_hydrophobic_tp_n{sfx}"] = hyd_tp
    return row


@pytest.mark.parametrize(
    "six_ref,hyd_ref,hyd_tp,err,exp_b6,exp_h,exp_status",
    [
        (2, 3, 3, "", 1.0, 1.0, "ok"),                       # all reproduced
        (0, 3, 0, "", 1.0, 0.0, "ok"),                       # no polar in ref; hydrophobic missed -> real miss
        (2, 0, 0, "", 1.0, 1.0, "ok"),                       # no hydrophobic in ref -> H = 1 (ver6: 0)
        (0, 0, 0, "", np.nan, np.nan, "ref_no_interactions"),
        (-1, -1, 0, "receptor: boom", np.nan, np.nan, "binana_error"),
    ],
)
def test_b6_h_rules(six_ref, hyd_ref, hyd_tp, err, exp_b6, exp_h, exp_status):
    out = S.score_edockq_stepwise(pd.DataFrame([_rows(six_ref, hyd_ref, hyd_tp, err)])).iloc[0]
    np.testing.assert_equal(out["pliq_term_B6"], exp_b6)
    np.testing.assert_equal(out["pliq_term_H"], exp_h)
    assert out["pliq_binana_status"] == exp_status
    if np.isnan(exp_b6):
        assert np.isnan(out["pliq"])
    else:  # perfect geometry: pliq = (B6*H + 1 + 1) / 3
        assert out["pliq"] == pytest.approx((exp_b6 * exp_h + 2) / 3)
