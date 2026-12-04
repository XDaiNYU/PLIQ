# -*- coding: utf-8 -*-
"""ver8 checks: default behaviour identical to ver7, new options isolated."""
import os
import stat
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pliq import scoring as S
from pliq.edockq.binana_recall import (
    binana_h_mode_label,
    resolve_binana_h_mode,
    resolve_binana_h_settings,
)

DATA = Path(__file__).resolve().parent / "data" / "raw_sample_ver7.csv"


# ---- BINANA hydrogen switch -------------------------------------------------------------------
def test_default_mode_is_strip_like_ver7():
    assert resolve_binana_h_mode(None) == resolve_binana_h_settings(None) == (None, True)
    assert resolve_binana_h_mode("strip") == (None, True)
    assert binana_h_mode_label(None, True) == "strip_all"


def test_legacy_flags_unchanged():
    assert resolve_binana_h_mode(None, force_no_obabel_ph=True) == (None, True)
    assert resolve_binana_h_mode(None, keep_h=True) == (None, False)
    assert resolve_binana_h_mode(None, legacy_obabel_ph=7.4) == (7.4, False)


def test_new_modes():
    assert resolve_binana_h_mode("keep") == (None, False)
    assert resolve_binana_h_mode("protonate") == (7.4, False)
    assert resolve_binana_h_mode("protonate", ph=6.5) == (6.5, False)
    assert binana_h_mode_label(7.4, False) == "obabel_p7.4"
    assert binana_h_mode_label(None, False) == "as_is"


@pytest.mark.parametrize(
    "mode,kw",
    [("keep", {"force_no_obabel_ph": True}), ("strip", {"keep_h": True}), ("strip", {"legacy_obabel_ph": 7.4}),
     ("bogus", {})],
)
def test_contradictions_rejected(mode, kw):
    with pytest.raises(ValueError):
        resolve_binana_h_mode(mode, **kw)


# ---- scoring ------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def scored():
    return S.score_edockq_stepwise(pd.read_csv(DATA, low_memory=False))


def test_shim_module_reexports_everything():
    import pliq_edockq_scoring as old

    assert old.score_edockq_stepwise is S.score_edockq_stepwise
    assert old._pb_8_checks is S._pb_8_checks


def test_default_config_reproduces_pliq_exactly(scored):
    v = S.pliq_with_config(scored, S.DEFAULT_SCORE_CONFIG)
    assert np.array_equal(v.to_numpy(), scored["pliq"].to_numpy(), equal_nan=True)


def test_level_configs_reproduce_edockq6(scored):
    for lvl, num in S.EDOCK_LEVEL_MAP:
        v = S.pliq_with_config(scored, S.ScoreConfig(binana_level=lvl))
        assert np.allclose(v, scored[f"eDockQ6_{num}"], rtol=0, atol=1e-15, equal_nan=True)


def test_ablations_do_not_touch_pliq(scored):
    out = S.add_ablation_columns(scored)
    assert np.array_equal(out["pliq"].to_numpy(), scored["pliq"].to_numpy(), equal_nan=True)
    assert all(f"pliq_abl_{n}" in out.columns for n in S.ABLATIONS)
    # no_pb = mean x TM; pb_linear <= ... sanity: removing PB never lowers the score
    assert (out["pliq_abl_no_pb"] + 1e-12 >= out["pliq"]).all()
    assert (out["pliq_abl_no_tm"] + 1e-12 >= out["pliq"]).all()


def test_custom_weights_and_json_roundtrip(scored, tmp_path):
    cfg = S.ScoreConfig(w_interaction=2.0)
    f = tmp_path / "cfg.json"
    f.write_text(cfg.to_json())
    assert S.ScoreConfig.from_json(f) == cfg
    out = S.add_custom_pliq(scored, cfg, "ia2")
    b6xh = scored["term_binana_six_micro_f1_default"] * scored["term_binana_hydrophobic_f1_default"]
    expect = scored["term_4"] * (2 * b6xh + scored["kernel_i"] + scored["kernel_l"]) / 4 * scored["TMscore"]
    assert np.allclose(out["pliq_ia2"], expect, atol=1e-12, equal_nan=True)


def test_bad_config_rejected():
    with pytest.raises(ValueError):
        S.ScoreConfig(w_interaction=0, w_kernel_i=0, w_kernel_l=0)
    with pytest.raises(ValueError):
        S.ScoreConfig(interaction="lddt")


# ---- CLI ----------------------------------------------------------------------------------------
def test_cli_rescore(tmp_path):
    from pliq.cli import main

    out = tmp_path / "s.csv"
    assert main(["rescore", str(DATA), "-o", str(out), "--ablations", "no_pb,no_tm", "--summary-only"]) == 0
    df = pd.read_csv(out, float_precision="round_trip")
    ref = S.score_edockq_stepwise(pd.read_csv(DATA, low_memory=False))
    assert np.array_equal(df["pliq"].to_numpy(), ref["pliq"].to_numpy(), equal_nan=True)
    assert {"pliq_abl_no_pb", "pliq_abl_no_tm"} <= set(df.columns)


def test_info_finds_tmscore_without_data_root(tmp_path, monkeypatch, capsys):
    """Reviewer report: `pliq info` said "not built yet" after `pliq compile-tmscore`."""
    import pliq.config as C
    from pliq.cli import main

    exe = tmp_path / "TMscore"
    exe.write_text("#!/bin/sh\necho TM-score\n")
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setattr(C, "resolve_edockq_root", lambda *a, **k: (_ for _ in ()).throw(FileNotFoundError("none")))
    monkeypatch.setenv("PLIQ_TM_EXE", str(exe))
    monkeypatch.chdir(tmp_path)
    assert main(["info"]) == 0
    txt = capsys.readouterr().out
    assert "[OK] TM-score binary" in txt


def test_pb_missing_skip_only_changes_rows_with_missing_checks(scored):
    v = S.pliq_with_config(scored, S.ScoreConfig(pb_missing="skip"))
    complete = scored[list(S.PB_SOURCE)].notna().all(axis=1)
    assert np.allclose(v[complete], scored.loc[complete, "pliq"], rtol=0, atol=1e-15, equal_nan=True)
