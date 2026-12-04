# Changelog

All notable changes to **PLIQ** are documented here.

Format based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [0.8.1] — 2026-12-04

The default computation and the default score are unchanged.

### Fixed

- **Single-pose runs without a data root**: `run_pliq_from_pdbs` needed a `data_posebusters/` folder above the
  package to find TM-score, so in a fresh clone TM-score was skipped and no `pliq` was computed (e.g.
  `examples/7ZU2_DHT_model15/run_example.py`). It now uses `PLIQ_TM_EXE` or the bundled `TMscore.cpp` built in
  the user cache, as `pliq info` does.
- **`generate_sbatch.sh`**: with `LOCAL_POSEBENCH` unset (the default), every input path was prefixed with
  `HPC_ROOT`.
- The outputs of the bundled example (`examples/7ZU2_DHT_model15/pliq_result_*.csv`) were regenerated with this
  version. All summary scores are unchanged (`pliq` = 0.928); `binana_h_mode` now shows the default `strip_all`.

### Changed

- `examples/pliq_task_template.SBATCH` replaces `task_e_DockQ_ver5_template.SBATCH`. It uses placeholder paths
  and the default settings (the old template passed the legacy `--binana-obabel-ph 7.4`).
  `generate_sbatch.sh` defaults no longer point to the authors' cluster paths.

### Removed

- Development material from versions 0.5–0.6 that the package does not use: `reports/pliq_ver5_report_*.md`;
  five validation and debugging scripts in `scripts/`; and, in `tests/`, the ver5 consistency harness, its
  baselines, two spot-check tables, and the `verify_*.py` checks.

## [0.8.0] — 2026-11-29 (PLIQ ver8)

Starts from 0.7.0 and also includes the changes of 0.6.3, which was released in parallel.
**The default computation and the default score are unchanged**: on 195 regression poses every raw column and
`pliq` are identical to 0.7.0, and a full rerun of all JCIM benchmark datasets reproduces the 0.7.0 results.

### Fixed

- **Documentation of BINANA hydrogens** (reviewer report): the README said the default kept hydrogens
  ("scheme A") while the code — and every published result — removed all hydrogens on reference and model
  (`obabel -d`). The code default is unchanged (strip); README, docstrings and option help now say so and
  explain how BINANA finds hydrogen bonds without hydrogens.
- **`pliq info` reported "TM-score binary: not built yet"** after `pliq compile-tmscore` when no data root
  (`data_posebusters/`) exists, e.g. after `pip install`. The TM-score lookup no longer depends on the data root.
- **BINANA console spam**: "Detected molecule with no hydrogen atoms…" was printed for every hydrogen-free file
  (expected with the default). Silenced; `PLIQ_BINANA_VERBOSE=1` shows BINANA's messages.
- **Scoring module not installed by pip**: `pliq_edockq_scoring.py` lived outside the package, so
  `run_pliq_from_pdbs(score_pliq=True)` only worked from the source tree. Moved to `pliq.scoring`; the old
  module name re-exports it.
- **PoseBusters temporary MOL2 files** were written next to the input PDBs, so concurrent tasks sharing one
  reference ligand could overwrite each other's file (and input directories were written to). They now go to a
  private temporary directory (same obabel command, same content).

### Added

- `--binana-h {strip,keep}` in the HPC runner and `pliq run-all`; default `strip`. Legacy flags keep their
  meaning; contradicting combinations are rejected. `binana_h_mode` now records `obabel_p<pH>` for runs with
  the legacy `--binana-obabel-ph` (0.7.0 wrote `as_is`). That legacy obabel -p path is documented as not
  recommended: in test runs (Astex, ncAA) every pose failed PLIQ's atom-identity checks, because obabel names
  all added hydrogens "H" (BINANA drops them as duplicates) and renames ligand atoms.
- `--model-start / --model-stop` in `examples/run_pliq_stepwise_hpc.py` (global `af_model_id` from the first row;
  replaces the staging wrapper that left local ids when a task was killed).
- `pliq.scoring.ScoreConfig`, `pliq_with_config`, `add_custom_pliq`, `ABLATIONS`, `add_ablation_columns` and the
  `pliq rescore` command: custom weights / exponents / kernel scales / interaction term / BINANA level and
  one-change-at-a-time ablations, written to extra columns. `pliq` always stays the default formula
  (`ScoreConfig()` reproduces it bit for bit; tests/test_ver8.py).
- README: scope statement (PLIQ needs an experimental reference), hydrogen-mode table, custom weights.

## [0.7.0] — 2026-11-26 (PLIQ ver7)

Starts from the 0.6.2 code used for the originally submitted JCIM results.

### Fixed

- **BINANA residue numbers ≥ 1000** (`_vendor/binana_python/binana/_structure/atom.py`): BINANA read
  resSeq from columns 24–26 (`line[23:26]`), so 1000 → 0 and 1066 → 66. PLIQ's key check then raised
  "PDBQT residue keys mismatch" and the pose's BINANA terms were discarded. Now reads columns 23–26
  (`line[22:26]`); identical for resSeq < 1000.
- **Silent loss of duplicate receptor atoms**: BINANA skips a protein atom whose chain/resSeq/resName/atom
  name was already loaded. ver6 compared key *sets*, so a receptor holding two identical copies passed and
  BINANA kept only the first copy (zero reference interactions when the ligand sits on the second copy).
  `verify_pdbqt_preserves_residue_keys` now compares *multisets* and requires BINANA to load every
  PDBQT atom; otherwise it raises "BINANA dropped duplicate atoms".
- **Alternate-conformation twins without altloc letters** (`collapse_altloc_twins`, run before obabel):
  inside one protein residue, a repeated atom name whose residue CA copies lie within 1.0 Å is an
  alternate conformation; the first occurrence is kept (what BINANA kept in ver6, so results are
  unchanged). Repeats whose CA copies are farther apart are different residues or a second receptor
  copy and are left for the key check to reject.

### Changed

- **B6 / H edge cases** (`pliq_edockq_scoring.py`), judged on the reference pose:
  no six-type contact → B6 = 1 (as before); no hydrophobic contact → **H = 1** (ver6: 0);
  neither → **B6 = H = NaN**, `pliq_binana_status = "ref_no_interactions"` (ver6: B6 = 1, H = 0);
  BINANA failure → **NaN**, `pliq_binana_status = "binana_error"` (ver6: B6 = 1, H = 0).
  NaN terms make `eDockQ6_*` / `pliq` NaN, so such poses are flagged instead of scored.

### Added

- `pliq_binana_status` column in scored output; `pliq_version` and `pliq_code_root` columns in
  `examples/run_pliq_stepwise_hpc.py` raw rows.

## [0.6.3] — 2026-09-04

### Added

- BINANA hydrogen resolution helpers and additional regression tests (strip-H, no in-place PDB edits, CSV remap).
- `scripts/score_collect_csvs.py` for batch scoring collected result CSVs.

### Changed

- Improved OTMol ligand mapping presets and BINANA recall pipeline.
- TM-score runner accepts full-protein structures when configured.
- HPC SBATCH generator no longer embeds local machine paths by default.

## [0.6.2] — 2026-06-23

### Added

- Bundled worked example **`examples/7ZU2_DHT_model15/`** (ref/dock PDBs, `run_example.py`, summary + full CSVs).
- **`pliq`** headline column (= `eDockQ6_1`) and **`pliq_term_*`** decomposition columns in scored output.
- **`run_otmol_ok` / `run_binana_ok` / `run_posebusters_ok` / `run_tmscore_ok`** status flags in `run_pliq_from_pdbs`.

## [0.6.1] — 2026-06-23

### Added

- **`run_pliq_from_pdbs()`** — ultimate end-to-end API: four PDB files → scored CSV (e-DockQ, BINANA, PoseBusters, TM-score, eDockQ1/eDockQ6).
- **`evaluate_pose_from_pdbs()`** — single-pose metrics without PoseBusters/TM-score.
- **BINANA hydrogen scheme B** — `binana_strip_h=True` / `--binana-strip-h` (`obabel -d` on ref+dock protein+ligand).
- **`pliq/deps.py`** and enhanced **`pliq info`** for OTMol / obabel / TM-score checks.
- **`tests/test_binana_strip_h.py`** for scheme A vs B.

### Changed

- **OTMol** installed from [weixiaoqimath/otmol](https://github.com/weixiaoqimath/otmol) via `pyproject.toml`.
- **Reflection always disabled** in ligand alignment presets.
- **BINANA default hydrogen (scheme A)**: no `obabel -p`; ref as-is (no crystal H), dock keeps predictor H if present.
- **BINANA built-in default cutoffs** unless optional criteria file is passed.
- README: OTMol / TM-score install guide; TM-score path not required by default.

## [0.5.0] — 2026-06-10

### Added

- **BINANA per-interaction TP / FN / FP details** with JSON detail columns and signature lists.
- **Coordinate-based BINANA → RDKit maps** for both reference and dock ligands.
- **`pliq_edockq_scoring.py`**: post-processing for eDockQ1 and eDockQ6_1..4 only.
- **HPC stepwise runner** `examples/run_pliq_stepwise_hpc.py` with Slurm helpers.
- **Failure CSVs** (`*_failures.csv`) instead of silent skips when dependencies fail.
- **`add_binana_six_pool_columns`**: B6 as one micro-pooled F1 over six interaction types.

### Changed

- **Single OTMol ligand map** per (case, model), reused by RMSD, FNAT, and all BINANA levels.
- **Four BINANA levels** differ only by receptor granularity; ligand side always uses OTMol indices.
- **Canonical chains** on read: ligand → `B`, protein → `A`.
- **Package rename** `plq` → `pliq`; removed legacy duplicate package and MCS paths.

### Fixed

- BINANA ref-ligand signature mismatch (chain `X` vs `B`) that collapsed recall to ~0.
- Ligand hydrogen atoms excluded from BINANA signatures (no OTMol counterpart).
- B6 formula: micro-pooled F1, not product of six F1s.

### Removed

- eDockQ4/5/7–15 and pose6 micro-F1 branches from scoring.
- Unused helpers and legacy `run_plq_stepwise*.py` examples.
