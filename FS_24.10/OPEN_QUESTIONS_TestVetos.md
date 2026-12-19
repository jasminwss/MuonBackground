# Open: SBT veto efficiencies in TestVetos (2026-11-25, not fixed)

Affects `he_veff%` / `sbt_veff%` in TestVetos.txt, the `g_*_eff_*` graphs in TestVetos.root, and the
values marked `(f)`, which use these efficiencies.

## 1. Numerator and denominator differ: efficiency can exceed 100 %
- `make_TestVetos_plots` (`../selectionsteps.py`) divides `cut_eff_counts_per_veto[thr]['SBT veto']`
  by `cut_eff_counts['has reco cand + good daughters']`.
- The numerator is filled in `dis-analysis-git.py` for every event with
  `not sbt_veto_any_per_thr[thr]`, without requiring `any_recocand and gd_any`. The 'SBT veto' row
  in the same loop does require it.
- Seen in a 2-file `--test` run (partialreco, IP<250): He 135.6 % at all thresholds.
- Likely fix: add `and any_recocand and gd_any` to the per-threshold condition.

## 2. Factorization
- `step_to_effcuts` in the analysis scripts still has the old step order (off by one, PID first) and
  is not used by `make_TestVetos_plots`. `_factorized_step_value` uses the order of
  `persist_selection_table` (PID = step 7, from EffPID) since 2026-11-25.
- All efficiencies are relative to 'has reco cand + good daughters' and are multiplied step by step.
  Check whether this is intended, also for the SBT veto after PID.

FS_26.10 and `dis-analysis-anualreport.py` have not been checked for point 1.
