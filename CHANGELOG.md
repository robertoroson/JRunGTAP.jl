# Changelog

## 0.3.0 — 2026-12-26

**Some reported results differ from 0.2.2** (see Fixed).

### Added
- End-to-end test suite on synthetic data, checked against RunGTAP; no GTAP
  data needed. CI runs on several Julia versions and reports coverage.
- Example script `examples/tariff_cut.jl`, which runs on the synthetic data.
- Documentation site built with Documenter; the README is much shorter.
- The numeraire and `walraslack` can be written without indices
  (`shock pfactwld = 2`).

### Fixed
- **Gragg solutions were inaccurate** (v6.2 and v7): the midpoint slope was
  applied relative to the wrong level. With a 10% numeraire shock in four steps,
  prices rose by 9.88%.
- Equivalent variation (`EV`, `yev`, `ueprivev`) was computed from current
  income shares instead of the demand system at benchmark prices, as GTAP.TAB
  does.
- `pfactreal` and `pebfactreal` used the wrong factor price or consumer price
  index.
- v6.2: the capital accumulation equation was wrong in the residual function
  when Capital is not the first endowment.

### Changed
- Python is no longer needed: the HAR reader is written in Julia and zip files
  are read with ZipArchives.jl. PyCall and NumPy are no longer used.

## 0.2.2 — 2026-12-26

### Fixed
- **HAR reader returned wrong values, without any error, for some large arrays**
  stored in several pages. Check results obtained with large aggregations.
- HAR reader silently dropped some integer and sparse headers (such as `RDLT`
  and `EFLG`), and truncated long string arrays and non-ASCII labels.

## 0.2.1 — 2026-12-23

- Licensed under the MIT License. No code changes.

## 0.2.0 — 2026-12-23

**Results differ from 0.1.0**, because errors in both model versions are fixed.

### Added
- GTAP-Power (GTAPv7-E + Power): energy and electricity nests in production and
  in final demand, detected automatically from the data.
- Each run prints which model is solved.

### Fixed
- Multi-step (Euler, Gragg) solutions no longer compound the shock.
- v6.2 has its numeraire again (`pfactwld`); `walraslack` is now endogenous.
- v7: sign errors in the `ams` and export tax/subsidy equations, margin exports
  in `qxw`/`pxw`, GDP indices, and the data update between sub-steps.
- Each linear solve in multi-step methods is iterated to convergence.
- Interactive runner: asks for the data zip on every run, stops when input ends;
  v7 config files accept shifters by their TABLO names (`afall`, `aoall`, ...).

### Removed
- **Breaking:** `ElecPowerConfig` and the `elec_power_config` keyword of
  `run_gtap_v7`. GTAP-Power needs no option.
