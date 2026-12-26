# Internals

## Data loading notes

### HAR reader

`har_reader.jl` reads GEMPACK binary HAR files (string, real, sparse and integer headers). Large arrays are stored in several pages, each carrying the index ranges it covers; the reader places every page according to those ranges.

### RORFLEX / RORDELTA

The standard GTAP default is `RORFLEX = 10.0` (rate-of-return flexibility) and `RORDELTA = 1` (ROR equalization). Both are read directly from `default.prm` in the data zip when present; the fallback is 10.0 / 1 respectively.

### VKB, VDEP, SAVE

Capital stock (`VKB`), depreciation (`VDEP`), and net savings (`SAVE`) are read from `basedata.har` when available. Estimated fallbacks are used only when these headers are absent from the data file.

## Repository contents

| Path | Description |
|---|---|
| `LICENSE` | MIT License |
| `CHANGELOG.md` | Changes in each release |
| `Project.toml` | Julia package manifest (one external dependency: ZipArchives) |
| `RunGTAP.jl` / `jrungtap.jl` | Backward-compat shims — activate the package env and re-export via `using JRunGTAP` |
| `templates/template.cfg` | Template experiment config file with documentation |
| `templates/variables.txt` | Reference list of all endogenous and exogenous variables (v6.2 and v7) |
| `docs/` | This documentation |
| `examples/tariff_cut.jl` | Example simulation that needs no GTAP data |
| **`src/`** | |
| `src/JRunGTAP.jl` | Module entry point — includes all sub-files, declares exports |
| `src/RunGTAP_core.jl` | Solver, runners, result accessors, interactive runner |
| **v6.2 model** | |
| `src/gtap_v62.jl` | Sets, data structs, derived coefficients, equation residuals (v6.2) |
| `src/gtap_pack.jl` | Pack/unpack the endogenous variable vector; `F_core` residual function |
| `src/gtap_analytical.jl` | Analytical sparse Jacobian builder (`build_A_analytical`) |
| `src/gtap_euler.jl` | Level-update for multi-step Euler/Gragg integration (v6.2) |
| `src/load_gtapAgg3.jl` | HAR file loader for GTAPAgg3 zip archives (v6.2 model) |
| **v7 model** | |
| `src/gtap_v7.jl` | Sets, data structs, derived coefficients, equation residuals (v7) |
| `src/gtap_pack_v7.jl` | Pack/unpack for v7; `F_core_v7` residual function |
| `src/gtap_analytical_v7.jl` | Cached sparsity-pattern + compressed finite-difference Jacobian builder (v7) |
| `src/gtap_jacobian_analytical_v7.jl` | Direct analytical Jacobian builder for v7 (< 1 s; used by default) |
| `src/gtap_euler_v7.jl` | Level-update for multi-step integration (v7) |
| `src/load_gtapAgg3_v7.jl` | HAR file loader for GTAPv7 zip archives |
| `src/gtap_energy_v7.jl` | GTAP-Power: energy and electricity nests in production |
| `src/gtap_energy_demand_v7.jl` | GTAP-Power: energy and electricity nests in final demand |
| **Shared** | |
| `src/gtap_solver.jl` | Solution accessor (`get_variable`) |
| `src/gtap_names.jl` | Name-to-index resolution; config parser (shared) |
| `src/gtap_names_v7.jl` | v7-specific overloads for name resolution |
| `src/har_reader.jl` | HAR file reader |
| `src/welfare.jl` | Equivalent variation |
| **`test/`** | Test suite, synthetic data and RunGTAP reference solutions (see [Tests](@ref)) |
