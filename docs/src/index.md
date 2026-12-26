# JRunGTAP

A Julia reimplementation of the **GEMPACK/RunGTAP** workflow for the standard **GTAP CGE model**, supporting **version 6.2** (the traditional model), **version 7** (Corong et al. 2017) and the **GTAP-Power** variant of version 7 with energy and electricity nests.

The models are described in:
- Hertel & Tsigas (1997), "Structure of the Standard GTAP Model", Ch. 2 in Hertel (ed.) *Global Trade Analysis*, Cambridge University Press. *(v6.2)*
- McDougall (2003), "A New Regional Household Demand System for GTAP", GTAP Technical Paper No. 20. *(CDE demand system, both versions)*
- Corong, E., Hertel, T., McDougall, R., Tsigas, M. & van der Mensbrugghe, D. (2017), "The Standard GTAP Model, Version 7", *Journal of Global Economic Analysis* 2(1): 1–119. *(v7)*

## Features

- Three models: **GTAP v6.2** (`model = v62`), **GTAP v7** (`model = v7`) and **GTAP-Power** (`model = v7` with Power data, detected automatically — see [GTAP-Power](@ref)).
- Reads data directly from a **GTAPAgg3** zip archive (`.har` files).
- Four solution methods:
  - **Johansen** — single linearisation step (fast; accurate for small shocks).
  - **Euler** — multi-step, rebuilds the Jacobian at each sub-step (1st-order accuracy).
  - **Gragg** — midpoint method (2nd-order accuracy; ~2× the cost of Euler).
  - **Gragg + Richardson extrapolation** — automatic when `steps` is a multiple of 3 and ≥ 6; runs three Gragg passes at [n, 2n, 3n] steps and extrapolates h²→0 (polynomial order 2, substantially higher effective accuracy).
- **LU factorization reuse** — in Euler and Gragg, the Jacobian is factorized at the first sub-step and reused as a preconditioner for later ones, iterating until each linear solve has converged. The Jacobian is still rebuilt at each step; if the iterations fail to converge, the matrix is factorized again.
- Flexible **closure** via variable swaps in the experiment config file — supports all standard closures from Burfisher (2021) Table ME 3.4.
- Exports results to **CSV** — all endogenous variables plus derived reporting aggregates (GDP, trade value indices, terms of trade, factor price ratios, equivalent variation, etc.) for both v6.2 and v7, matching the RunGTAP Results tab output.
- On-screen summary with a **regional welfare table** (utility, income, CPI, equivalent variation in million USD), swapped-in variable values, and validation checks (Walras' law, income–expenditure balance, factor market clearing). Multi-dimensional variables (quantities, prices, trade flows) are not printed — use `get_result` / `get_result_v7` or the CSV export for those.

## GTAP v7 structural additions

Version 7 introduces several key model extensions relative to v6.2:
- **Activities separate from commodities**: production activities (ACTS) are distinct from traded commodities (COMM), linked by a CET/CES *make matrix* (MAKES/MAKEB).
- **Three endowment types**: mobile, sluggish, and fixed endowments, controlled by the ENDOWFLAG matrix.
- **Additional nesting**: composite intermediates with ESUBC (substitution among intermediates) and ESUBT (VA vs. intermediates).
- **Activity-specific taxes**: output (`to`), endowment income (`tinc`), and firm-demand (`tfe`) taxes.
- **Government CES demand**: substitution among government expenditure items with elasticity ESUBG(r).
- **Technology decomposition**: `afe`, `ao`, `ava`, `af`, and `aint` are *endogenous* in v7 — each is defined by an equation that sums component shifters (sector, region, all). The exogenous component to shock is the `*all` variant. JRunGTAP handles this transparently: writing `shock afe[Capital, ACTS, Taiwan] = -5.0` in a `.cfg` file automatically applies the shock to `afeall` (see [Technology shocks (v7)](@ref)).

## Relation to RunGTAP and other packages

JRunGTAP is an independent reimplementation of the RunGTAP workflow. It does not call RunGTAP or GEMPACK, and needs neither to run.

[GlobalTradeAnalysisProjectModelV7.jl](https://github.com/mivanic/GlobalTradeAnalysisProjectModelV7.jl) by Maros Ivanic also runs version 7 of the GTAP model in Julia. The two packages take different approaches:

| | JRunGTAP | GlobalTradeAnalysisProjectModelV7 |
|---|---|---|
| Aim | Reproduce RunGTAP experiments and results | Run GTAP v7 in Julia, from data aggregation to results |
| Models | v6.2, v7 and GTAP-Power | v7 |
| Formulation | Linearised, in percentage changes, as in the GEMPACK TABLO files | Levels, built as a [JuMP](https://jump.dev) model |
| Solution | Johansen, Euler, Gragg | Nonlinear solver (NewtonJuMP by default; other JuMP optimisers possible) |
| Data | GTAPAgg3 zip archive of `.har` files, already aggregated | Dictionaries of arrays; includes a function to aggregate the data |
| Experiments | Configuration files (including GEMPACK `.cmf`/`.exp`), element names as in RunGTAP, closure swaps | Julia code that changes the model's data and fixed variables |
| Results | Percentage changes, as reported by RunGTAP | Levels before and after the shock, from which changes are computed |

Choose JRunGTAP to carry existing RunGTAP experiments over to Julia, to compare results with RunGTAP, or to work with v6.2 or GTAP-Power. Choose GlobalTradeAnalysisProjectModelV7 to work with the model in levels, to modify it through JuMP, or to aggregate data within Julia.

The comparison refers to version 1.2.1 of GlobalTradeAnalysisProjectModelV7. Results of the two packages have not been compared numerically.
