# JRunGTAP

[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://robertoroson.github.io/JRunGTAP.jl/dev/)
[![CI](https://github.com/robertoroson/JRunGTAP.jl/actions/workflows/ci.yml/badge.svg)](https://github.com/robertoroson/JRunGTAP.jl/actions/workflows/ci.yml)
[![Coverage](https://codecov.io/gh/robertoroson/JRunGTAP.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/robertoroson/JRunGTAP.jl)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A Julia reimplementation of the **GEMPACK/RunGTAP** workflow for the standard **GTAP CGE model**: run RunGTAP-style experiments on GTAPAgg3 data, without RunGTAP or GEMPACK. It supports **version 6.2**, **version 7** and the **GTAP-Power** variant of version 7, with Johansen, Euler and Gragg solutions, closure swaps and CSV output.

**[Documentation](https://robertoroson.github.io/JRunGTAP.jl/dev/)**

## Installation

JRunGTAP needs Julia 1.9 or later. Add its registry once, then install as usual:

```julia
using Pkg
Pkg.Registry.add(url = "https://github.com/robertoroson/JRunGTAPRegistry.git")
Pkg.add("JRunGTAP")
```

## Usage

With your own GTAPAgg3 zip archive and an experiment file such as this one, `tariff.cfg`:

```
model  = v7
method = euler
steps  = 8
shock  tms[Mfg,North,South] = -10
```

start the interactive runner, which asks for both and writes the results to `tariff.csv`:

```julia
using JRunGTAP
run_gtap_interactive()
```

No GTAP data at hand? This example runs on a small invented data set shipped with the package (the file above uses its names too):

```julia
using JRunGTAP
include(joinpath(pkgdir(JRunGTAP), "examples", "tariff_cut.jl"))
```

GTAP data are proprietary and distributed separately by the [GTAP Center](https://www.gtap.agecon.purdue.edu/).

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

## License

JRunGTAP is released under the [MIT License](LICENSE).

The licence covers this code only. GTAP data are not included and remain subject to the terms of the [GTAP Data Base license](https://www.gtap.agecon.purdue.edu/databases/default.asp).
