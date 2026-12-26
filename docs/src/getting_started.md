# Getting started

## Installation

JRunGTAP is distributed via a custom Julia registry. Add the registry once per machine, then install as usual:

```julia
using Pkg
Pkg.Registry.add(url = "https://github.com/robertoroson/JRunGTAPRegistry.git")
Pkg.add("JRunGTAP")
```

The registry step is a one-time setup. After that, `Pkg.update()` will also pick up future JRunGTAP releases automatically.

If you prefer to install directly from GitHub without adding the registry:

```julia
Pkg.add(url = "https://github.com/robertoroson/JRunGTAP.jl.git")
```

Or, if you have cloned the repository and want to develop it locally:

```julia
Pkg.develop(path = "/path/to/JRunGTAP")
```

JRunGTAP is written entirely in Julia (1.9 or later); no Python installation is needed. The only external dependency, `ZipArchives`, is installed automatically.

## Try it without GTAP data

The package includes a small invented data set and an example that applies a
tariff cut to it:

```julia
using JRunGTAP
include(joinpath(pkgdir(JRunGTAP), "examples", "tariff_cut.jl"))
```

It prints a few results and writes all of them to `tariff_cut.csv` in the
current folder. See [`examples/tariff_cut.jl`](https://github.com/robertoroson/JRunGTAP.jl/blob/main/examples/tariff_cut.jl).

## Data

JRunGTAP reads data from a **GTAPAgg3** zip archive. This archive is produced by the GTAPAgg3 aggregation software and must contain:

- `sets.har` — set definitions
- `basedata.har` — benchmark flow data
- `default.prm` — elasticity parameters

Both loaders read the version 7 GTAPAgg3 format (headers such as `VDFB`, `VDPB`, `EVFB`); the v6.2 model maps these data onto its own structure. GTAP-Power additionally needs the Power headers described under [GTAP-Power](@ref).

GTAP data are proprietary and distributed separately by the [GTAP Center](https://www.gtap.agecon.purdue.edu/).

## Interactive runner

```julia
using JRunGTAP
run_gtap_interactive()
```

The interactive runner will prompt you for:
1. The path to your GTAPAgg3 zip file. It is asked on every run; from the second run on, pressing Enter keeps the last one.
2. The name of an experiment (reads `<name>.cfg`, `.cmf` or `.exp`, writes `<name>.csv`).

Each run prints the model being solved (`GTAP v6.2`, `GTAP v7 (standard)` or `GTAP v7 Power`). A `.cfg` file without a `model` line runs v6.2; `.cmf` and `.exp` files default to v7.

> **Backward compatibility:** `include("RunGTAP.jl")` and `include("jrungtap.jl")` still work as before — they activate the package environment and load `JRunGTAP` for you.
