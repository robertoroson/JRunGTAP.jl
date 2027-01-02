# Experiments

## Experiment config file

Each experiment is described by a plain-text `.cfg` file. Copy and edit [`templates/template.cfg`](https://github.com/robertoroson/JRunGTAP.jl/blob/main/templates/template.cfg):

```
# Model version
model  = v7           # v62 (default in .cfg files) | v7

# Method and accuracy
method = euler        # johansen | euler | gragg
steps  = 10           # number of sub-steps (euler and gragg only)

# Shocks: variable[index1, index2, ...] = percentage-point change
shock  tm[rice, Japan] = 50.0       # 50 pp tariff on rice imports into Japan

# Closure swaps (optional): endogenous <-> exogenous
# swap   rental[Japan] <-> qo_endw[Capital, Japan]   # long-run capital

# User-defined sets (optional)
# set agri = [rice, wheat, grains]
```

Variable names and index conventions are listed in [`templates/variables.txt`](https://github.com/robertoroson/JRunGTAP.jl/blob/main/templates/variables.txt); closure swaps are described in [Closure swaps (v7)](@ref).

A `shock` or `swap` statement that cannot be read or applied stops the run with an error, so that an experiment never runs without part of what you asked for. GEMPACK forms such as `select from file`, `uniform`, lists of values and `swap a = b` are not supported.

A multi-step solution applies the stated percentage change once: each sub-step takes an equal share of the change in levels, as GEMPACK does.

In v6.2, output technical change is shocked with `ao`. The numeraire is `pfactwld`, and `walraslack` is endogenous (it should solve to zero).

## Programmatic use — v7

```julia
using JRunGTAP

# Load GTAPv7 data
s7, d7, C7 = load_data_v7("mydata_v7.zip")

# Build a simple tariff experiment
exp = gtap_experiment("tariff_v7"; shocks = Dict("tm[1,1]" => 10.0), method = :euler, steps = 10)
sol7 = run_gtap_v7(exp, "mydata_v7.zip")

# Extract results
pds = get_result_v7(sol7, :pds)   # domestic commodity prices (nC × nR)
qo  = get_result_v7(sol7, :qo)    # activity output (nA × nR)
```

Or via config file with `model = v7`:
```
model  = v7
method = euler
steps  = 10
shock  tm[1,1] = 10.0
```

## Programmatic use — v6.2

```julia
using JRunGTAP

# Load data
s, d, C = load_data("mydata.zip")

# Parse a config file
method, steps, raw_shocks, raw_swaps, user_sets = parse_config("myexp.cfg")
shocks, swaps = resolve_config(raw_shocks, raw_swaps, user_sets, s)

# Run
exp = gtap_experiment("mydata.zip"; shocks=shocks, swaps=swaps, method=method, steps=steps)
sol = run_gtap(exp)

# Inspect and export
show_results(sol)
export_results(sol, "myexp.csv")
```

## GTAP-Power

GTAP-Power is not a separate setting. With `model = v7`, the loader switches on the energy and electricity nests when the data contain all of the headers `ELYF`, `EBLF`, `EPLF`, `EGNF` and `EFEN`, and prints `GTAPv7-E / GTAP-Power energy nests activated`. The formulation follows RunGTAP's GTAPv7-E + Power model (`gtapv7-ep.tab`), with nests in production and in private, government and investment demand.

- With only some of those headers, a warning names the missing ones and the data are loaded as standard v7 (which fails if the parameters are shaped for Power).
- Power data run as v6.2 stop with an error.
- The investment electricity nests are Leontief, reproducing the behaviour of `gtapv7-ep.tab`.
- Carbon taxes and CO2 accounting are not implemented.
