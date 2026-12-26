# Results

## On-screen summary

After each run, `show_results` prints:

1. **Regional welfare table** — one row per region, plus a WORLD total:
   - `welfare(u)` — percentage change in utility.
   - `income(y)` — percentage change in regional household income.
   - `CPI(p)` — percentage change in the consumer price index.
   - `EV (mn USD)` — equivalent variation in million USD, computed as in `GTAP.TAB`: the change in income at benchmark prices that gives the same utility change (exact for Johansen; an approximation for Euler/Gragg).
2. **Swapped-in variables** — the endogenous value of any variable moved to endogenous by a closure swap.
3. **Validation checks** — Walras' law, income–expenditure balance, factor market clearing.

Multi-dimensional results (quantities, prices, trade flows) are not printed on screen — use `get_result` / `get_result_v7` or the CSV export to inspect them.

## CSV output

`export_results(sol, "name.csv")` writes a file with columns:

```
experiment, variable, dim1, dim2, dim3, dim4, pct_change
```

All values are percentage changes (the linearised model's native unit). Non-zero entries only are written by default (`skip_zeros=true`). The file covers three classes of variables:

### 1. Endogenous solution variables

All variables solved as part of the GTAP system.

**v7 key groups (~80 variables):**

| Group | Variables |
|---|---|
| Firm quantities | `qo`, `qva`, `qint`, `qfa`, `qfe`, `qfd`, `qfm`, `qca` |
| Firm prices | `po`, `pva`, `pint`, `pfa`, `pfe`, `pfd`, `pfm`, `pca`, `pb`, `ps` |
| Commodity supply | `qc`, `pds`, `qds` |
| Income & welfare | `y`, `yp`, `yg`, `u`, `up`, `ug`, `p`, `ppriv`, `pgov` |
| Final demand — private | `qpa`, `qpd`, `qpm`, `ppa`, `ppd`, `ppm` |
| Final demand — government | `qga`, `qgd`, `qgm`, `pga`, `pgd`, `pgm` |
| Final demand — investment | `qia`, `qid`, `qim`, `pia`, `pid`, `pim`, `qinv`, `pinv`, `qsave`, `psave` |
| Trade | `qxs`, `qms`, `pms`, `pfob`, `pcif`, `pmds`, `pr`, `qst`, `pt` |
| Endowments | `pe`, `pes`, `peb`, `qes`, `rental` |
| Capital dynamics | `ke`, `kb`, `rorc`, `rore` |
| Technology | `ao`, `ava`, `afa`, `afe`, `aint` |
| Tax instruments (effective) | `tpd`, `tpm` |

**v6.2 key groups:** same trade, welfare, and firm modules with v6.2 variable names (`qp`, `qg`, `qcgds`/`pcgds` for investment, `pfe`/`qfe` for factor demands, `pmes_slug`/`qoes_slug` for sluggish endowments).

### 2. Derived reporting aggregates

Computed post-solution by `gtap_derived_v7` / `gtap_derived_v62`, matching the RunGTAP Results tab. The same set of variables is available for both model versions; dimension names follow the model's own sets (COMM/REG for v7, TRAD_COMM/REG for v6.2).

> **Note on `pxw` and `qxw`**: these two variables are **proper endogenous variables** (not just post-solution aggregates). They are defined by equations in the Jacobian system and can be swapped in closure experiments, matching the original RunGTAP behaviour. All other derived aggregates below are still computed post-solution.

| Group | Variables | Dimensions | Description |
|---|---|---|---|
| Export price & volume | `pxw`, `qxw`, `vxwfob` | COMM × REG | Commodity export price, volume, FOB value (% ch.) — `pxw`/`qxw` are endogenous and swappable |
| Regional export aggregates | `pxwreg`, `qxwreg`, `vxwreg` | REG | Regional export price, volume, value |
| World export aggregates | `pxwcom`, `qxwcom`, `vxwcom` | COMM | World export price, volume, value by commodity |
| Import price & volume | `pmw`, `qmw`, `vmwcif` | COMM × REG | Commodity import price, volume, CIF value (% ch.) |
| Regional import aggregates | `pmwreg`, `qmwreg`, `vmwreg` | REG | Regional import price, volume, value |
| World import aggregates | `pmwcom`, `qmwcom`, `vmwcom` | COMM | World import price, volume, value by commodity |
| World commodity | `pw`, `qow`, `valuew` | COMM | World price, supply quantity, supply value |
| Trade balance | `del_tbal`, `del_tbalc`, `del_tbalry` | REG / COMM×REG / REG | Dollar change in X−M; by commodity; as % of world income |
| Terms of trade | `psw`, `pdw`, `tot` | REG | Export price index, import price index, terms of trade |
| GDP | `vgdp`, `pgdp`, `qgdp` | REG | Nominal GDP, deflator (CPI), real GDP |
| Factor prices | `pfactreal` | ENDW × ACTS × REG | Factor price relative to the private consumption price (v7: `pes`; v6.2: `pm`, ENDW × REG) |
| Factor prices | `pebfactreal` | ENDWMS × REG | Mobile/sluggish basic price relative to the private consumption price (v7 only) |
| Value added | `compvalad` | ACTS × REG | Composition of value added (= `qva`) |
| Welfare | `EV` | REG | Equivalent variation, mn USD |
| Welfare | `ueprivev`, `yev` | REG | EV calculation components |

> **Note**: `vgdp`, `vxwfob`, etc. are percentage changes, not dollar amounts. `del_tbal` and `EV` are dollar changes (mn USD). `del_tbalry` is a ratio (%).

### 3. Swapped-in variables

Any variable moved to endogenous by a closure swap is written as `swapped_in` rows, with the variable name in `dim1`.

### Programmatic access to derived aggregates

Derived aggregates are accessible via `get_result` / `get_result_v7` exactly like any endogenous variable:

```julia
# v7
qxw  = get_result_v7(sol7, :qxw)   # (nC × nR) export volume index
tot  = get_result_v7(sol7, :tot)   # (nR,)     terms of trade
EV   = get_result_v7(sol7, :EV)    # (nR,)     equivalent variation, mn USD

# v6.2
qxw  = get_result(sol, :qxw)       # (nT × nR) export volume index
qgdp = get_result(sol, :qgdp)      # (nR,)     real GDP
EV   = get_result(sol, :EV)        # (nR,)     equivalent variation, mn USD
```

Or access the full dict directly:

```julia
derived7  = gtap_derived_v7(sol7)   # Dict{Symbol, Array}  (v7)
derived62 = gtap_derived_v62(sol)   # Dict{Symbol, Array}  (v6.2)
```
