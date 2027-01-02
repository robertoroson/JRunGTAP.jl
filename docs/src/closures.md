# Technology shocks and closure swaps

## Technology shocks (v7)

In GTAP v7 the technology variables `afe`, `ao`, `ava`, `af`, and `aint` are **endogenous**: each is defined by a decomposition equation that sums component shifters:

| User-friendly name | v7 equation | Exogenous component to shock |
|---|---|---|
| `afe[e, a, r]` | `afecom[e] + afesec[a] + afereg[r] + afeall[e,a,r]` | `afeall` |
| `ao[a, r]` | `aosec[a] + aoreg[r] + aoall[a,r]` | `aoall` |
| `ava[a, r]` | `avasec[a] + avareg[r] + avaall[a,r]` | `avaall` |
| `af[c, a, r]` | `afcom[c] + afsec[a] + afreg[r] + afall[c,a,r]` | `afall` |
| `aint[a, r]` | `aintsec[a] + aintreg[r] + aintall[a,r]` | `aintall` |

**You do not need to know this.** JRunGTAP transparently maps the user-friendly name to the correct exogenous field. Shocks and swaps accept either the short name or the RunGTAP name (`aoall`, `afall`, `aosec`, …):

```
shock  afe[Capital, ACTS, Taiwan]    = -5.0   # 5% capital productivity decline in all Taiwan sectors
shock  ao[Computer, Taiwan]          = -3.0   # 3% output tech decline in Taiwan Computer sector
shock  ava[Computer, Taiwan]         =  2.0   # 2% value-added tech gain
shock  aint[MacchIndus, Germania]    = -1.0   # 1% intermediate-input efficiency loss
```

The same transparent mapping applies to the **exog_in side of closure swaps** — you can write `ao`, `ava`, `afe`, `aint` directly:

```
swap  qo[Computer, Taiwan]    <-> ao[Computer, Taiwan]     # fix output, endogenise output tech
swap  qva[Computer, Taiwan]   <-> ava[Computer, Taiwan]    # fix VA quantity, endogenise VA tech
swap  qfe[Capital, Agr, Taiwan] <-> afe[Capital, Agr, Taiwan]  # fix factor demand, endogenise factor tech
swap  qint[Computer, Taiwan]  <-> aint[Computer, Taiwan]   # fix intermediates, endogenise bundle tech
```

> **Note on `af` (v7 only)**: although `af` works as a shock, it is **not supported as a swap instrument in v7**. `af` maps to `afall[c,a,r]`, which is only one additive component of the composite `afa` shifter. Because the solver can fix `qfa` by adjusting the other `afa` components, `afall` remains unconstrained and the swap has no effect. In **v6.2**, `af` is directly exogenous and works fine as a swap instrument: `swap qf[c,j,r] <-> af[c,j,r]`.

The set `ACTS` expands to all activities. Named elements, model sets, and user-defined sets all work as in any other shock or swap.

> **Background**: in v6.2 these variables were exogenous and could be shocked and swapped directly. In v7 the decomposition allows independent control of sector-neutral, region-neutral, and fully-specific tech change. All these components are exogenous; the short name refers to the `*all` one.

## Closure swaps (v7)

The `fix_at` value is a percentage change and, like a shock, applies once over all the steps of a multi-step solution. The standard closure is GTAP's default. Any endogenous variable can be fixed (moved to exogenous) by swapping it with an exogenous variable of the same dimension. The syntax in a `.cfg` file is:

```
swap <endo_var>[indices] <-> <exo_var>[indices]
swap <endo_var>[indices] <-> <exo_var>[indices] fix_at = <value>   # optional, default 0.0
```

The table below lists the most common closure swaps, following **Burfisher (2021) Table ME 3.4** (*Introduction to Computable General Equilibrium Models*, Cambridge University Press), with the v7 variable names used in JRunGTAP:

| Closure | Effect | Swap (v7) | Burfisher v6.22 equivalent |
|---|---|---|---|
| **Factor unemployment** | Fixes the nominal factor return; lets factor supply adjust | `pe[f, r] <-> qe[f, r]` | `qo(f,r) = pfactreal(f,r)` |
| **Export quantity control** | Fixes bilateral export volume; endogenises export tax | `qxs[c, r, s] <-> txs[c, r, s]` | `qxs(i,r,s) = txs(i,r,s)` |
| **Import quantity control** | Fixes bilateral import volume; endogenises bilateral tariff | `qxs[c, s, r] <-> tms[c, s, r]` | `qiw(i,s) = tm(i,s)` |
| **Insulate domestic production** | Fixes activity output; endogenises export subsidy | `qo[c, r] <-> tx[c, r]` | `qo(i,s) = tx(i,s)` |
| **Variable import levy** | Fixes domestic/world price ratio; endogenises aggregate import tariff | `pr[c, r] <-> tm[c, r]` | `pr(i,r) = tm(i,r)` |
| **Balanced government budget** | Fixes indirect tax revenue share; endogenises private consumption tax | `del_indtaxr[r] <-> tpreg[r]` | `tp(r) = del_ttaxr(r)` |
| **Government consumption change** | Fixes government utility; lets government demand shift absorb the change | `ug[r] <-> dpgov[r]` | `dpgov(r) = ug(r)` |
| **Fixed savings price** | Fixes regional savings price; lets savings demand shift adjust | `psave[r] <-> dpsave[r]` | `dpsave(r) = DTBALR(r)` |
| **Export volume targeting** | Fixes aggregate FOB export volume index; endogenises export tax | `qxw[c, r] <-> tx[c, r]` | `qxw(i,r) = tx(i,r)` |
| **Export price targeting** | Fixes aggregate FOB export price index; endogenises export tax | `pxw[c, r] <-> tx[c, r]` | `pxw(i,r) = tx(i,r)` |
| **Fix output, endogenise tech** | Fixes activity output at zero change; lets output-augmenting tech adjust | `qo[a, r] <-> ao[a, r]` | — |
| **Fix value-added, endogenise VA tech** | Fixes value-added quantity at zero change; lets VA tech adjust | `qva[a, r] <-> ava[a, r]` | — |
| **Fix intermediate input, endogenise tech** | Fixes total intermediate input demand; lets intermediate-bundle tech adjust | `qint[a, r] <-> aint[a, r]` | — |
| **Fix factor demand, endogenise factor tech** | Fixes a specific factor–activity demand; lets factor-augmenting tech adjust | `qfe[e, a, r] <-> afe[e, a, r]` | — |

Multiple swaps can be combined in a single experiment. For example, the unemployment closure for EU regions alongside standard tariff shocks:

```
model  = v7
method = gragg
steps  = 3

shock  tms[Electricity, Taiwan, Italia]  = 10.0
shock  tms[Electricity, China,  Italia]  =  5.0
# ... further shocks ...

swap   pe[UnSkLab, Italia]  <-> qe[UnSkLab, Italia]
swap   pe[UnSkLab, Francia] <-> qe[UnSkLab, Francia]
```

> **Note on v7 naming**: the aggregate private consumption tax is `tpreg` in v7 (as opposed to `tp` in v6.22). All other variable names in the table follow the v7 convention from Corong et al. (2017).
