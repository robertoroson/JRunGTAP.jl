# Reference solutions

Results of RunGTAP's own solvers on the synthetic data in `../data`
(`gtapv7.exe` for `standard.zip`, `GTAPV7-ep.exe` for `power.zip`), exported
with SLTOHT. The `.cmf` files give the closure and the shocks; the Euler runs
use the same files with `Method = Euler; Steps = 6;`.

`standard_swap.cmf` adds two closure swaps (`standard_swap_euler.csv`).

Regenerate these files only if the synthetic data or the shocks change.
