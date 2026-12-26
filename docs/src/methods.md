# Solution methods and validation

## Solution methods

| Method | Config keyword | `steps` | Accuracy | Jacobian builds |
|---|---|---|---|---|
| Johansen | `johansen` | — | O(shock) | 1 (total) |
| Euler | `euler` | N | O(1/N) | N |
| Gragg (midpoint) | `gragg` | N | O(1/N²) | 2N |
| Gragg + Richardson | `gragg` | 6, 9, 12, … | O(1/N⁴)+ | 2(n+2n+3n)=12n |

This Gragg option is a midpoint scheme, not GEMPACK's modified midpoint, so its results differ somewhat from RunGTAP's Gragg. Use Euler when you want to compare with RunGTAP step for step.

**Richardson extrapolation** is activated automatically when `steps` is a multiple of 3 and ≥ 6. The solver runs three Gragg passes at n, 2n, and 3n sub-steps (where n = steps/3) and combines them via barycentric Lagrange interpolation in 1/n² to eliminate the leading O(h²) error term. With `steps = 6` (passes at 2, 4, 6 steps) the result is generally more accurate than plain Gragg with `steps = 12`.

For small shocks (< 5 pp), Johansen is adequate. For large shocks, `gragg` with `steps = 6` or `steps = 9` (Richardson) is recommended.

### v7 Jacobian: direct analytical builder

The default Jacobian builder (`gtap_jacobian_analytical_v7.jl`) constructs the GTAPv7 system matrix analytically by reading each coefficient directly from the data. A build takes about a second or less for typical aggregations; the matrix is kept in memory for the session.

`gtap_analytical_v7.jl` provides an alternative builder that caches the sparsity pattern on the first call and subsequently uses **greedy column colouring** with compressed finite differences. Columns that share no common row are probed simultaneously in a single residual evaluation. Because the model is exactly linear in percentage changes, compressed FD is numerically exact. Typical GTAP datasets reach 20–50 colour groups, giving a 2000–5000× speedup over column-by-column probing for subsequent Euler/Gragg sub-steps.

## Validation against RunGTAP

Results were compared with the GEMPACK executables of **RunGTAP 3.75** on the same data, shocks and closure.

| Model | RunGTAP model | Tests | Agreement |
|---|---|---|---|
| v6.2 | `gtap.exe` | Johansen single shocks; 6-step Euler, combined shocks (v6 elasticities) | about 2e-6 |
| v7 | `gtapv7.exe` | Johansen and 6-step Euler, combined shocks | about 2e-6 |
| GTAP-Power | `GTAPV7-ep.exe` | Johansen single shocks and Euler | close agreement on core variables |

Differences are in percentage points. Known exceptions:

- variables attached to zero flows (inactive cells) can differ;
- in multi-step v7 solutions, some derived reporting aggregates are approximate, and `pxwwld` is not computed;
- the Gragg scheme differs from GEMPACK's, so compare with RunGTAP using Johansen or Euler.

## Tests

```julia
import Pkg; Pkg.test("JRunGTAP")
```

The tests need no GTAP data. They use two small invented data sets in
`test/data/` (built by `test/make_data.jl`) and compare Johansen and Euler
solutions with those of RunGTAP on the same files (`test/reference/`). They also
check the analytical Jacobians against finite differences, numeraire
homogeneity, Walras' law, closure swaps and the HAR reader.
