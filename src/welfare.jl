# =============================================================================
# welfare.jl — equivalent variation, as in GTAP.TAB (section "Equivalent
# Variation"): the income that, at benchmark prices, gives the same utility.
# The demand system is evaluated at benchmark coefficients, so the result is
# exact for Johansen and an approximation for multi-step solutions.
# =============================================================================

# Value of an exogenous variable in region r: shocked, or endogenised by a swap
function _exog_value(sol, name, r)
    spec = "$name[$r]"
    haskey(sol.experiment.shocks, spec) && return sol.experiment.shocks[spec]
    for (col, s) in sol.swap_in
        s == spec && return sol.x_endo[col]
    end
    0.0
end

"""
    _welfare(sol, u, XW, EY) → (; yev, ueprivev, EV)

`u` is the utility change by region; `XW` (expansion-parameter weighted budget
shares) and `EY` (income elasticities) are (commodity, region) matrices.
"""
function _welfare(sol, u, XW, EY)
    C = sol.C
    nR = length(u)
    yev = zeros(nR); ueprivev = zeros(nR)
    for r in 1:nR
        pop, au, dpp, dpg, dps = (_exog_value(sol, n, r)
                                  for n in ("pop", "au", "dppriv", "dpgov", "dpsave"))
        yev[r] = C.UTILELAS[r] * (u[r] - au) + pop
        dpavev = C.XSHRPRIV[r]*dpp + C.XSHRGOV[r]*dpg + C.XSHRSAVE[r]*dps
        κ = sum(XW[i,r] * (EY[i,r] - 1) for i in axes(XW, 1))
        D = yev[r] - pop - dpavev + dpp
        ueprivev[r] = κ * D / (1 + κ * (1 - C.XSHRPRIV[r]))
    end
    (; yev, ueprivev, EV = C.INCOME .* yev ./ 100)
end

# % change of a price relative to another. In multi-step solutions both changes
# are cumulated, so the ratio is compounded rather than differenced.
_relprice(sol, a, b) = sol.experiment.method == :johansen ? a - b :
    100 * ((1 + a/100) / (1 + b/100) - 1)

_welfare_v62(sol, u) = _welfare(sol, u, sol.C.XWCONSHR, sol.C.EY)
_welfare_v7(sol, u) = sol.C.ED === nothing ?
    _welfare(sol, u, sol.C.XWCONSHR, sol.C.EY) :
    _welfare(sol, u, sol.C.ED.pcde.XW, sol.C.ED.pcde.EY)      # Power: top nest
