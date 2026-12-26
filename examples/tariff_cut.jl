# A first JRunGTAP simulation. It needs no GTAP data: it uses the small invented
# world economy shipped with the package (regions North, South and East;
# commodities Food, Mfg and Svc).
#
# Experiment: South removes 10% of the power of its tariff on manufactures
# imported from North.
#
# Run it from the Julia prompt:
#
#     using JRunGTAP
#     include(joinpath(pkgdir(JRunGTAP), "examples", "tariff_cut.jl"))

using JRunGTAP
using Printf

# 1. Load the data (a GTAPAgg3-style zip archive; use your own file here)
data = joinpath(pkgdir(JRunGTAP), "test", "data", "standard.zip")
sets, _, _ = load_data_v7(data)

# 2. Define the shocks, with element names as in RunGTAP
shocks, _ = resolve_config(["tms[Mfg,North,South]" => -10.0],
                           Tuple{String,String,Float64}[],    # no closure swaps
                           Dict{String,Vector{String}}(),     # no user-defined sets
                           sets)

# 3. Solve, first in one linear step and then in several
johansen = run_gtap_v7(gtap_experiment("tariff cut"; shocks, method = :johansen), data)
euler    = run_gtap_v7(gtap_experiment("tariff cut"; shocks, method = :euler, steps = 8), data)

# 4. Show some results (% changes; EV in million USD)
north, south = 1, 2
mfg = 2
println("\n                                        Johansen     Euler (8 steps)")
for (label, value) in (
        "Mfg exports, North to South (qxs)" => sol -> get_result_v7(sol, :qxs)[mfg, north, south],
        "Mfg output in South (qo)"          => sol -> get_result_v7(sol, :qo)[mfg, south],
        "Utility in South (u)"              => sol -> get_result_v7(sol, :u)[south],
        "Utility in North (u)"              => sol -> get_result_v7(sol, :u)[north],
        "Welfare of South (EV)"             => sol -> gtap_derived_v7(sol)[:EV][south])
    @printf("%-38s %9.4f %15.4f\n", label, value(johansen), value(euler))
end

# 5. Save all results of the multi-step solution
output = joinpath(pwd(), "tariff_cut.csv")
export_results(euler, output)
