using Test
using JRunGTAP
const J = JRunGTAP

include("har_writer.jl")

# Work on copies, so that cached Jacobians do not end up in the source tree
const DATA = mktempdir()
for f in ("standard.zip", "power.zip")
    cp(joinpath(@__DIR__, "data", f), joinpath(DATA, f))
end
const STANDARD = joinpath(DATA, "standard.zip")
const POWER    = joinpath(DATA, "power.zip")

const SHOCKS_STANDARD = ["tms[Mfg,North,South]" => -10.0, "tx[Food,North]" => -5.0,
    "ams[Mfg,East,North]" => 5.0, "tpreg[South]" => 5.0, "aoall[Svc,East]" => 3.0]
const SHOCKS_POWER = ["afall[Coal,Mfg,North]" => -10.0, "aoall[SolarP,South]" => 10.0,
    "tms[Gas,North,South]" => -5.0, "tx[CoalBL,North]" => -5.0, "aoall[Mfg,South]" => 2.0]

# Reporting aggregates are computed from benchmark weights, so in multi-step
# solutions they only approximate RunGTAP; they are checked for Johansen only.
const APPROXIMATE_IN_MULTISTEP = Set(["vgdp", "pgdp", "qgdp", "psw", "pdw", "tot",
    "del_tbal", "EV", "yev", "ueprivev", "pfactreal", "pebfactreal"])

# ── Helpers ──────────────────────────────────────────────────────────────────

experiment(shocks, method, steps, s) = J.gtap_experiment("test";
    shocks = J.resolve_config(shocks, Tuple{String,String,Float64}[],
                              Dict{String,Vector{String}}(), s)[1],
    method, steps)

function solve_v7(zip, shocks, method = :johansen, steps = 1)
    s = J.load_data_v7(zip)[1]
    J.run_gtap_v7(experiment(shocks, method, steps, s), zip)
end

# export_results → Dict((variable, dim1, dim2, dim3) => value)
function exported(sol)
    file = tempname()
    J.export_results(sol, file; skip_zeros = false, digits = 7)
    lines = readlines(file)
    head  = split(lines[1], ',')
    iv = findfirst(==("variable"), head); ix = findfirst(==("pct_change"), head)
    Dict(begin
             f = split(line, ',')
             dims = [i <= ix - 1 ? String(f[i]) : "" for i in iv+1:iv+3]
             (String(f[iv]), dims...) => parse(Float64, f[ix])
         end for line in lines[2:end])
end

# Compare with a RunGTAP reference; returns (number compared, worst deviations)
function compare(sol, reference; skip = Set{String}(), tol = 2e-5)
    got = exported(sol)
    for (k, v) in collect(got)
        k[1] == "EV_mn_USD" && (got[("EV", k[2:4]...)] = v)
    end
    n = 0; bad = String[]
    for line in readlines(joinpath(@__DIR__, "reference", reference))[2:end]
        f = String.(split(line, ','))
        var, dims, ref = f[1], f[2:4], parse(Float64, f[5])
        var in skip && continue
        key = (var, dims...)
        # in Power mode, firms' subproduct variables are exported as qfas, pfas, …
        haskey(got, key) || (key = (var * "s", dims...))
        haskey(got, key) || continue
        n += 1
        abs(got[key] - ref) <= tol * max(1, abs(ref)) ||
            push!(bad, "$var[$(join(dims, ','))]: $(got[key]) vs $ref")
    end
    n, first(bad, 10)
end

# Largest difference between the analytical Jacobian and central differences of F
function jacobian_error(A, F, n; h = 1e-5)
    x = zeros(n); worst = 0.0
    for j in 1:n
        x[j] = h;  up = F(x)
        x[j] = -h; down = F(x)
        x[j] = 0.0
        column = (up .- down) ./ 2h
        scale  = max(1.0, maximum(abs, column))
        worst  = max(worst, maximum(abs, Vector(A[:, j]) .- column) / scale)
    end
    worst
end

function values_of(res, var)
    v = [v for (k, v) in res if k[1] == var]
    isempty(v) && error("no results for variable $var")
    v
end

# ── Tests ────────────────────────────────────────────────────────────────────

@testset "JRunGTAP" begin

@testset "HAR reader" begin
    a = Float64.(reshape(1:24, 2, 3, 4)); a[2, :, :] .= 0
    dims = ["A" => ["a1", "a2"], "B" => ["b1", "b2", "b3"], "C" => ["c1", "c2", "c3", "c4"]]
    file = tempname()
    open(file, "w") do io
        write_strings(io, "STR", "strings", ["x", "yz"])
        write_strings(io, "NONE", "empty set", String[])
        write_real(io, "FULL", "full", "F", dims, a)
        write_real(io, "PAGE", "paged", "P", dims, a; pages = 3)
        write_real(io, "SPRS", "sparse", "S", dims, a; sparse = true)
        write_real(io, "ONE", "size-one dimension", "O", ["M" => ["m"], dims[1]], [1.5, 2.5])
        write_real(io, "SCAL", "scalar", "K", [], [6.0])
        write_int(io, "INT", "integers", [1 2; 3 4])
    end
    d = J.read_har(file)
    @test d["STR"] == ["x", "yz"]
    @test isempty(d["NONE"])
    @test d["FULL"] == a
    @test d["PAGE"] == a
    @test d["SPRS"] == a
    @test size(d["ONE"]) == (1, 2)
    @test d["SCAL"] == [6.0]
    @test d["INT"] == [1 2; 3 4]
end

@testset "GTAP v7 ($name)" for (name, zip, shocks) in
        (("standard", STANDARD, SHOCKS_STANDARD), ("Power", POWER, SHOCKS_POWER))

    s, d, C = J.load_data_v7(zip)
    prefix = name == "Power" ? "power" : "standard"
    n = J.n_endog_v7(s)
    exog = J.make_exog_zero_v7(s)
    F(x) = J.F_core_v7(x, exog, d, s, C)

    @test (C.ED !== nothing) == (name == "Power")
    @test maximum(abs, F(zeros(n))) < 1e-8                  # benchmark solves the model
    @test jacobian_error(J.build_A_v7_analytical(d, s, C), F, n) < 1e-4

    @testset "Johansen vs RunGTAP" begin
        sol = solve_v7(zip, shocks)
        count, bad = compare(sol, "$(prefix)_johansen.csv")
        @test count > (name == "Power" ? 2000 : 650)
        @test bad == String[]
        @test maximum(abs, J.get_result_v7(sol, :walraslack)) < 1e-6       # Walras' law
    end

    @testset "Euler vs RunGTAP" begin
        sol = solve_v7(zip, shocks, :euler, 6)
        count, bad = compare(sol, "$(prefix)_euler.csv"; skip = APPROXIMATE_IN_MULTISTEP)
        @test count > (name == "Power" ? 1850 : 600)
        @test bad == String[]
    end

    @testset "Gragg accuracy" begin
        fine  = exported(solve_v7(zip, shocks, :euler, 200))
        gragg = exported(solve_v7(zip, shocks, :gragg, 6))
        for var in ("qo", "qxs", "pds", "peb", "u")
            @test all(isapprox(gragg[k], v; atol = 0.05) for (k, v) in fine if k[1] == var)
        end
    end

    @testset "numeraire homogeneity ($method)" for method in (:euler, :gragg)
        res = exported(solve_v7(zip, ["pfactwld" => 10.0], method, 4))
        tol = 1e-5
        for p in ("pds", "pms", "pfob", "pcif", "peb", "ppriv")
            @test all(v -> isapprox(v, 10; atol = tol), values_of(res, p))
        end
        for q in ("qo", "qxs", "qfa", "qpa", "u")
            @test all(v -> abs(v) < tol, values_of(res, q))
        end
    end
end

@testset "GTAP v6.2" begin
    J.load_data(STANDARD)
    s, d, C = J._DATA_CACHE[]
    n = J.n_endog(s)
    exog = J.make_exog_zero(s)
    F(x) = J.F_core(x, exog, d, s, C)
    @test maximum(abs, F(zeros(n))) < 1e-8
    # covers the capital accumulation equation when Capital is not the first endowment
    @test jacobian_error(J.build_A_analytical(d, s, C), F, n) < 1e-4

    solve(shocks, method, steps) = J.run_gtap(experiment(shocks, method, steps, s))
    res = exported(solve(["pfactwld" => 10.0], :euler, 4))
    for p in ("pm", "pms", "pcif", "ppriv")
        @test all(v -> isapprox(v, 10; atol = 1e-5), values_of(res, p))
    end
    for q in ("qo_prod_cgds", "qxs", "u")
        @test all(v -> abs(v) < 1e-5, values_of(res, q))
    end

    shocks = ["tms[Mfg,North,South]" => -10.0]
    base     = solve(shocks, :johansen, 1)
    johansen = exported(base)
    euler    = exported(solve(shocks, :euler, 8))
    gragg    = exported(solve(shocks, :gragg, 8))
    flow = ("qxs", "Mfg", "North", "South")
    @test maximum(abs, J.get_result(base, :walraslack)) < 1e-6
    @test johansen[flow] > 0                                # a tariff cut raises imports
    @test isapprox(euler[flow], gragg[flow]; rtol = 0.02)
end

# Halving the step length must cut the change in a Gragg solution about four
# times (second order); a first-order scheme only halves it.
function gragg_order(solve)
    res = [exported(solve(n)) for n in (2, 4, 8)]
    keys_ = [k for k in keys(res[1]) if k[1] in ("qo", "qo_prod_cgds", "qxs", "pm", "pds", "u")]
    change(a, b) = maximum(abs(a[k] - b[k]) for k in keys_)
    change(res[1], res[2]) / change(res[2], res[3])
end

@testset "Gragg order of convergence" begin
    shocks = ["tms[Mfg,North,South]" => -30.0, "tx[Food,North]" => -10.0]
    @test gragg_order(n -> solve_v7(STANDARD, shocks, :gragg, n)) > 3
    @test gragg_order(n -> solve_v7(POWER, ["tms[Gas,North,South]" => -30.0,
        "tx[CoalBL,North]" => -10.0], :gragg, n)) > 3
    J.load_data(STANDARD)
    s = J._DATA_CACHE[][1]
    @test gragg_order(n -> J.run_gtap(experiment(shocks, :gragg, n, s))) > 3
end

@testset "closure swaps in multi-step solutions" begin
    s = J.load_data_v7(STANDARD)[1]
    names = Dict{String,Vector{String}}()
    shocks = ["tms[Mfg,North,South]" => -10.0]
    swaps = J.resolve_config(Pair{String,Float64}[],
        [("qxw[Food,North]", "tx[Food,North]", 25.0), ("qo[Mfg,East]", "aoall[Mfg,East]", -15.0)],
        names, s)[2]
    sh = J.resolve_config(shocks, Tuple{String,String,Float64}[], names, s)[1]
    sol = J.run_gtap_v7(J.gtap_experiment("swap"; shocks = sh, swaps, method = :euler, steps = 6), STANDARD)
    count, bad = compare(sol, "standard_swap_euler.csv"; skip = APPROXIMATE_IN_MULTISTEP)
    @test count > 550
    @test bad == String[]

    # shock a tax, then fix the export volume it gives: the same tax must come back
    J.load_data(STANDARD)
    s62 = J._DATA_CACHE[][1]
    for method in (:euler, :gragg)
        a = solve_v7(STANDARD, ["tx[Food,North]" => -20.0], method, 6)
        swap = J.Swap("qxw[1,1]", "tx[1,1]"; fix_at = J.get_result_v7(a, :qxw)[1, 1])
        b = J.run_gtap_v7(J.gtap_experiment("back"; swaps = [swap], method, steps = 6), STANDARD)
        @test J.get_result_v7(b, :tx) ≈ -20 atol = 0.02

        a = J.run_gtap(experiment(["txs[Mfg,North,South]" => -20.0], method, 6, s62))
        swap = J.Swap("qxs[2,1,2]", "txs[2,1,2]"; fix_at = J.get_result(a, :qxs)[2, 1, 2])
        b = J.run_gtap(J.gtap_experiment("back"; swaps = [swap], method, steps = 6))
        @test J.get_result(b, :txs) ≈ -20 atol = 0.02
    end
end

@testset "shocks that cannot be applied stop the run" begin
    parse(text) = (f = tempname() * ".cmf"; write(f, text); J.parse_config(f))
    for bad in ("Shock tms = select from file x.shk header \"TMS\";",
                "Shock aoall(\"Svc\",\"East\") = uniform 5;",
                "Shock tpreg = 5 3 2;",
                "Shock tpreg(\"South\")\n  = 5;",
                "swap qo(\"Food\",\"North\") = aoall(\"Food\",\"North\");")
        @test_throws ErrorException parse(bad)
    end
    raw = parse("Shock tpreg(\"South\") = 5.; Shock tx(\"Food\",\"North\") = -.5;")[3]
    @test last.(raw) == [5.0, -0.5]

    s = J.load_data_v7(STANDARD)[1]
    # an endogenous variable cannot be shocked
    @test_throws ErrorException J.run_gtap_v7(
        experiment(["qo[Food,North]" => 1.0], :johansen, 1, s), STANDARD)
    # a mistyped element in a user-defined set
    @test_throws ErrorException J.resolve_config(["tpreg[mine]" => 1.0],
        Tuple{String,String,Float64}[], Dict("mine" => ["South", "Nroth"]), s)
end

@testset "configuration files and closure swaps" begin
    cfg = tempname() * ".cfg"
    write(cfg, """
        model = v7
        method = euler
        steps = 3
        shock tms[Mfg,North,South] = -10
        shock pfactwld = 2
        """)
    method, steps, raw_shocks = J.parse_config(cfg)
    @test (method, steps) == (:euler, 3)
    @test length(raw_shocks) == 2
    res = exported(solve_v7(STANDARD, raw_shocks, method, steps))
    # raising the numeraire by 2% raises prices by 2% on top of the other shock
    # (up to the discretisation error of a three-step solution)
    other = exported(solve_v7(STANDARD, raw_shocks[1:1], method, steps))
    key = ("pds", "Food", "North", "")
    @test res[key] ≈ 100 * (1.02 * (1 + other[key] / 100) - 1) atol = 0.02

    # Swap: fix an export volume at the value a tax shock gives it and let the
    # tax adjust; the solution must be the one obtained by shocking the tax
    base = solve_v7(STANDARD, ["tx[Food,North]" => -5.0])
    target = J.get_result_v7(base, :qxw)[1, 1]
    swap = J.Swap("qxw[1,1]", "tx[1,1]", target)
    sol = J.run_gtap_v7(J.gtap_experiment("swap"; swaps = [swap]), STANDARD)
    a, b = exported(sol), exported(base)
    @test a[("qfd", "Food", "Food", "North")] ≈ b[("qfd", "Food", "Food", "North")] atol = 1e-5
    @test a[("u", "North", "", "")] ≈ b[("u", "North", "", "")] atol = 1e-5
end

end
