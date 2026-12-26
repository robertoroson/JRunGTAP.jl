# Builds the synthetic test data in test/data/. All numbers are invented: they
# describe a small balanced world economy and are not derived from GTAP data.
# Run from the repository root:   julia --project=. test/make_data.jl
using ZipArchives: ZipWriter, zip_newfile
include("har_writer.jl")

# Deterministic "random" number in [lo, hi] (independent of the Julia version)
vary(lo, hi, k...) = lo + (hi - lo) * mod(sum(i * 0.6180339887 * k[i] for i in eachindex(k)) +
                                           0.137 * prod(k), 1.0)

function economy(REG, COMM, ENDW; margin)
    nC, nR, nE = length(COMM), length(REG), length(ENDW)
    m    = findfirst(==(margin), COMM)
    size_ = [1.0, 1.6, 0.7, 1.2, 0.9][1:nR]                 # economy sizes
    share(x) = x ./ sum(x)

    # ── intermediate inputs: purchaser value per unit of output ──────────────
    io_tot = [vary(0.2, 1.0, c, a) for c in 1:nC, a in 1:nC, r in 1:nR]
    io_sum = [vary(0.35, 0.55, a, r) for a in 1:nC, r in 1:nR]
    for a in 1:nC, r in 1:nR
        io_tot[:, a, r] .*= io_sum[a, r] / sum(io_tot[:, a, r])
    end
    msh   = [vary(0.10, 0.35, c, r) for c in 1:nC, r in 1:nR]   # import share
    # ── tax rates ────────────────────────────────────────────────────────────
    to  = [vary(-0.02, 0.08, c, r) for c in 1:nC, r in 1:nR]
    tfd = [vary(0.00, 0.10, c, a, r) for c in 1:nC, a in 1:nC, r in 1:nR]
    tfm = [vary(0.00, 0.12, a, c, r) for c in 1:nC, a in 1:nC, r in 1:nR]
    tpd = [vary(0.02, 0.15, c, r, 2) for c in 1:nC, r in 1:nR]
    tpm = [vary(0.02, 0.18, c, r, 3) for c in 1:nC, r in 1:nR]
    tgd = [vary(0.00, 0.05, c, r, 4) for c in 1:nC, r in 1:nR]
    tgm = [vary(0.00, 0.06, c, r, 5) for c in 1:nC, r in 1:nR]
    tid = [vary(0.00, 0.08, c, r, 6) for c in 1:nC, r in 1:nR]
    tim = [vary(0.00, 0.09, c, r, 7) for c in 1:nC, r in 1:nR]
    tm  = [vary(0.00, 0.20, c, s, d) for c in 1:nC, s in 1:nR, d in 1:nR]
    tx  = [vary(-0.03, 0.05, s, c, d) for c in 1:nC, s in 1:nR, d in 1:nR]
    mrg = [c == m ? 0.0 : vary(0.03, 0.15, c, s, d) for c in 1:nC, s in 1:nR, d in 1:nR]

    # ── final demand at purchaser prices ─────────────────────────────────────
    fd(total, k) = hcat([100 * size_[r] * total .* share([vary(0.3, 1.0, c, r, k) for c in 1:nC]) for r in 1:nR]...)
    PP, GG, II = fd(0.60, 1), fd(0.17, 2), fd(0.23, 3)
    VDPP, VMPP = PP .* (1 .- msh), PP .* msh
    VDGP, VMGP = GG .* (1 .- 0.3msh), GG .* 0.3msh
    VDIP, VMIP = II .* (1 .- msh), II .* msh
    VDPB, VMPB = VDPP ./ (1 .+ tpd), VMPP ./ (1 .+ tpm)
    VDGB, VMGB = VDGP ./ (1 .+ tgd), VMGP ./ (1 .+ tgm)
    VDIB, VMIB = VDIP ./ (1 .+ tid), VMIP ./ (1 .+ tim)
    src = [share([(s == d ? 0.15 : 1.0) * size_[s] * vary(0.4, 1.0, c, s, d) for s in 1:nR])[s]
           for c in 1:nC, s in 1:nR, d in 1:nR]                 # import sources

    # ── solve the market balances for output by iteration ────────────────────
    x = fill(100.0, nC, nR)
    VDFP = zeros(nC, nC, nR); VMFP = similar(VDFP); VDFB = similar(VDFP); VMFB = similar(VDFP)
    VMSB = zeros(nC, nR, nR); VCIF = similar(VMSB); VFOB = similar(VMSB); VXSB = similar(VMSB)
    VST = zeros(1, nR)
    for _ in 1:400
        for c in 1:nC, a in 1:nC, r in 1:nR
            v = io_tot[c, a, r] * x[a, r]
            VDFP[c, a, r] = v * (1 - msh[c, r]);  VMFP[c, a, r] = v * msh[c, r]
        end
        VDFB .= VDFP ./ (1 .+ tfd);  VMFB .= VMFP ./ (1 .+ tfm)
        M = [sum(VMFB[c, :, r]) + VMPB[c, r] + VMGB[c, r] + VMIB[c, r] for c in 1:nC, r in 1:nR]
        for c in 1:nC, s in 1:nR, d in 1:nR
            VMSB[c, s, d] = src[c, s, d] * M[c, d]
        end
        VCIF .= VMSB ./ (1 .+ tm);  VFOB .= VCIF ./ (1 .+ mrg);  VXSB .= VFOB ./ (1 .+ tx)
        world_margin = sum(VCIF .- VFOB)
        VST[1, :] .= world_margin .* share(size_)
        for c in 1:nC, r in 1:nR
            use = sum(VDFB[c, :, r]) + VDPB[c, r] + VDGB[c, r] + VDIB[c, r] +
                  sum(VXSB[c, r, :]) + (c == m ? VST[1, r] : 0.0)
            x[c, r] = use / (1 + to[c, r])
        end
    end

    # ── value added, make matrix, income ─────────────────────────────────────
    MAKS = zeros(nC, nC, nR);  MAKB = similar(MAKS)
    EVFP = zeros(nE, nC, nR);  EVFB = similar(EVFP);  EVOS = similar(EVFP)
    for a in 1:nC, r in 1:nR
        MAKS[a, a, r] = x[a, r];  MAKB[a, a, r] = x[a, r] * (1 + to[a, r])
        va = x[a, r] - sum(VDFP[:, a, r]) - sum(VMFP[:, a, r])
        va > 0 || error("negative value added")
        w = [vary(0.4, 1.0, e, a, r) for e in 1:nE]
        # land only in the first activity; natural resources only in the first two
        for e in 1:nE
            ENDW[e] == "Land"   && a != 1 && (w[e] = 0.0)
            ENDW[e] == "NatRes" && a > 2  && (w[e] = 0.0)
        end
        EVFP[:, a, r] = va .* share(w)
        for e in 1:nE
            EVFB[e, a, r] = EVFP[e, a, r] / (1 + vary(0.0, 0.12, e, a, r))
            EVOS[e, a, r] = EVFB[e, a, r] / (1 + vary(0.05, 0.20, e, r))
        end
    end
    cap  = findfirst(==("Capital"), ENDW)
    VKB  = [10.0 * sum(EVOS[cap, :, r]) for r in 1:nR]
    VDEP = 0.04 .* VKB
    SAVE = map(1:nR) do r
        taxes = sum(MAKB[:, :, r] .- MAKS[:, :, r]) +
                sum(VMSB[:, :, r] .- VCIF[:, :, r]) + sum(VFOB[:, r, :] .- VXSB[:, r, :]) +
                sum(VDFP[:, :, r] .- VDFB[:, :, r]) + sum(VMFP[:, :, r] .- VMFB[:, :, r]) +
                sum(VDPP[:, r] .- VDPB[:, r]) + sum(VMPP[:, r] .- VMPB[:, r]) +
                sum(VDGP[:, r] .- VDGB[:, r]) + sum(VMGP[:, r] .- VMGB[:, r]) +
                sum(VDIP[:, r] .- VDIB[:, r]) + sum(VMIP[:, r] .- VMIB[:, r]) +
                sum(EVFP[:, :, r] .- EVOS[:, :, r])
        income = sum(EVOS[:, :, r]) - VDEP[r] + taxes
        income - sum(PP[:, r]) - sum(GG[:, r])
    end
    investment = sum(II) - sum(VDEP)
    isapprox(sum(SAVE), investment; rtol = 1e-8) || error("world accounts do not balance: $(sum(SAVE)) vs $investment")

    VTWR = reshape(VCIF .- VFOB, 1, nC, nR, nR)
    (; VDFB, VDFP, VMFB, VMFP, VDPB, VDPP, VMPB, VMPP, VDGB, VDGP, VMGB, VMGP,
       VDIB, VDIP, VMIB, VMIP, EVFB, EVFP, EVOS, VXSB, VFOB, VCIF, VMSB, VST, VTWR,
       SAVE, VDEP, VKB, MAKS, MAKB, POP = 100 .* size_, DPSM = ones(nR))
end

# ── File writers ─────────────────────────────────────────────────────────────

const DIMS = Dict(
    "VDFB" => (:C,:A,:R), "VDFP" => (:C,:A,:R), "VMFB" => (:C,:A,:R), "VMFP" => (:C,:A,:R),
    "MAKS" => (:C,:A,:R), "MAKB" => (:C,:A,:R),
    "VDPB" => (:C,:R), "VDPP" => (:C,:R), "VMPB" => (:C,:R), "VMPP" => (:C,:R),
    "VDGB" => (:C,:R), "VDGP" => (:C,:R), "VMGB" => (:C,:R), "VMGP" => (:C,:R),
    "VDIB" => (:C,:R), "VDIP" => (:C,:R), "VMIB" => (:C,:R), "VMIP" => (:C,:R),
    "EVFB" => (:E,:A,:R), "EVFP" => (:E,:A,:R), "EVOS" => (:E,:A,:R),
    "VXSB" => (:C,:R,:R), "VFOB" => (:C,:R,:R), "VCIF" => (:C,:R,:R), "VMSB" => (:C,:R,:R),
    "VST"  => (:M,:R), "VTWR" => (:M,:C,:R,:R),
    "SAVE" => (:R,), "VDEP" => (:R,), "VKB" => (:R,), "POP" => (:R,), "DPSM" => (:R,))

function write_dataset(zippath; REG, COMM, ENDW, margin, sluggish, fixed, params,
                       extra_sets = [], extra_data = (io, e, set) -> nothing)
    set = Dict(:C => "COMM" => COMM, :A => "ACTS" => COMM, :R => "REG" => REG,
               :E => "ENDW" => ENDW, :M => "MARG" => [margin])
    mobile = filter(e -> e != sluggish && e != fixed, ENDW)
    e = economy(REG, COMM, ENDW; margin)

    sets = IOBuffer()
    for (h, v) in ["REG" => REG, "COMM" => COMM, "ACTS" => COMM, "MARG" => [margin],
                   "ENDW" => ENDW, "ENDS" => filter(==(sluggish), ENDW), "ENDM" => mobile,
                   "ENDF" => filter(==(fixed), ENDW), "ENDC" => ["Capital"]]
        write_strings(sets, h, "Set $h", v)
    end
    for (h, v) in extra_sets
        write_strings(sets, h, "Set $h", v)
    end

    data = IOBuffer()
    write_real(data, "DVER", "GTAP data format", "DVER", [], [6.0])
    for h in sort(collect(keys(DIMS)))
        write_real(data, h, h, h, [set[d] for d in DIMS[h]], getfield(e, Symbol(h)))
    end
    extra_data(data, e, set)

    prm = IOBuffer()
    write_real(prm, "DVER", "GTAP data format", "DVER", [], [6.0])
    params(prm, set)
    write_int(prm, "RDLT", "investment allocation switch", reshape([1], 1, 1))
    flags = [f == 1 ? Float64(x in mobile) : f == 2 ? Float64(x == sluggish) : Float64(x == fixed)
             for x in ENDW, f in 1:3]
    write_real(prm, "EFLG", "endowment types", "ENDOWFLAG",
               [set[:E], "ENDWT" => ["mobile", "sluggish", "fixed"]], flags)

    ZipWriter(zippath) do w
        for (name, buf) in ["sets.har" => sets, "basedata.har" => data, "default.prm" => prm]
            zip_newfile(w, name; compress = true)
            write(w, take!(buf))
        end
    end
    zippath
end

# Elasticities common to both data sets
function standard_params(prm, set)
    nC, nR, nE = length(last(set[:C])), length(last(set[:R])), length(last(set[:E]))
    ca(h, coef, f) = write_real(prm, h, coef, coef, [set[:C], set[:R]], [f(c) for c in 1:nC, r in 1:nR])
    ar(h, coef, f) = write_real(prm, h, coef, coef, [set[:A], set[:R]], [f(a) for a in 1:nC, r in 1:nR])
    ar("ESBT", "ESUBT", a -> 0.0);  ar("ESBC", "ESUBC", a -> 0.0)
    ar("ESBV", "ESUBVA", a -> vary(0.3, 1.5, a));  ar("ETRQ", "ETRAQ", a -> -2.0)
    ca("ESBQ", "ESUBQ", c -> 0.0)
    ca("ESBD", "ESUBD", c -> vary(1.5, 3.0, c));  ca("ESBM", "ESUBM", c -> vary(3.0, 7.0, c))
    ca("INCP", "INCPAR", c -> vary(0.6, 1.2, c)); ca("SUBP", "SUBPAR", c -> vary(0.2, 0.8, c))
    r1(h, coef, v) = write_real(prm, h, coef, coef, [set[:R]], fill(v, nR))
    r1("ESBG", "ESUBG", 1.0);  r1("ESBI", "ESUBI", 0.0);  r1("RFLX", "RORFLEX", 10.0)
    write_real(prm, "ESBS", "ESUBS", "ESUBS", [set[:M]], [1.0])
    write_real(prm, "ETRE", "ETRAE", "ETRAE", [set[:E], set[:R]], fill(-1.5, nE, nR))
end

function make_standard(dir = joinpath(@__DIR__, "data"))
    write_dataset(joinpath(dir, "standard.zip");
        REG = ["North", "South", "East"], COMM = ["Food", "Mfg", "Svc"],
        ENDW = ["Land", "UnSkLab", "SkLab", "Capital", "NatRes"],
        margin = "Svc", sluggish = "Land", fixed = "NatRes", params = standard_params)
end

# ── GTAP-Power variant ───────────────────────────────────────────────────────
# Fossil fuels, transmission (TnD), two base-load and two peak-load generators,
# with the nest sets, elasticities and emissions data that gtapv7-ep.tab reads.

const FUELS = ["Coal", "Oil", "Gas", "Oil_pcts"]
const BASE  = ["CoalBL", "HydroBL"]
const PEAK  = ["GasP", "SolarP"]

function power_sets()
    egy = [FUELS; "TnD"; BASE; PEAK]
    s = ["EGY" => egy, "FUEL" => FUELS, "CTAX" => FUELS, "DELY" => ["TnD"; BASE; PEAK],
         "DCOM" => ["coa"; "oil"; "gas"; "p_c"; "TnD"; BASE; PEAK; "mfg"; "svc"; "gdt"],
         "MCOM" => [FUELS; "TnD"; BASE; PEAK; "Mfg"; "Svc"; "Gas"],
         "TOPP" => ["eny", "Mfg", "Svc"]]
    for k in ["F", "P", "G", "I"]          # firms, private, government, investment
        append!(s, ["ELY$k" => ["egen", "TnD"], "EGN$k" => ["ebl", "epl"],
                    "EBL$k" => BASE, "EPL$k" => PEAK])
        k == "F" || append!(s, ["ELE$k" => ["ely", "egen", "ebl", "epl"], "ENY$k" => [FUELS; "ely"]])
    end
    push!(s, "ELEF" => ["ely", "egen", "ebl", "epl"])
    s
end

function power_data(data, e, set)
    for (h, v) in ["DFNC" => e.VDFP, "MFNC" => e.VMFP, "DGNC" => e.VDGP, "MGNC" => e.VMGP,
                   "DPNC" => e.VDPP, "MPNC" => e.VMPP, "DINC" => e.VDIP, "MINC" => e.VMIP]
        d = ndims(v) == 3 ? [set[:C], set[:A], set[:R]] : [set[:C], set[:R]]
        write_real(data, h, h, h, d, v)
    end
    # CO2 emissions (Mt) in proportion to fuel use
    fuel = "FUEL" => FUELS
    f = 1:length(FUELS)
    mdf = 0.3 .* e.VDFB[f, :, :];  mmf = 0.3 .* e.VMFB[f, :, :]
    mdp = 0.3 .* e.VDPB[f, :];     mmp = 0.3 .* e.VMPB[f, :]
    mdg = 0.3 .* e.VDGB[f, :];     mmg = 0.3 .* e.VMGB[f, :]
    mdi = 0.0 .* e.VDIB[f, :];     mmi = 0.0 .* e.VMIB[f, :]
    for (h, v) in ["MDF" => mdf, "MMF" => mmf]
        write_real(data, h, h, h, [fuel, set[:A], set[:R]], v)
    end
    for (h, v) in ["MDP" => mdp, "MMP" => mmp, "MDG" => mdg, "MMG" => mmg, "MDI" => mdi, "MMI" => mmi]
        write_real(data, h, h, h, [fuel, set[:R]], v)
    end
    nR = length(last(set[:R]))
    co2 = [sum(mdf[:, :, r]) + sum(mmf[:, :, r]) + sum(mdp[:, r] .+ mmp[:, r] .+ mdg[:, r] .+ mmg[:, r]) for r in 1:nR]
    for (h, v) in ["CO2Q" => co2, "NTAX" => zeros(nR), "GSHR" => ones(nR)]
        write_real(data, h, h, h, [set[:R]], v)
    end
end

function power_params(prm, set)
    REG, COMM = last(set[:R]), last(set[:C])
    nC, nR = length(COMM), length(REG)
    nE = length(last(set[:E]))
    topp = "TOPP" => ["eny", "Mfg", "Svc"]
    ca(h, coef, f) = write_real(prm, h, coef, coef, [set[:C], set[:R]], [f(c) for c in 1:nC, r in 1:nR])
    ar(h, coef, f) = write_real(prm, h, coef, coef, [set[:A], set[:R]], [f(a) for a in 1:nC, r in 1:nR])
    r1(h, coef, v) = write_real(prm, h, coef, coef, [set[:R]], fill(v, nR))
    ar("ESBT", "ESUBT", a -> 0.0);  ar("ESBC", "ESUBC", a -> 0.0)
    ar("ETRQ", "ETRAQ", a -> -2.0); ca("ESBQ", "ESUBQ", c -> 0.0)
    ca("ESBD", "ESUBD", c -> vary(1.5, 3.0, c));  ca("ESBM", "ESUBM", c -> vary(3.0, 7.0, c))
    write_real(prm, "INCP", "INCPAR", "INCPAR", [topp, set[:R]], [vary(0.6, 1.2, t) for t in 1:3, r in 1:nR])
    write_real(prm, "SUBP", "SUBPAR", "SUBPAR", [topp, set[:R]], [vary(0.2, 0.8, t) for t in 1:3, r in 1:nR])
    r1("ESBG", "ESUBG", 1.0);  r1("ESBI", "ESUBI", 0.0);  r1("RFLX", "RORFLEX", 10.0)
    write_real(prm, "ESBS", "ESUBS", "ESUBS", [set[:M]], [1.0])
    write_real(prm, "ETRE", "ETRAE", "ETRAE", [set[:E], set[:R]], fill(-1.5, nE, nR))
    # firm energy nests
    for (k, (h, v)) in enumerate(["EFVE" => 1.0, "EFKE" => 0.5, "EFEN" => 0.6, "EFNL" => 0.4,
                                  "EFNC" => 0.9, "EFCO" => 0.7, "EFGS" => 0.8, "EFOP" => 0.3,
                                  "EFEL" => 0.2, "EFEG" => 1.4, "EFEB" => 2.0, "EFEP" => 2.5])
        ar(h, h, a -> v * vary(0.8, 1.2, a, k))
    end
    # final-demand energy nests
    for (h, v) in ["EPEN" => 0.5, "EPEL" => 0.3, "EPEG" => 1.4, "EPEB" => 2.0, "EPEP" => 2.5,
                   "EGEN" => 0.6, "EGEL" => 0.2, "EGEG" => 1.3, "EGEB" => 1.8, "EGEP" => 2.2,
                   "EGNN" => 0.9, "EGUG" => 1.0, "EIEN" => 0.7, "EIEL" => 0.4, "EIEG" => 1.2,
                   "EIEB" => 1.6, "EIEP" => 2.4, "EINN" => 0.8]
        r1(h, h, v)
    end
    write_strings(prm, "TRBL", "Set TRBL emissions trading blocs", REG)
    write_strings(prm, "MAPB", "Mapping MAPB from REG to TRBL", REG)
end

function make_power(dir = joinpath(@__DIR__, "data"))
    write_dataset(joinpath(dir, "power.zip");
        REG = ["North", "South"], COMM = [FUELS; "TnD"; BASE; PEAK; "Mfg"; "Svc"],
        ENDW = ["Land", "UnSkLab", "SkLab", "Capital", "NatRes"],
        margin = "Svc", sluggish = "Land", fixed = "NatRes", params = power_params,
        extra_sets = power_sets(), extra_data = power_data)
end

if abspath(PROGRAM_FILE) == @__FILE__
    println("wrote ", make_standard())
    println("wrote ", make_power())
end
