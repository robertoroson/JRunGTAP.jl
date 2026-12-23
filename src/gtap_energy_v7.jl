# =============================================================================
# gtap_energy_v7.jl
# Firm production nests of GTAPv7-E (energy) with the GTAP-Power electricity
# disaggregation, as in gtapv7-ep.tab (sections 1-1.1 ... 1-1.7 and 1.2).
#
#   top   : CES(ESBT)  of non-energy commodities (COMM-EGY) and "vaen"
#   vaen  : CES(EFVE)  of endowments except capital and "ken"
#   ken   : CES(EFKE)  of capital and "eny"
#   eny   : CES(EFEN)  of "ely" and "nely"
#   nely  : CES(EFNL)  of "coals" and "ncoals"
#   ncoals: CES(EFNC)  of "oilpcs" and "gass"
#   coals/gass/oilpcs : CES(EFCO/EFGS/EFOP) of their commodities
#   ely   : CES(EFEL)  of "egen" and T&D
#   egen  : CES(EFEG)  of "ebl" and "epl"
#   ebl/epl : CES(EFEB/EFEP) of base-/peak-load generation commodities
#
# The subproduct prices pfa(sub,a,r) and quantities qfa(sub,a,r) are explicit
# endogenous variables (:pfas, :qfas) so every equation mirrors the TABLO one.
# Subproduct technical change afa(sub,a,r) = afsec(a) + afreg(r) (afcom/afall
# shifters on subproducts are not modelled).
# =============================================================================

const ENERGY_SUBS_V7 = ["coals", "gass", "oilpcs", "ncoals", "nely",
                        "ebl", "epl", "egen", "ely", "eny", "ken", "vaen"]

struct EnergyNestV7
    subs        :: Vector{String}
    parent      :: Vector{Int}                       # parent sub (0 = top)
    kids        :: Vector{Vector{Tuple{Int,Int}}}    # (kind, idx): 1=comm 2=endw 3=sub
    sigma       :: Vector{Matrix{Float64}}           # (nA,nR) among the sub's children
    esbt        :: Matrix{Float64}                   # (nA,nR) top nest
    comm_parent :: Vector{Int}                       # per commodity (0 = top level)
    endw_parent :: Vector{Int}                       # per endowment
    vaen        :: Int
    dem         :: Any                               # (p=,g=,i=) DemandNestV7 or nothing
end
EnergyNestV7(subs, parent, kids, sigma, esbt, cp, ep, vaen) =
    EnergyNestV7(subs, parent, kids, sigma, esbt, cp, ep, vaen, nothing)
with_demand_v7(en::EnergyNestV7, dem) = EnergyNestV7(en.subs, en.parent, en.kids, en.sigma,
    en.esbt, en.comm_parent, en.endw_parent, en.vaen, dem)

"""
Build the nest tree. `coal/gas/oilp` are commodity-name lists, `elyf/egnf/eblf/eplf`
the TABLO sets of the same names, `par(h)` returns an (nA,nR) parameter array.
"""
function build_energy_nest_v7(COMM, ENDW, ENDC, coal, gas, oilp, elyf, egnf, eblf, eplf,
                              par::Function)
    subs = ENERGY_SUBS_V7
    si(n) = findfirst(==(lowercase(n)), lowercase.(subs))
    kid(n) = (k = si(n); k !== nothing ? (3, k) :
              (c = findfirst(x -> lowercase(x) == lowercase(n), COMM);
               c === nothing ? error("Energy nest: '$n' not in COMM") : (1, c)))
    cap = [findfirst(==(e), ENDW) for e in ENDC]
    noncap = [i for i in eachindex(ENDW) if i ∉ cap]

    kids = Vector{Vector{Tuple{Int,Int}}}(undef, length(subs))
    kids[si("coals")]  = [kid(n) for n in coal]
    kids[si("gass")]   = [kid(n) for n in gas]
    kids[si("oilpcs")] = [kid(n) for n in oilp]
    kids[si("ncoals")] = [kid("oilpcs"), kid("gass")]
    kids[si("nely")]   = [kid("coals"), kid("ncoals")]
    kids[si("ebl")]    = [kid(n) for n in eblf]
    kids[si("epl")]    = [kid(n) for n in eplf]
    kids[si("egen")]   = [kid(n) for n in egnf]
    kids[si("ely")]    = [kid(n) for n in elyf]
    kids[si("eny")]    = [kid("ely"), kid("nely")]
    kids[si("ken")]    = vcat([(2, e) for e in cap], [kid("eny")])
    kids[si("vaen")]   = vcat([(2, e) for e in noncap], [kid("ken")])

    parent = zeros(Int, length(subs))
    comm_parent = zeros(Int, length(COMM))
    endw_parent = zeros(Int, length(ENDW))
    for (p, ks) in enumerate(kids), (kind, idx) in ks
        kind == 1 && (comm_parent[idx] = p)
        kind == 2 && (endw_parent[idx] = p)
        kind == 3 && (parent[idx] = p)
    end
    sigma_hdr = Dict("coals"=>"EFCO", "gass"=>"EFGS", "oilpcs"=>"EFOP", "ncoals"=>"EFNC",
                     "nely"=>"EFNL", "ely"=>"EFEL", "egen"=>"EFEG", "ebl"=>"EFEB",
                     "epl"=>"EFEP", "eny"=>"EFEN", "ken"=>"EFKE", "vaen"=>"EFVE")
    sigma = [par(sigma_hdr[n]) for n in subs]
    return EnergyNestV7(subs, parent, kids, sigma, par("ESBT"), comm_parent,
                        endw_parent, si("vaen"))
end

"""
Value flows and cost shares of the nests from the (updated) data.
`VFP_com[c,a,r]` = VDFP+VMFP, endowments use EVFP.
"""
function energy_nest_derived_v7(en::EnergyNestV7, d, s, VFP_com)
    nC = length(s.COMM); nA = length(s.ACTS); nR = length(s.REG)
    nE = length(s.ENDW); nS = length(en.subs)
    VS  = zeros(nS, nA, nR)
    val(kind, idx, a, r) = kind == 1 ? VFP_com[idx,a,r] :
                           kind == 2 ? d.EVFP[idx,a,r] : VS[idx,a,r]
    for si in 1:nS, a in 1:nA, r in 1:nR
        VS[si,a,r] = sum(val(k, i, a, r) for (k, i) in en.kids[si])
    end
    SHc = zeros(nC, nA, nR); SHe = zeros(nE, nA, nR); SHs = zeros(nS, nA, nR)
    for a in 1:nA, r in 1:nR
        for (p, ks) in enumerate(en.kids)
            tot = VS[p,a,r]
            if !(tot > 0)   # TABLO zero-divide defaults: 1.0 for the coal bundle, else 1/nR
                dflt = en.subs[p] == "coals" ? 1.0 : 1.0 / nR
                for (k, i) in ks
                    k == 1 ? (SHc[i,a,r] = dflt) : k == 2 ? (SHe[i,a,r] = dflt) : (SHs[i,a,r] = dflt)
                end
                continue
            end
            for (k, i) in ks
                sh = val(k, i, a, r) / tot
                k == 1 ? (SHc[i,a,r] = sh) : k == 2 ? (SHe[i,a,r] = sh) : (SHs[i,a,r] = sh)
            end
        end
        top = VS[en.vaen,a,r] + sum(VFP_com[c,a,r] for c in 1:nC if en.comm_parent[c] == 0)
        if !(top > 0)
            for c in 1:nC
                en.comm_parent[c] == 0 && (SHc[c,a,r] = 1.0 / nR)
            end
            SHs[en.vaen,a,r] = 1.0 / nR
        else
            for c in 1:nC
                en.comm_parent[c] == 0 && (SHc[c,a,r] = VFP_com[c,a,r] / top)
            end
            SHs[en.vaen,a,r] = VS[en.vaen,a,r] / top
        end
    end
    return (; VS, SHc, SHe, SHs)
end

# ── Residuals of the firm block in energy mode ───────────────────────────────
# Fills R[:E_qfa], R[:E_qfe], R[:E_pfas], R[:E_qfas], R[:E_qo_zero], R[:E_pva],
# R[:E_qva], R[:E_qint], R[:E_afe] (the latter replaced because afsec/afreg also
# shift endowment demands in GTAPv7-E).
function energy_firm_residuals!(R, v, d, s, C)
    en = s.energy
    nC = length(s.COMM); nA = length(s.ACTS); nR = length(s.REG)
    nE = length(s.ENDW); nS = length(en.subs)
    EN = C.EN

    afs(a, r) = v.afsec[a] + v.afreg[r]

    # price of nest `si`
    R[:E_pfas] = [begin
        acc = v.pfas[si,a,r]
        for (k, i) in en.kids[si]
            if k == 1
                acc -= EN.SHc[i,a,r] * (v.pfa[i,a,r] - v.afa[i,a,r])
            elseif k == 2
                acc -= EN.SHe[i,a,r] * (v.pfe[i,a,r] - v.afe[i,a,r])
            else
                acc -= EN.SHs[i,a,r] * (v.pfas[i,a,r] - afs(a,r))
            end
        end
        acc
    end for si in 1:nS, a in 1:nA, r in 1:nR]

    # parent quantity / price / elasticity
    @inline function par(p, a, r)
        p == 0 ? (v.qo[a,r] - v.ao[a,r], v.po[a,r] + v.ao[a,r], en.esbt[a,r]) :
                 (v.qfas[p,a,r], v.pfas[p,a,r], en.sigma[p][a,r])
    end

    R[:E_qfas] = [begin
        qP, pP, σ = par(en.parent[si], a, r)
        v.qfas[si,a,r] + afs(a,r) - qP + σ*(v.pfas[si,a,r] - afs(a,r) - pP)
    end for si in 1:nS, a in 1:nA, r in 1:nR]

    R[:E_qfa] = [begin
        qP, pP, σ = par(en.comm_parent[c], a, r)
        v.qfa[c,a,r] + v.afa[c,a,r] - qP + σ*(v.pfa[c,a,r] - v.afa[c,a,r] - pP)
    end for c in 1:nC, a in 1:nA, r in 1:nR]

    R[:E_qfe] = [begin
        qP, pP, σ = par(en.endw_parent[e], a, r)
        v.qfe[e,a,r] + v.afe[e,a,r] - qP + σ*(v.pfe[e,a,r] - v.afe[e,a,r] - pP)
    end for e in 1:nE, a in 1:nA, r in 1:nR]

    R[:E_afe] = [v.afe[e,a,r] - v.afecom[e] - v.afesec[a] - v.afereg[r] - v.afeall[e,a,r] -
                 v.afsec[a] - v.afreg[r]
                 for e in 1:nE, a in 1:nA, r in 1:nR]

    R[:E_qo_zero] = [v.po[a,r] + v.ao[a,r] -
                     sum(EN.SHc[c,a,r]*(v.pfa[c,a,r] - v.afa[c,a,r])
                         for c in 1:nC if en.comm_parent[c] == 0; init=0.0) -
                     EN.SHs[en.vaen,a,r]*(v.pfas[en.vaen,a,r] - afs(a,r)) -
                     v.profitslack[a,r]
                     for a in 1:nA, r in 1:nR]

    R[:E_pva] = [v.pva[a,r] - v.pfas[en.vaen,a,r] for a in 1:nA, r in 1:nR]
    R[:E_qva] = [v.qva[a,r] - v.qfas[en.vaen,a,r] for a in 1:nA, r in 1:nR]
    R[:E_qint] = [v.qint[a,r] - sum(C.INTSHR[c,a,r]*v.qfa[c,a,r] for c in 1:nC)
                  for a in 1:nA, r in 1:nR]
    return R
end
