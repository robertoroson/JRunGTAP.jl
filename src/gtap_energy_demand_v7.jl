# =============================================================================
# gtap_energy_demand_v7.jl
# Final-demand energy / electricity nests of GTAPv7-E + Power (gtapv7-ep.tab,
# sections 5-1.2/5-1.3 private, 5-2.x government, 5-3.x investment).
#
#   eny  : CES(EPEN/EGEN/EIEN) of ENYx = {Coal,Oil,Gas,Oil_pcts, ely}
#   ely  : CES(EPEL/EGEL/EGEL) of {egen, TnD}
#   egen : CES(EPEG/EGEG/EIEG) of {ebl, epl}
#   ebl  : CES(EPEB/EGEB/EIEB) of the base-load generation commodities
#   epl  : CES(EPEP/EGEP/EIEP) of the peak-load generation commodities
#   neny : CES(EGNN/EINN) of non-energy commodities (government, investment)
#
# Top level
#   private    : CDE system over TOPP = {eny, non-energy commodities}
#   government : CES(EGUG) over {eny, neny}
#   investment : Leontief over {eny, neny}  (qia = qinv)
#
# Sub-utility prices/quantities ppa/qpa(sub,r) (also pga/qga, pia/qia) are
# explicit endogenous variables (:ppas,:qpas,:pgas,:qgas,:pias,:qias).
# =============================================================================

struct DemandNestV7
    subs        :: Vector{String}
    sub_parent  :: Vector{Int}          # parent sub of each sub (0 = top level)
    comm_parent :: Vector{Int}          # parent sub of each commodity (0 = top level)
    sigma       :: Matrix{Float64}      # (nSub,nR) elasticity among children of sub
    topsig      :: Vector{Float64}      # (nR) top-level CES elasticity (government)
    kind        :: Symbol               # :cde | :ces | :leontief
    top_items   :: Vector{Tuple{Int,Int}}  # TOPP order (1=comm,3=sub), private only
end

"""
Build one agent's demand nest. `sets` = (eny, ely, egen, ebl, epl) name lists,
`egy` the energy commodity set; `withneny` adds the non-energy sub-utility.
`sig[name]` is an (nR) elasticity vector for each sub (and "neny").
"""
function build_demand_nest_v7(COMM, egy, sets, withneny::Bool, sig::Dict{String,Vector{Float64}},
                              topsig, kind::Symbol, topnames=String[])
    nR = length(topsig)
    subs = withneny ? ["eny","ely","egen","ebl","epl","neny"] : ["eny","ely","egen","ebl","epl"]
    lc(x) = lowercase(x)
    si(n) = findfirst(==(lc(n)), lc.(subs))
    sub_parent = zeros(Int, length(subs)); comm_parent = zeros(Int, length(COMM))
    for (k, nm) in enumerate(["eny","ely","egen","ebl","epl"])
        for ch in sets[k]
            j = si(ch)
            if j !== nothing
                sub_parent[j] = k
            else
                c = findfirst(x -> lc(x) == lc(ch), COMM)
                c === nothing && error("Demand nest: '$ch' not in COMM")
                comm_parent[c] = k
            end
        end
    end
    if withneny
        ne = si("neny")
        for c in eachindex(COMM)
            lc(COMM[c]) in lc.(egy) || (comm_parent[c] = ne)
        end
    end
    sigma = zeros(length(subs), nR)
    for (k, nm) in enumerate(subs); haskey(sig, nm) && (sigma[k,:] = sig[nm]); end
    items = Tuple{Int,Int}[]
    for n in topnames
        j = si(n)
        if j !== nothing; push!(items, (3, j))
        else
            c = findfirst(x -> lc(x) == lc(n), COMM)
            c === nothing && error("TOPP element '$n' unknown")
            push!(items, (1, c))
        end
    end
    DemandNestV7(subs, sub_parent, comm_parent, sigma, Vector{Float64}(topsig), kind, items)
end

"""
Value shares of a demand nest. `V[c,r]` = purchaser-price expenditure on commodity c.
Returns (VS, SHc, SHs, TSHc, TSHs): sub values, shares of commodities/subs in their
parent sub, and shares of top-level commodities/subs in the agent's total.
Zero-divide default is 1/nR as in the TABLO file.
"""
function demand_nest_derived_v7(dn::DemandNestV7, V::AbstractMatrix)
    nC, nR = size(V); nS = length(dn.subs)
    VS = zeros(nS, nR)
    VS .= 0.0
    for c in 1:nC; p = dn.comm_parent[c]; p > 0 && (VS[p,:] .+= V[c,:]); end
    order = sortperm([_sub_depth(dn, k) for k in 1:nS]; rev=true)   # deepest first
    for k in order; p = dn.sub_parent[k]; p > 0 && (VS[p,:] .+= VS[k,:]); end
    SHc = zeros(nC, nR); SHs = zeros(nS, nR); TSHc = zeros(nC, nR); TSHs = zeros(nS, nR)
    dflt = 1.0 / nR
    for c in 1:nC, r in 1:nR
        p = dn.comm_parent[c]
        p > 0 && (SHc[c,r] = VS[p,r] > 0 ? V[c,r] / VS[p,r] : dflt)
    end
    for k in 1:nS, r in 1:nR
        p = dn.sub_parent[k]
        p > 0 && (SHs[k,r] = VS[p,r] > 0 ? VS[k,r] / VS[p,r] : dflt)
    end
    tot = [sum(V[c,r] for c in 1:nC if dn.comm_parent[c] == 0; init=0.0) +
           sum(VS[k,r] for k in 1:nS if dn.sub_parent[k] == 0 && _sub_is_top(dn, k); init=0.0) for r in 1:nR]
    for c in 1:nC, r in 1:nR
        dn.comm_parent[c] == 0 && (TSHc[c,r] = tot[r] > 0 ? V[c,r] / tot[r] : dflt)
    end
    for k in 1:nS, r in 1:nR
        (dn.sub_parent[k] == 0 && _sub_is_top(dn, k)) && (TSHs[k,r] = tot[r] > 0 ? VS[k,r] / tot[r] : dflt)
    end
    (; VS, SHc, SHs, TSHc, TSHs)
end

_sub_depth(dn::DemandNestV7, k) = (d = 0; while dn.sub_parent[k] > 0; k = dn.sub_parent[k]; d += 1; end; d)
# every sub with no parent is a top-level item (eny, neny)
_sub_is_top(dn::DemandNestV7, k) = dn.sub_parent[k] == 0

"""CDE system of the private household over TOPP (TABLO 5-1)."""
function private_cde_derived_v7(dn::DemandNestV7, Vc::AbstractMatrix, VS::AbstractMatrix,
                                INCP::AbstractMatrix, SUBP::AbstractMatrix)
    items = dn.top_items; nT = length(items); nR = size(Vc, 2)
    VT = [kind == 1 ? Vc[idx,r] : VS[idx,r] for (kind, idx) in items, r in 1:nR]
    CONSHR = zeros(nT, nR)
    for r in 1:nR
        tot = sum(VT[:,r]); CONSHR[:,r] = tot > 0 ? VT[:,r] ./ tot : fill(1.0/nT, nT)
    end
    ALPHA = 1.0 .- SUBP
    sumCA = vec(sum(CONSHR .* ALPHA, dims=1))
    UEL   = vec(sum(CONSHR .* INCP, dims=1))
    XW    = CONSHR .* INCP ./ UEL'
    sumCIA = vec(sum(CONSHR .* INCP .* ALPHA, dims=1))
    APE = zeros(nT, nT, nR); EY = zeros(nT, nR); EP = zeros(nT, nT, nR)
    for i in 1:nT, k in 1:nT, r in 1:nR
        APE[i,k,r] = i == k ? 2*ALPHA[i,r] - sumCA[r] - ALPHA[i,r] / CONSHR[i,r] :
                              ALPHA[i,r] + ALPHA[k,r] - sumCA[r]
    end
    for i in 1:nT, r in 1:nR
        EY[i,r] = (1 / UEL[r]) * (INCP[i,r]*(1 - ALPHA[i,r]) + sumCIA[r]) + ALPHA[i,r] - sumCA[r]
    end
    for i in 1:nT, k in 1:nT, r in 1:nR
        EP[i,k,r] = (APE[i,k,r] - EY[i,r]) * CONSHR[k,r]
    end
    (; items, CONSHR, XW, EP, EY, UEL)
end

# ── Residuals ────────────────────────────────────────────────────────────────
"""
Energy-mode final-demand residuals; overrides E_qpa, E_uepriv, E_ppriv, E_qga,
E_pgov, E_qia, E_pinv and adds E_qpas/E_ppas/E_qgas/E_pgas/E_qias/E_pias.
"""
function energy_demand_residuals!(R, v, d, s, C)
    nC = length(s.COMM); nR = length(s.REG)
    dm = s.energy.dem; ED = C.ED

    # --- generic nest pieces -------------------------------------------------
    function nest_res(dn, sh, q_c, p_c, q_s, p_s, top_q, top_p, topsig_fn)
        # child commodity rows
        Rc = zeros(nC, nR); Rs = zeros(length(dn.subs), nR)
        for r in 1:nR
            for c in 1:nC
                p = dn.comm_parent[c]
                Rc[c,r] = p > 0 ? q_c[c,r] - q_s[p,r] + dn.sigma[p,r]*(p_c[c,r] - p_s[p,r]) : NaN
            end
            for k in eachindex(dn.subs)
                p = dn.sub_parent[k]
                Rs[k,r] = p > 0 ? q_s[k,r] - q_s[p,r] + dn.sigma[p,r]*(p_s[k,r] - p_s[p,r]) : NaN
            end
        end
        Rc, Rs
    end
    function price_res(dn, sh, p_c, p_s)
        Ps = zeros(length(dn.subs), nR)
        for r in 1:nR, k in eachindex(dn.subs)
            Ps[k,r] = p_s[k,r] - sum(sh.SHc[c,r]*p_c[c,r] for c in 1:nC if dn.comm_parent[c] == k; init=0.0) -
                                 sum(sh.SHs[j,r]*p_s[j,r] for j in eachindex(dn.subs) if dn.sub_parent[j] == k; init=0.0)
        end
        Ps
    end

    # ===================== private ==========================================
    dn = dm.p; sh = ED.p; cde = ED.pcde
    Pt(t, r) = (kind = cde.items[t][1]; idx = cde.items[t][2]; kind == 1 ? v.ppa[idx,r] : v.ppas[idx,r])
    Qt(t, r) = (kind = cde.items[t][1]; idx = cde.items[t][2]; kind == 1 ? v.qpa[idx,r] : v.qpas[idx,r])
    titem_c = zeros(Int, nC); titem_s = zeros(Int, length(dn.subs))
    for (t, (kind, idx)) in enumerate(cde.items); kind == 1 ? (titem_c[idx] = t) : (titem_s[idx] = t); end
    Rc, Rs = nest_res(dn, sh, v.qpa, v.ppa, v.qpas, v.ppas, nothing, nothing, nothing)
    cderow(t, q, r) = q - v.pop[r] - sum(cde.EP[t,k,r]*Pt(k,r) for k in 1:length(cde.items)) -
                      cde.EY[t,r]*(v.yp[r] - v.pop[r])
    for r in 1:nR
        for c in 1:nC
            titem_c[c] > 0 && (Rc[c,r] = cderow(titem_c[c], v.qpa[c,r], r))
        end
        for k in eachindex(dn.subs)
            titem_s[k] > 0 && (Rs[k,r] = cderow(titem_s[k], v.qpas[k,r], r))
        end
    end
    R[:E_qpa] = Rc; R[:E_qpas] = Rs; R[:E_ppas] = price_res(dn, sh, v.ppa, v.ppas)
    R[:E_uepriv] = [v.uepriv[r] - sum(cde.XW[t,r]*(Pt(t,r) + Qt(t,r) - v.yp[r]) for t in 1:length(cde.items)) for r in 1:nR]
    R[:E_ppriv]  = [v.ppriv[r] - sum(cde.CONSHR[t,r]*Pt(t,r) for t in 1:length(cde.items)) for r in 1:nR]

    # ===================== government / investment ==========================
    for (key, pa, qa, pas, qas, eqq, eqs, eqp, tops) in (
            (:g, v.pga, v.qga, v.pgas, v.qgas, :E_qga, :E_qgas, :E_pgas, :gov),
            (:i, v.pia, v.qia, v.pias, v.qias, :E_qia, :E_qias, :E_pias, :inv))
        dn = getfield(dm, key); sh = getfield(ED, key)
        Rc, Rs = nest_res(dn, sh, qa, pa, qas, pas, nothing, nothing, nothing)
        for r in 1:nR
            pidx = tops == :gov ? v.pgov[r] : v.pinv[r]
            qtop = tops == :gov ? v.yg[r] : v.qinv[r]
            sg   = tops == :gov ? dn.topsig[r] : 0.0
            for c in 1:nC
                dn.comm_parent[c] == 0 && (Rc[c,r] = qa[c,r] - qtop + sg*(pa[c,r] - pidx))
            end
            for k in eachindex(dn.subs)
                dn.sub_parent[k] == 0 && (Rs[k,r] = qas[k,r] - qtop + sg*(pas[k,r] - pidx))
            end
            # (government: qga - yg + pgov + ... uses +pgov*(1-sg) handled below)
            if tops == :gov
                for c in 1:nC; dn.comm_parent[c] == 0 && (Rc[c,r] += pidx); end
                for k in eachindex(dn.subs); dn.sub_parent[k] == 0 && (Rs[k,r] += pidx); end
            end
        end
        R[eqq] = Rc; R[eqs] = Rs; R[eqp] = price_res(dn, sh, pa, pas)
        if tops == :gov
            R[:E_pgov] = [v.pgov[r] - sum(sh.TSHc[c,r]*pa[c,r] for c in 1:nC) -
                          sum(sh.TSHs[k,r]*pas[k,r] for k in eachindex(dn.subs)) for r in 1:nR]
        else
            R[:E_pinv] = [v.pinv[r] - sum(sh.TSHc[c,r]*pa[c,r] for c in 1:nC) -
                          sum(sh.TSHs[k,r]*pas[k,r] for k in eachindex(dn.subs)) for r in 1:nR]
        end
    end
    return R
end
