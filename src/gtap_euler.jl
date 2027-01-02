# gtap_euler.jl
# ─────────────────────────────────────────────────────────────────────────────
# Level-update for multi-step Euler integration.
#
# After each linearization sub-step we update every value flow in GTAPData by
#   V_new = V_old × (1 + (dP + dQ) / 100)
# where dP and dQ are the price and quantity % changes for that flow, taken
# from the sub-step solution vector dx.  Elasticities and fixed parameters are
# left unchanged — only the shares (which are ratios of value flows) evolve.
#
# The cumulative result across steps is computed using the product rule:
#   x_level[i] = ∏_k (1 + dx_k[i] / 100)
# converted back to % change as 100 × (x_level − 1).  This is more accurate
# than simple summation for large shocks.
# ─────────────────────────────────────────────────────────────────────────────

"""
    update_data_euler(d, dx, s) → GTAPData

Scale all value flows in `d` by their sub-step price+quantity % changes in `dx`,
following the `Update` statements of GTAP.TAB. Market-value flows use market
prices (pm, pim, pmes); agent-value flows use agent prices. Elasticities and CDE
expansion/substitution parameters are held constant.
"""
function update_data_euler(d::GTAPData, dx::Vector{Float64}, s::GTAPSets;
                           product::Bool=false)

    nT = length(s.TRAD_COMM); nE = length(s.ENDW_COMM); nR = length(s.REG)
    nP = length(s.PROD_COMM); nM = length(s.MARG_COMM)

    gv(nm) = get_variable(dx, nm, s)

    iT  = [findfirst(==(c), s.NSAV_COMM) for c in s.TRAD_COMM]   # NSAV rows
    iE  = [findfirst(==(e), s.NSAV_COMM) for e in s.ENDW_COMM]
    iMT = [findfirst(==(m), s.TRAD_COMM) for m in s.MARG_COMM]

    pm_all, ps_all = gv(:pm), gv(:ps)
    pm   = pm_all[iT, :]          # (nT,nR) domestic market prices
    pim  = gv(:pim)
    ppd, ppm, pgd, pgm = gv(:ppd), gv(:ppm), gv(:pgd), gv(:pgm)
    qpd, qpm, qgd, qgm = gv(:qpd), gv(:qpm), gv(:qgd), gv(:qgm)
    pfd, pfm, qfd, qfm = gv(:pfd), gv(:pfm), gv(:qfd), gv(:qfm)
    pfe, qfe           = gv(:pfe), gv(:qfe)
    qxs, qst, qtm      = gv(:qxs), gv(:qst), gv(:qtmfsd)
    pfob, pcif, pms, pt = gv(:pfob), gv(:pcif), gv(:pms), gv(:pt)
    pmes_slug          = gv(:pmes_slug)

    # Euler follows GEMPACK (1 + p + q). Gragg needs the exact product: dropping
    # the p·q term at every step makes it only first-order accurate.
    u(v, dP, dQ) = product ? v * (1 + dP / 100) * (1 + dQ / 100) :
                             v * (1 + (dP + dQ) / 100)

    # ── Trade ───────────────────────────────────────────────────────────────
    VXMD = [u(d.VXMD[i,r,ss], pm[i,r],       qxs[i,r,ss]) for i in 1:nT, r in 1:nR, ss in 1:nR]
    VXWD = [u(d.VXWD[i,r,ss], pfob[i,r,ss],  qxs[i,r,ss]) for i in 1:nT, r in 1:nR, ss in 1:nR]
    VIWS = [u(d.VIWS[i,r,ss], pcif[i,r,ss],  qxs[i,r,ss]) for i in 1:nT, r in 1:nR, ss in 1:nR]
    VIMS = [u(d.VIMS[i,r,ss], pms[i,r,ss],   qxs[i,r,ss]) for i in 1:nT, r in 1:nR, ss in 1:nR]

    # ── Primary factors ─────────────────────────────────────────────────────
    VFM  = copy(d.VFM)
    EVFA = copy(d.EVFA)
    for e in 1:nE
        is = findfirst(==(s.ENDW_COMM[e]), s.ENDWS_COMM)    # sluggish?
        for j in 1:nP, r in 1:nR
            price = is === nothing ? pm_all[iE[e],r] : pmes_slug[is,j,r]
            VFM[e,j,r]  = u(d.VFM[e,j,r],  price,      qfe[e,j,r])
            EVFA[e,j,r] = u(d.EVFA[e,j,r], pfe[e,j,r], qfe[e,j,r])
        end
    end
    # EVOA = ps*qo. Endowment qo follows from market clearing: VFM-weighted qfe.
    EVOA = copy(d.EVOA)
    for e in 1:nE, r in 1:nR
        tot = sum(@view d.VFM[e,:,r])
        qo  = tot > 0 ? sum(d.VFM[e,j,r] * qfe[e,j,r] for j in 1:nP) / tot : 0.0
        EVOA[e,r] = u(d.EVOA[e,r], ps_all[iE[e],r], qo)
    end

    # ── Intermediate (incl. investment column) ──────────────────────────────
    VDFM = [u(d.VDFM[i,j,r], pm[i,r],    qfd[i,j,r]) for i in 1:nT, j in 1:nP, r in 1:nR]
    VIFM = [u(d.VIFM[i,j,r], pim[i,r],   qfm[i,j,r]) for i in 1:nT, j in 1:nP, r in 1:nR]
    VDFA = [u(d.VDFA[i,j,r], pfd[i,j,r], qfd[i,j,r]) for i in 1:nT, j in 1:nP, r in 1:nR]
    VIFA = [u(d.VIFA[i,j,r], pfm[i,j,r], qfm[i,j,r]) for i in 1:nT, j in 1:nP, r in 1:nR]

    # ── Final demand ────────────────────────────────────────────────────────
    VDPM = u.(d.VDPM, pm,  qpd);   VDPA = u.(d.VDPA, ppd, qpd)
    VIPM = u.(d.VIPM, pim, qpm);   VIPA = u.(d.VIPA, ppm, qpm)
    VDGM = u.(d.VDGM, pm,  qgd);   VDGA = u.(d.VDGA, pgd, qgd)
    VIGM = u.(d.VIGM, pim, qgm);   VIGA = u.(d.VIGA, pgm, qgm)

    # ── Saving, capital, preferences ────────────────────────────────────────
    SAVE    = u.(d.SAVE, gv(:psave), gv(:qsave))
    VKB     = u.(d.VKB,  gv(:pcgds), gv(:kb))
    VDEP    = u.(d.VDEP, gv(:pcgds), gv(:kb))
    DPARSUM = u.(d.DPARSUM, gv(:dpsum), 0.0)

    # ── Transport margins ───────────────────────────────────────────────────
    VST    = [u(d.VST[m,r], pm[iMT[m],r], qst[m,r]) for m in 1:nM, r in 1:nR]
    VTMFSD = [u(d.VTMFSD[m,i,r,ss], pt[m], qtm[m,i,r,ss])
              for m in 1:nM, i in 1:nT, r in 1:nR, ss in 1:nR]

    GTAPData(
        SAVE,
        VDGA, VDGM, VIGA, VIGM,
        VDPA, VDPM, VIPA, VIPM,
        EVOA,
        EVFA,
        VDFA, VDFM, VIFA, VIFM,
        VFM,
        VXMD, VXWD, VIWS, VIMS,
        VST,
        VTMFSD,
        VKB,
        VDEP,
        DPARSUM,
        d.ESUBD, d.ESUBT, d.ESUBVA, d.ESUBM,
        d.ETRAE,
        d.INCPAR, d.SUBPAR,
        d.RORFLEX,
        d.RORDELTA,
        d.SLUG,
    )
end
