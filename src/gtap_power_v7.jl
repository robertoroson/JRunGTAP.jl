# =============================================================================
# gtap_power_v7.jl
# CES electricity-technology nest for GTAP v7 + GTAP-Power database.
#
# Reference: Peters (2016), "GTAP-E-Power: An Electricity-detailed Extension
#            of the GTAP-E model", 19th Annual Conference on Global Economic
#            Analysis, Washington DC.
#
# This module adds a 3-level nested CES structure for electricity generation
# on top of the standard GTAP v7 intermediate-demand equations.
#
#   Electricity composite   [ESUBC at top — standard]
#   ├── T&D                 [Leontief]
#   └── Generation          [Leontief of base and peak]
#       ├── Base Load       [CES, sigma_bl = 1.386 by default]
#       │   CoalBL, GasBL, NuclearBL, OilBL, HydroBL, WindBL, OtherBL
#       └── Peak Load       [CES, sigma_pk = 0.472 by default]
#           GasP, OilP, HydroP, SolarP
#
# Key result: the E_pint equation is UNCHANGED (the aggregate intermediate
# price index is identical because INTSHR_ELY × WELY = INTSHR exactly).
# Only the E_qfa equations for electricity sub-sectors are modified.
# =============================================================================

"""
    ElecPowerConfig

Configuration for the GTAP-Power electricity nest.

Fields:
- `elec_bl`   : names of base-load generating sectors (in COMM / ACTS)
- `elec_pk`   : names of peak-load generating sectors
- `elec_td`   : name of the transmission & distribution sector
- `sigma_bl`  : CES elasticity of substitution among base-load technologies
                (default 1.386, calibrated by Peters & Hertel 2016)
- `sigma_pk`  : CES elasticity of substitution among peak-load technologies
                (default 0.472)
"""
struct ElecPowerConfig
    elec_bl   :: Vector{String}
    elec_pk   :: Vector{String}
    elec_td   :: String
    sigma_bl  :: Float64
    sigma_pk  :: Float64
end

function ElecPowerConfig(;
        elec_bl :: Vector{String},
        elec_pk :: Vector{String},
        elec_td :: String,
        sigma_bl :: Float64 = 1.386,
        sigma_pk :: Float64 = 0.472)
    ElecPowerConfig(elec_bl, elec_pk, elec_td, sigma_bl, sigma_pk)
end

"""
    ElecPowerDerived

Pre-computed weight arrays for the electricity nest, derived from benchmark data.

- `idx_bl`, `idx_pk`, `idx_td` : indices into s.COMM for each technology group
- `WELY[c,a,r]`  : weight of commodity c in the composite electricity effective price
                   pfa_ely_eff = Σ_c WELY[c,a,r] * (pfa[c,a,r] - afa[c,a,r])
                   Nonzero only for c ∈ ELEC_ALL.
- `WEBL[c,a,r]`  : weight of c in the base-load CES price index (θ_bl).
                   Nonzero only for c ∈ ELEC_BL.
- `WEPK[c,a,r]`  : weight of c in the peak-load CES price index (θ_pk).
                   Nonzero only for c ∈ ELEC_PK.
"""
struct ElecPowerDerived
    idx_bl :: Vector{Int}
    idx_pk :: Vector{Int}
    idx_td :: Int
    idx_all :: Vector{Int}
    is_bl   :: BitVector
    is_pk   :: BitVector
    is_td   :: BitVector
    WELY    :: Array{Float64,3}   # (nC, nA, nR)
    WEBL    :: Array{Float64,3}   # (nC, nA, nR)
    WEPK    :: Array{Float64,3}   # (nC, nA, nR)
end

"""
    compute_elec_power_derived(ep, d, s) → ElecPowerDerived

Compute value-share weight matrices for the electricity nest from benchmark data.
"""
function compute_elec_power_derived(ep::ElecPowerConfig, d, s)
    nC = length(s.COMM);  nA = length(s.ACTS);  nR = length(s.REG)

    function lookup(name)
        idx = findfirst(==(name), s.COMM)
        idx === nothing && error("GTAP-Power: sector '$name' not found in COMM set.\n" *
                                 "Available: $(join(s.COMM, ", "))")
        idx
    end

    idx_bl  = [lookup(c) for c in ep.elec_bl]
    idx_pk  = [lookup(c) for c in ep.elec_pk]
    idx_td  = lookup(ep.elec_td)
    idx_all = vcat(idx_bl, idx_pk, [idx_td])

    is_bl = falses(nC);  is_bl[idx_bl] .= true
    is_pk = falses(nC);  is_pk[idx_pk] .= true
    is_td = falses(nC);  is_td[idx_td]  = true

    # Total intermediate demand values (basic prices): VFB = VDFB + VMFB
    VFB = d.VDFB .+ d.VMFB   # (nC, nA, nR)

    WELY = zeros(nC, nA, nR)
    WEBL = zeros(nC, nA, nR)
    WEPK = zeros(nC, nA, nR)

    for a in 1:nA, r in 1:nR
        # Base-load shares  θ_bl[i] = VFB[i] / Σ_{k∈BL} VFB[k]
        vbl = sum(VFB[i,a,r] for i in idx_bl; init=0.0)
        if vbl > 0
            for i in idx_bl
                WEBL[i,a,r] = VFB[i,a,r] / vbl
            end
        end

        # Peak-load shares
        vpk = sum(VFB[i,a,r] for i in idx_pk; init=0.0)
        if vpk > 0
            for i in idx_pk
                WEPK[i,a,r] = VFB[i,a,r] / vpk
            end
        end

        # Composite electricity weights
        # pfa_ely_eff = θ_td*pfa_eff[td] + θ_gen*(θ_bl_gen*Σθ_bl[i]*pfa_eff[i]
        #                                         + θ_pk_gen*Σθ_pk[i]*pfa_eff[i])
        # Substituting: WELY[c] = INTSHR[c] / INTSHR_ELY
        vgen  = vbl + vpk
        vely  = vgen + VFB[idx_td,a,r]
        if vely > 0
            θ_td      = VFB[idx_td,a,r] / vely
            θ_gen     = vgen / vely
            θ_bl_gen  = vgen > 0 ? vbl / vgen : 0.0
            θ_pk_gen  = vgen > 0 ? vpk / vgen : 0.0
            WELY[idx_td,a,r] = θ_td
            for i in idx_bl
                WELY[i,a,r] = θ_gen * θ_bl_gen * WEBL[i,a,r]
            end
            for i in idx_pk
                WELY[i,a,r] = θ_gen * θ_pk_gen * WEPK[i,a,r]
            end
        end
    end

    ElecPowerDerived(idx_bl, idx_pk, idx_td, idx_all, is_bl, is_pk, is_td,
                     WELY, WEBL, WEPK)
end
