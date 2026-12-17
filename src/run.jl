function run!(ebm::EBM, cn::Constants, snowdepth::Vector{Float64}, SWE::Vector{Float64},snowMeltIso::Vector{Float64},SWEIso::Vector{Float64},waterbal::Vector{Float64}, isobal::Vector{Float64},MeltTotal::Vector{Float64}, Roff::Vector{Float64},RoffIso::Vector{Float64},Etotal::Vector{Float64},EIso::Vector{Float64},Tsurf::Vector{Float64}, in::Input)

    D = zeros(ebm.Nsmax)
    S = zeros(ebm.Nsmax)
    W = zeros(ebm.Nsmax)
    SIso = zeros(ebm.Nsmax)
    WIso = zeros(ebm.Nsmax)

    Runoff = zeros(length(in.year))
    RunoffIso = zeros(length(in.year))
    εmelt = zeros(length(in.year))
    εsub = zeros(length(in.year))
    εfre = zeros(length(in.year))

    SWEIsoL1 = zeros(length(in.year))
    SWEIsoL2 = zeros(length(in.year))
    SWEIsoL3 = zeros(length(in.year))

    SWEL1 = zeros(length(in.year))
    SWEL2 = zeros(length(in.year))
    SWEL3 = zeros(length(in.year))

    DSL1 = zeros(length(in.year))
    DSL2 = zeros(length(in.year))
    DSL3 = zeros(length(in.year))

    DensityL1 = zeros(length(in.year))
    DensityL2 = zeros(length(in.year))
    DensityL3 = zeros(length(in.year))

    for i in 1:length(in.year)

        SW = in.SW[i]
        LW = in.LW[i]
        Sf = in.Sf[i]
        Rf = in.Rf[i]
        Ta = in.Ta[i]
        RH = in.RH[i]
        Ua = in.Ua[i]
        Ps = in.Ps[i]
        Iso = in.Iso[i]
        TaDay = in.TaDay[i]

        Qs = qsat(true, Ps, Ta, cn)
        Qa = (RH / 100) * Qs

        Ua = max(Ua, 0.1)

        surf_props(ebm, cn, Sf)

        for iter in 1:6
            surf_exch(ebm, cn, Ta, Ua)
            surf_ebal(ebm, cn, Ta, Qa, Ua, Ps, SW, LW)
        end

        snowdepth[i], SWE[i],snowMeltIso[i],SWEIso[i],MeltTotal[i],Roff[i],RoffIso[i],Etotal[i],EIso[i] = snow_iso(ebm, cn, Sf, Rf, Ta, D, S, W,SIso, WIso, Iso,i,RH,TaDay)

        soil(ebm)

        Tsurf[i] = ebm.Tsurf

        SWEIsoL1[i] = ebm.SWEIsoL[1]
        SWEIsoL2[i] = ebm.SWEIsoL[2]
        SWEIsoL3[i] = ebm.SWEIsoL[3]

        SWEL1[i] = ebm.SWEL[1]
        SWEL2[i] = ebm.SWEL[2]
        SWEL3[i] = ebm.SWEL[3]

        DSL1[i] = ebm.Ds[1]
        DSL2[i] = ebm.Ds[2]
        DSL3[i] = ebm.Ds[3]

        DensityL1[i] = ebm.rhosL[1]
        DensityL2[i] = ebm.rhosL[2]
        DensityL3[i] = ebm.rhosL[3]

        Runoff[i] = ebm.Roff
        RunoffIso[i] = ebm.RoffIso
        εmelt[i] = ebm.εmelt
        εsub[i] = ebm.εsub
        εfre[i] = ebm.εfre

    end
    return (SWEIsoL1, SWEIsoL2, SWEIsoL3, SWEL1, SWEL2, SWEL3,DSL1, DSL2, DSL3, DensityL1, DensityL2, DensityL3,snowdepth,SWEIso,SWE,RunoffIso,Runoff,εmelt,εsub,εfre)
end
