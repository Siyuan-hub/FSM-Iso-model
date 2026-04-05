function run!(ebm::EBM, cn::Constants, snowdepth::Vector{Float64}, SWE::Vector{Float64},snowMeltIso::Vector{Float64},SWEIso::Vector{Float64},waterbal::Vector{Float64}, isobal::Vector{Float64},MeltTotal::Vector{Float64}, Roff::Vector{Float64},RoffIso::Vector{Float64},Tsurf::Vector{Float64}, in::Input)

    D = zeros(ebm.Nsmax)
    S = zeros(ebm.Nsmax)
    W = zeros(ebm.Nsmax)
    SIso = zeros(ebm.Nsmax)
    WIso = zeros(ebm.Nsmax)
  
    #albedo = zeros(length(in.year))
    Runoff = zeros(length(in.year))
    RunoffIso = zeros(length(in.year))
    εmelt = zeros(length(in.year))
     εsub = zeros(length(in.year))
     εfre = zeros(length(in.year))
     E= zeros(length(in.year))
     E_iso= zeros(length(in.year))

    #=Tsnowlayer1= zeros(length(in.year))
    Tsnowlayer2= zeros(length(in.year))
    Tsnowlayer3= zeros(length(in.year))


    Sliqlayer1= zeros(length(in.year))
    Sliqlayer2= zeros(length(in.year))
    Sliqlayer3= zeros(length(in.year))
        
    LiqIsolayer1= zeros(length(in.year))
    LiqIsolayer2= zeros(length(in.year))  
    LiqIsolayer3= zeros(length(in.year)) 

        
    MeltLayer1= zeros(length(in.year))
    MeltLayer2= zeros(length(in.year))  
    MeltLayer3= zeros(length(in.year)) 

    MeltIsoLayer1= zeros(length(in.year))
    MeltIsoLayer2= zeros(length(in.year))  
    MeltIsoLayer3= zeros(length(in.year))

        
    SiceLayer1= zeros(length(in.year))
    SiceLayer2= zeros(length(in.year)) 
    SiceLayer3= zeros(length(in.year))
        
    IceIsoLayer1= zeros(length(in.year))
    IceIsoLayer2= zeros(length(in.year)) 
    IceIsoLayer3= zeros(length(in.year)) =#

#=
    SWEIsoL1= zeros(length(in.year))
    SWEIsoL2= zeros(length(in.year)) 
    SWEIsoL3= zeros(length(in.year))

    SWEL1= zeros(length(in.year))
    SWEL2= zeros(length(in.year)) 
    SWEL3= zeros(length(in.year))

    DSL1= zeros(length(in.year))
    DSL2= zeros(length(in.year)) 
    DSL3= zeros(length(in.year))

    DensityL1= zeros(length(in.year))
    DensityL2= zeros(length(in.year)) 
    DensityL3= zeros(length(in.year))=#

    runoff_cum = 0.0
    LEsrf = zeros(length(in.year))





   

    for i in 1:length(in.year)
   

        year = in.year[i]
        month = in.month[i]
        day = in.day[i]
        hour = in.hour[i]
        SW = in.SW[i]
        LW = in.LW[i]
        Sf = in.Sf[i]
        Rf = in.Rf[i]
        Ta = in.Ta[i]
        RH = in.RH[i]
        Ua = in.Ua[i]
        Ps = in.Ps[i]
        Iso = in.Iso[i]
        runoffpeak = in.runoffpeak[i]
         TaDay = in.TaDay[i]

        Qs = qsat(true, Ps, Ta, cn)
        Qa = (RH / 100) * Qs

        Ua = max(Ua, 0.1)

        surf_props(ebm, cn, Sf)

        for i in 1:6
            surf_exch(ebm, cn, Ta, Ua)
            surf_ebal(ebm, cn, Ta, Qa, Ua, Ps, SW, LW)
        end

        snowdepth[i], SWE[i],snowMeltIso[i],SWEIso[i],MeltTotal[i],Roff[i],RoffIso[i]#=,Etotal[i],EIso[i] =#= snow_iso(ebm, cn, Sf, Rf, Ta, D, S, W,SIso, WIso, Iso,i,RH,runoffpeak,TaDay)

       
        soil(ebm)

        Tsurf[i] = ebm.Tsurf
        
       
     
       #= SWEIsoL1[i]= ebm.SWEIsoL[1]
        SWEIsoL2[i]= ebm.SWEIsoL[2]
        SWEIsoL3[i]= ebm.SWEIsoL[3]
    
        SWEL1[i]= ebm.SWEL[1]
        SWEL2[i]= ebm.SWEL[2] 
        SWEL3[i]= ebm.SWEL[3]

        DSL1[i]= ebm.Ds[1]
        DSL2[i]= ebm.Ds[2]
        DSL3[i]= ebm.Ds[3]
    
        DensityL1[i]= ebm.rhosL[1]
        DensityL2[i]= ebm.rhosL[2]
        DensityL3[i]= ebm.rhosL[3]=#
    
#=
        Tsnowlayer1[i]= ebm.Tsnow[1]
        Tsnowlayer2[i]= ebm.Tsnow[2]
        Tsnowlayer3[i]= ebm.Tsnow[3]


        Sliqlayer1[i] = ebm.Sliq[1]
        Sliqlayer2[i] = ebm.Sliq[2]
        Sliqlayer3[i] = ebm.Sliq[3]

        LiqIsolayer1[i] = ebm.LiqIso[1]
        LiqIsolayer2[i] = ebm.LiqIso[2]  
        LiqIsolayer3[i] = ebm.LiqIso[3]    

        
        MeltLayer1[i] = ebm.MeltLayer[1]
        MeltLayer2[i] = ebm.MeltLayer[2]  
        MeltLayer3[i] = ebm.MeltLayer[3] 
        MeltIsoLayer1[i] = ebm.MeltIso[1]
        MeltIsoLayer2[i] = ebm.MeltIso[2]  
        MeltIsoLayer3[i] = ebm.MeltIso[3] 

        
        SiceLayer1[i] = ebm.Sice[1]
        SiceLayer2[i] = ebm.Sice[2]  
        SiceLayer3[i] = ebm.Sice[3] 
        
        IceIsoLayer1[i] = ebm.IceIso[1]
        IceIsoLayer2[i] = ebm.IceIso[2]  
        IceIsoLayer3[i] = ebm.IceIso[3] =#
        
        Runoff[i] = ebm.Roff
        RunoffIso[i] = ebm.RoffIso
        εmelt[i] =ebm.εmelt
        εsub[i] = ebm.εsub
        εfre[i] = ebm.εfre
        LEsrf[i] = ebm.LEsrf
        E[i] = ebm.εfre
        E_iso[i] = ebm.εfre
        


      

    end
     return (snowdepth,SWEIso,SWE,RunoffIso,Runoff,εmelt,εsub,εfre)
   # return (SWEIsoL1, SWEIsoL2, SWEIsoL3, SWEL1, SWEL2, SWEL3,DSL1, DSL2, DSL3, DensityL1, DensityL2, DensityL3,εmelt,εsub,εfre,Etotal,EIso,LEsrf)
end

   

