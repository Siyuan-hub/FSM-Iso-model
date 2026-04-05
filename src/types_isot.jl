struct Input{T}
    year::Vector{Int}
    month::Vector{Int}
    day::Vector{Int}
    hour::Vector{Int}
    SW::Vector{T}
    LW::Vector{T}
    Sf::Vector{T}
    Rf::Vector{T}
    Ta::Vector{T}
    RH::Vector{T}
    Ua::Vector{T}
    Ps::Vector{T}
    Iso::Vector{T}
    runoffpeak::Vector{T}
    TaDay::Vector{T}
end


Base.@kwdef struct Constants{T}

    cp::T = 1005          # Specific heat capacity of dry air (J/K/kg)
    eps::T = 0.622       # Ratio of molecular weights of water and dry air    BEFORE eps
    e0::T = 611.213       # Saturation vapour pressure at Tm (Pa)
    g::T = 9.81           # Acceleration due to gravity (m/s^2)
    hcap_ice::T = 2100.   # Specific heat capacity of ice (J/K/kg)
    hcap_wat::T = 4180.   # Specific heat capacity of water (J/K/kg)
    hcon_air::T = 0.025   # Thermal conductivity of air (W/m/K)
    hcon_clay::T = 1.16   # Thermal conductivity of clay (W/m/K)
    hcon_ice::T = 2.24    # Thermal conducivity of ice (W/m/K)
    hcon_sand::T = 1.57   # Thermal conductivity of sand (W/m/K)
    hcon_wat::T = 0.56    # Thermal conductivity of water (W/m/K)
    Lc::T = 2.501e6       # Latent heat of condensation (J/kg)
    Lf::T = 0.334e6       # Latent heat of fusion (J/kg)
    Ls::T = Lc + Lf       # Latent heat of sublimation (J/kg)
    R::T = 8.3145         # Universal gas constant (J/K/mol)
    Rgas::T = 287         # Gas constant for dry air (J/K/kg)
    Rwat::T = 462         # Gas constant for water vapour (J/K/kg)
    rho_ice::T = 917.     # Density of ice (kg/m^3)
    rho_wat::T = 1000.    # Density of water (kg/m^3)
    sb::T = 5.67e-8       # Stefan-Boltzmann constant (W/m^2/K^4)
    #Tm::T = 273.15        # Melting point (K)
    Tm::T = 272.85    # Melting point (K) 
    vkman::T = 0.4        # Von Karman constant

end


Base.@kwdef mutable struct EBM{T}

    ### Settings ##############################################################

    # Maximum number of snow layers
    Nsmax::Int = 3

    # Number of soil layers
    Nsoil::Int = 4

    # Time step (s)
    dt::T = 3600

    # Minimum snow layer thicknesses (m)
    Dzsnow::Vector{T} = [0.1, 0.2, 0.4]

    # Soil layer thicknesses (m)
    Dzsoil::Vector{T} = [0.1, 0.2, 0.4, 0.8]

    # Temperature measurement height (m)
    zT::T = 2.0

    # Wind measurement height (m)
    zU::T = 23.0

    # Subtract snow depth from measurement height
    zvar::Bool = true

    ### Snow parameters #######################################################

    # Maximum albedo for fresh snow
    #asmx::T = 0.8
    asmx::T = 0.90

    # Minimum albedo for melting snow
    #asmn::T = 0.5
    asmn::T = 0.66


    # Stability slope parameter
    bstb::T = 5

    # Snow thermal conductivity exponent
   # bthr::T = 2
   bthr::T = 1.5

    # Snow cover fraction depth scale (m)
    hfsn::T = 0.1

    # Fixed thermal conductivity of snow (W/m/K)
    kfix::T = 0.24

    # Fixed snow density (kg/m^3)
    rho0::T = 300

    # Fresh snow density (kg/m^3)
    rhof::T = 90

    # Maximum density for cold snow (kg/m^3)
    #rcld::T = 300
    rcld::T = 270

    # Maximum density for melting snow (kg/m^3)
    #rmlt::T = 500
    rmlt::T = 340

    # Snowfall to refresh albedo (kg/m^2)
   # Salb::T = 10
    Salb::T = 2


    # Albedo decay temperature threshold (C)
    Talb::T = -2

    # Cold snow albedo decay timescale (h)
    #tcld::T = 1000
   tcld::T = 1600

    # Melting snow albedo decay timescale (h)
    #tmlt::T = 100
    tmlt::T = 250

    # Snow compaction time scale (h)
    trho::T = 250

    # Irreducible liquid water content of snow
    #Wirr::T = 0.03
    Wirr::T = 0.01

    # Snow roughness length (m)
    z0sn::T = 0.01



    SWEmax::T = 0.0


    # Isotope fractionation params to calibrate

    frac_A::T  = 2.57   
    frac_k::T = 0.33 
    frac_b::T  = 0.096  
    frac_c::T  = 0.091  
    frac_Ck::T = 5.976064273111075   # kinetic coefficient for sublimation (‰)
    frac_ε2::T = 1.3   # sub-fractionation
    Tas::T = 282.15 # sub-fractionation

     εmelt::T = 0.0
     εsub::T = 0.0
     εfre::T =0.0


    ### Surface parameters ####################################################

    # Snow-free ground albedo
    alb0::T = 0.15

    # Surface conductance for saturated soil (m/s)
    gsat::T = 0.01

    # Snow-free roughness length (m)
    z0sf::T = 0.1

    ### Soil properties #######################################################

    # Soil clay fraction
    fcly::T = 0.3

    # Soil sand fraction
    fsnd::T = 0.6

    # Clapp-Hornberger exponent
    b::T = 7.630000000000001

    # Volumetric heat capacity of dry soil (J/K/m^3)
    hcap_soil::T = 2.2993333333333335e6

    # Saturated soil water pressure (m)
    sathh::T = 0.10789467222298288

    # Volumetric soil moisture concentration at saturation
    Vsat::T = 0.4087

    # Volumetric soil moisture concentration at critical point
    Vcrit::T = 0.2603859120641063

    # Thermal conductivity of dry soil (W/m/K)
    hcon_soil::T = 0.2740041303112452

    ### State variables #######################################################

    # Snow albedo
    albs::T = 0.8

    # Snow layer thicknesses (m)
    Ds::Vector{T} = fill(0, Nsmax)

    # Number of snow layers
    Nsnow::Int = 0

    # initial ice cntent before melt
    SiceIn::Vector{T} = [20.06, 50.82, 270.17]

    # Ice content of snow layers (kg/m^2)
    Sice::Vector{T} = fill(0, Nsmax)


    # Isotope concentration of ice content for snow layers (kg/m^2)
    IceIso::Vector{T} = fill(0, Nsmax)


    # Liquid content of snow layers (kg/m^2)
    Sliq::Vector{T} = fill(0, Nsmax)


    # Isotope concentration of liquid content for snow layers (kg/m^2)
    LiqIso::Vector{T} = fill(0, Nsmax)   

    # Isotope concentration of snowmelt for snow layers 
    MeltIso::Vector{T} = fill(0, Nsmax) 

    #  snowmelt for snow layers (kg/m^2)
    MeltLayer::Vector{T} = fill(0, Nsmax) 

    #  maximum SWE (mm)
    SWEpeak::T = 0.0

    #snow density of layers
    rhosL::Vector{T} = fill(0, Nsmax)

    # Isotope concentration of SWE for snow layers
    SWEIsoL::Vector{T} = fill(0, Nsmax)  

    # SWE for snow layers
    SWEL::Vector{T} = fill(0, Nsmax)  



    #Runoff
    Roff::T = 0.0

    #Runoff isotope
    RoffIso::T = 0.0

   # Isotope concentration of sublimation for snow layers (kg/m^2)
   EIso::Vector{T} = fill(0, Nsmax) 

   # sublimation for snow layers (kg/m^2)
   Elayer::Vector{T} = fill(0, Nsmax) 


    # Volumetric moisture content of soil layers
    theta::Vector{T} = fill(0.5 * Vsat, Nsoil)

    # Snow layer temperatures (K)
    Tsnow::Vector{T} = fill(273.15, Nsmax)

    # Soil layer temperatures (K)
    Tsoil::Vector{T} = fill(285, Nsoil)

    # Surface skin temperature (K)
    Tsurf::T = Tsoil[1]

    ### Configurations ########################################################

    # Snow albedo model
    am::Int = 1

    # Snow conductivity model
    cm::Int = 1

    # Snow density model
    dm::Int = 1

    # Surface exchange model
    em::Int = 1

    # Snow hydraulics model
    hm::Int = 1

    ### Internal variables ####################################################

    # Thermal conductivity of snow (W/m/K)
    ksnow::Vector{T} = fill(0, Nsmax)

    # Thermal conductivity of soil (W/m/K)
    ksoil::Vector{T} = fill(0, Nsoil)

    # Areal heat capacity of soil (J/K/m^2)
    csoil::Vector{T} = fill(0, Nsoil)

    # Surface moisture conductance (m/s)
    gs::T = 0

    # Effective albedo
    alb::T = 0

    # Fresh snow density (kg/m^3)
    rfs::T = 0

    # Snow cover fraction
    fsnow::T = 0

    # Transfer coefficient for heat and moisture
    CH::T = 0

    # Surface roughness length (m)
    z0::T = 0

    # Surface thermal conductivity (W/m/K)
    ksurf::T = 0

    # Surface layer temperature (K)
    Ts1::T = 0

    # Surface layer thickness (m)
    Dz1::T = 0

    # Snow sublimation rate (kg/m^2/s)
    Esnow::T = 0

    # Heat flux into surface (W/m^2)
    Gsurf::T = 0

    # Sensible heat flux (W/m^2)
    Hsurf::T = 0

    # Latent heat flux (W/m^2)
    LEsrf::T = 0

    # Surface melt rate (kg/m^2/s)
    Melt::T = 0


    # Net radiation (W/m^2)
    Rnet::T = 0

    # Heat flux into soil (W/m^2)
    Gsoil::T = 0

    # Temporary soil variables
    soil_a::Vector{T} = fill(0, Nsoil)
    soil_b::Vector{T} = fill(0, Nsoil)
    soil_c::Vector{T} = fill(0, Nsoil)
    soil_Gs::Vector{T} = fill(0, Nsoil)
    soil_rhs::Vector{T} = fill(0, Nsoil)
    soil_dTs::Vector{T} = fill(0, Nsoil)
    soil_gamma::Vector{T} = fill(0, Nsoil)

    # Temporary snow variables
    snow_csnow::Vector{T} = fill(0, Nsmax)
    snow_E::Vector{T} = fill(0, Nsmax)
    snow_U::Vector{T} = fill(0, Nsmax)
    snow_Gs::Vector{T} = fill(0, Nsmax)
    snow_dTs::Vector{T} = fill(0, Nsmax)
    snow_a::Vector{T} = fill(0, Nsmax)
    snow_b::Vector{T} = fill(0, Nsmax)
    snow_c::Vector{T} = fill(0, Nsmax)
    snow_rhs::Vector{T} = fill(0, Nsmax)
    snow_gamma::Vector{T} = fill(0, Nsmax)

end

