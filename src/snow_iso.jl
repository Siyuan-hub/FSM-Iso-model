function snow_iso(ebm::EBM, cn::Constants, Sf, Rf, Ta, D, S, W, SIso, WIso, Iso,i,RH,runoffpeak,TaDay)


    snowMeltIso = 0.0
    IsoTotalMelt = 0.0  # Initialize total isotope concentration of meltwater
    MeltTotal = 0.0     # Initialize total melt mass
    SWEIso = 0.0
    snowdepth = 0.0
    SWE = 0.0
    SiceIsomass = 0.0
    SliqIsomass = 0.0
    SWEIsomass = 0.0
    Etotal = 0.0
    EIso = 0.0
   

    waterbal=0.0
    isobal=0.0
    Meltdiff=0.0
   
    
 
    ebm.Gsoil = ebm.Gsurf
    Roff = Rf * ebm.dt
    RoffIso = Iso 

    csnow = ebm.snow_csnow
    E = ebm.snow_E

    U = ebm.snow_U
    Gs = ebm.snow_Gs
    dTs = ebm.snow_dTs
    a = ebm.snow_a
    b = ebm.snow_b
    c = ebm.snow_c
    rhs = ebm.snow_rhs
    

    if (ebm.Nsnow > 0)   # Existing snowpack
        # Heat capacity
        for k = 1:ebm.Nsnow
            csnow[k] = ebm.Sice[k] * cn.hcap_ice + ebm.Sliq[k] * cn.hcap_wat
        end

        # Heat conduction
        if (ebm.Nsnow == 1)
            Gs[1] = 2.0 / (ebm.Ds[1] / ebm.ksnow[1] + ebm.Dzsoil[1] / ebm.ksoil[1])
            dTs[1] = (ebm.Gsurf + Gs[1] * (ebm.Tsoil[1] - ebm.Tsnow[1])) * ebm.dt / (csnow[1] + Gs[1] * ebm.dt)
        else
            for k = 1:(ebm.Nsnow - 1)
                Gs[k] = 2.0 / (ebm.Ds[k] / ebm.ksnow[k] + ebm.Ds[k + 1] / ebm.ksnow[k + 1])
            end
            a[1] = 0.0
            b[1] = csnow[1] + Gs[1] * ebm.dt
            c[1] = - Gs[1] * ebm.dt
            rhs[1] = (ebm.Gsurf - Gs[1] * (ebm.Tsnow[1] - ebm.Tsnow[2])) * ebm.dt
            for k = 2:(ebm.Nsnow - 1)
                a[k] = c[k - 1]
                b[k] = csnow[k] + (Gs[k - 1] + Gs[k]) * ebm.dt
                c[k] = - Gs[k] * ebm.dt
                rhs[k] = Gs[k - 1] * (ebm.Tsnow[k - 1] - ebm.Tsnow[k]) * ebm.dt + Gs[k] * (ebm.Tsnow[k + 1] - ebm.Tsnow[k]) * ebm.dt
            end
            k = ebm.Nsnow

            Gs[k] = 2.0 / (ebm.Ds[k] / ebm.ksnow[k] + ebm.Dzsoil[1] / ebm.ksoil[1])
            a[k] = c[k - 1]
            b[k] = csnow[k] + (Gs[k - 1] + Gs[k]) * ebm.dt
            c[k] = 0.0
            rhs[k] = Gs[k - 1] * (ebm.Tsnow[k - 1] - ebm.Tsnow[k]) * ebm.dt + Gs[k] * (ebm.Tsoil[1] - ebm.Tsnow[k]) * ebm.dt
            tridiag(ebm.Nsnow, ebm.snow_gamma, a, b, c, rhs, dTs)
        end


        for k = 1:ebm.Nsnow
            ebm.Tsnow[k] = ebm.Tsnow[k] + dTs[k]
        end
        ebm.Gsoil = Gs[ebm.Nsnow] * (ebm.Tsnow[ebm.Nsnow] - ebm.Tsoil[1])

        SWEdt=sum(ebm.Sice)+sum(ebm.Sliq)
        

        dSice = ebm.Melt * ebm.dt
        IsoTotalMelt = 0.0  # Initialize total isotope  of meltwater
        MeltTotal = 0.0     # Initialize total melt 
        @inline function eps_il_18O(T::Float64)
                    # Majoube 1971 (liquid–vapor)
                 ln_alpha_lv = 1137.0/(T^2) - 0.4156/T - 0.0020667
                  # Majoube 1970 (ice–vapor)
                  ln_alpha_iv = (11839.0/T - 28.224) / 1000.0
                  α_il = exp(ln_alpha_iv - ln_alpha_lv)  
                  return 1000.0 * (α_il - 1.0)            
                 end
       
        for k = 1:ebm.Nsnow
            coldcont = csnow[k] * (cn.Tm - ebm.Tsnow[k])
            if (coldcont < 0.0)
                # global dSice  ### HACK
                dSice = dSice - coldcont / cn.Lf
                ebm.Tsnow[k] = cn.Tm
            end
            if (dSice > 0.0)
                if (dSice > ebm.Sice[k])       # Layer melts completely

                    ebm.MeltIso[k] = ebm.IceIso[k]  #isotope fractionation

                    dIso = ebm.MeltIso[k] * ebm.Sice[k]  # Total isotope mass in ice
                    
                    ebm.MeltLayer[k] = ebm.Sice[k]  # All ice melts
                    if ((ebm.Sliq[k] + ebm.Sice[k])> 1e-6)  
                        ebm.LiqIso[k] = (ebm.LiqIso[k] * ebm.Sliq[k] + dIso) / max(ebm.Sliq[k] + ebm.Sice[k], 1e-6)# Update liquid isotope concentration
                    else 
                        ebm.LiqIso[k] =  0.0
                    end  

                    dSice = dSice - ebm.Sice[k]
                    ebm.Ds[k] = 0.0
                    ebm.Sliq[k] = ebm.Sliq[k] + ebm.Sice[k]
                    ebm.Sice[k] = 0.0
                    ebm.IceIso[k] = 0.0 # Retain isotope signal in liquid before ice is lost                  
                else  

                     # Layer melts partially
                    frac_melt = dSice / ebm.Sice[k]
                    ebm.MeltLayer[k] = dSice       # Only part of the layer melts
                    if TaDay < ebm.Tas                   
                      ebm.εmelt= ebm.frac_A*runoffpeak^0.28* exp(-0.092 * runoffpeak)                    
                    else
                        ebm.εmelt = ebm.frac_ε2
                    end                  
                    ebm.MeltIso[k] = ebm.IceIso[k] - ebm.εmelt
                    dIso = ebm.MeltIso[k] * ebm.MeltLayer[k]  # Proportional isotope transfer
                  if ((ebm.Sice[k] - dSice) >1e-6)  
                    ebm.IceIso[k] =(ebm.IceIso[k] * ebm.Sice[k] - dIso) / (ebm.Sice[k] - dSice)  # Reduce ice isotope content  # Reduce ice isotope content
                else 
                    ebm.IceIso[k] = 0.0
                end  
                    if ((ebm.Sliq[k] + dSice) >1e-6)  
                        ebm.LiqIso[k] = (ebm.LiqIso[k] * ebm.Sliq[k] + dIso) / max(ebm.Sliq[k] + dSice, 1e-6)   # Update liquid isotope concentration
                    else 
                        ebm.LiqIso[k] = 0.0
                    end  
                    ebm.Ds[k] = (1.0 - frac_melt) * ebm.Ds[k]
                    ebm.Sice[k] = ebm.Sice[k] - dSice
                    ebm.Sliq[k] = ebm.Sliq[k] + dSice
                    dSice = 0.0 
                end
            end
        end
        if (sum(ebm.MeltLayer) > 1e-6)
            snowMeltIso = sum(ebm.MeltIso.*ebm.MeltLayer) / sum(ebm.MeltLayer)
        else
            snowMeltIso = 0.0
        end
        MeltTotal = MeltTotal+sum(ebm.MeltLayer)

        # Remove snow by sublimation
        dSice = max(ebm.Esnow, 0.0) * ebm.dt        
        if (dSice > 0.0)
            for k = 1:ebm.Nsnow
                if (dSice > ebm.Sice[k])       # Layer sublimates completely
                    # global dSice #### hack
                    dSice = dSice - ebm.Sice[k]
                    ebm.EIso[k]= ebm.IceIso[k]
                    ebm.Elayer[k] = ebm.Sice[k]
                    ebm.Ds[k] = 0.0
                    ebm.Sice[k] = 0.0
                    ebm.IceIso[k] = 0.0  # All ice is gone, so no isotope remains                    
                else                       # Layer sublimates partially
                    ebm.Ds[k] = (1.0 - dSice / ebm.Sice[k]) * ebm.Ds[k]
                   # --- Sublimation fractionation 
                  h  = clamp(RH / 100.0, 0.0, 1.0)                     # 
                   Ck = ebm.frac_Ck                                      # kinetic coeff (‰)

                  # Equilibrium (Majoube 1971;ice–vapor
                 alpha_eq   = exp((11839 / ebm.Tsnow[k] -28.224)/1000)
                 epsilon_eq = 1000.0 * (alpha_eq - 1.0)               # ‰
                 # Kinetic (Merlivat & Jouzel 1979 style)
                 epsilon_kin = Ck * (1.0 - h)                         # ‰
                 epsilon_total = max(epsilon_eq + epsilon_kin, 0.0)  
                 ebm.εsub = epsilon_total
                 ebm.EIso[k] = ebm.IceIso[k] - ebm.εsub 
                 ebm.Elayer[k] = dSice

                    if ((ebm.Sice[k] - ebm.Elayer[k]) >1e-6)  
                        ebm.IceIso[k] =(ebm.IceIso[k] * ebm.Sice[k] - ebm.EIso[k]*ebm.Elayer[k]) / (ebm.Sice[k] - ebm.Elayer[k])  # Reduce ice isotope content  # Reduce ice isotope content
                    else 
                        ebm.IceIso[k] = 0.0
                    end  
                    ebm.Sice[k] = ebm.Sice[k] - ebm.Elayer[k]
                    dSice = 0.0                # Sublimation exhausted
                end
            end          
        end

        # Snow hydraulics
        IsoRoffmass=0.0
        if ebm.hm == 0  #  Free-draining snow
            for k = 1:ebm.Nsnow
                # global Roff ### hack
                Roff = Roff + ebm.Sliq[k]
                IsoRoffmass=IsoRoffmass + Roff*RoffIso + ebm.Sliq[k]*ebm.LiqIso[k]
                if (Roff > 1e-6)  # Prevent division by zero
                    RoffIso = IsoRoffmass/Roff 
                else
                    RoffIso = 0.0
                end
                dSice = 0.0  
                ebm.Sliq[k] = 0.0
                ebm.LiqIso[k] = 0.0
            end
        elseif ebm.hm == 1  #  Bucket storage
            if Roff > 1e-12                
                m_old = ebm.Sliq[1]
                ebm.Sliq[1] = m_old + Roff
              if ebm.Sliq[1] > 1e-12
                  ebm.LiqIso[1] = (m_old*ebm.LiqIso[1] + Roff*RoffIso) / ebm.Sliq[1]
             else
                  ebm.LiqIso[1] = 0.0
              end
              Roff = 0.0                  # clear “rain-in-hand” so we don’t reapply
              RoffIso = 0.0
           end

            IsoRoffmass = 0.0               # accumulator for outgoing isotope mass

            for k = 1:ebm.Nsnow
                # global Roff ### hack
                phi = 0.0
                if (ebm.Ds[k] > eps(Float64))
                    phi = 1.0 - ebm.Sice[k] / (cn.rho_ice * ebm.Ds[k])
                end
                SliqMax = cn.rho_wat * ebm.Ds[k] * phi * ebm.Wirr

                if ebm.Sliq[k] > SliqMax + 1e-12
                   excess = ebm.Sliq[k] - SliqMax
                   δ_out  = ebm.LiqIso[k]            # composition of overflow from layer k
                   ebm.Sliq[k] = SliqMax             # retain up to capacity in k

                   if k < ebm.Nsnow
                # pass excess to next layer and MIX there immediately
                       m_old_next = ebm.Sliq[k+1]
                       ebm.Sliq[k+1] = m_old_next + excess
                        if ebm.Sliq[k+1] > 1e-12
                            ebm.LiqIso[k+1] = (m_old_next*ebm.LiqIso[k+1] + excess*δ_out) / ebm.Sliq[k+1]
                      else
                             ebm.LiqIso[k+1] = 0.0
                      end
                  else
                # bottom-layer overflow → external runoff
                       Roff  += excess
                       IsoRoffmass += excess * δ_out
                   end
              end
                coldcont = csnow[k] * (cn.Tm - ebm.Tsnow[k])
                if (coldcont > 0.0)            # Liquid can freeze
                    # global dSice #### hack
                   dSice = min(ebm.Sliq[k], coldcont / cn.Lf)

                   #Refreezing fractionation
                   T = ebm.Tsnow[k]
                   ln_alpha_lv = 1137.0/(T^2) - 0.4156/T - 0.0020667
                   ln_alpha_iv = (11839.0/T - 28.224)/1000.0
                   alpha    = exp(ln_alpha_iv - ln_alpha_lv)  
                   ε = (alpha - 1.0) * 1000.0
                   ebm.εfre = ε
  
                   IsoMassFreeze = (ebm.LiqIso[k]+ebm.εfre) * dSice  # Isotope mass moving into ice
                   ebm.Sliq[k] = ebm.Sliq[k] - dSice
                   ebm.Sice[k] = ebm.Sice[k] + dSice 
                    
                    if (ebm.Sice[k] > 1e-6)  
                        ebm.IceIso[k] =(ebm.IceIso[k] * (ebm.Sice[k] - dSice) + IsoMassFreeze) / ebm.Sice[k]  # Reduce ice isotope content  # Reduce ice isotope content
                    else 
                        ebm.IceIso[k] = 0.0
                    end  
                    if ebm.Sliq[k] > 1e-6   # Update liquid isotope concentration
                        ebm.LiqIso[k] = (ebm.LiqIso[k] * (ebm.Sliq[k]+ dSice ) - IsoMassFreeze) / ebm.Sliq[k]
                    else
                        ebm.LiqIso[k] = 0.0 
                    end
                    ebm.Tsnow[k] = ebm.Tsnow[k] + cn.Lf * dSice / csnow[k]
                end            
            end
           if Roff > 1e-12
              RoffIso = IsoRoffmass / Roff
          else
               RoffIso = 0.0     # or `missing` to avoid fake lines in plots
           end

             ebm.Roff    = Roff
            ebm.RoffIso = RoffIso
           
        end

        # Snow compaction
        if ebm.dm == 0  # Fixed snow density
            for k = 1:ebm.Nsnow
                ebm.Ds[k] = (ebm.Sice[k] + ebm.Sliq[k]) / ebm.rho0
            end
        elseif ebm.dm == 1  # Prognostic snow density
            tau = 3600.0 * ebm.trho
            for k = 1:ebm.Nsnow
                if (ebm.Ds[k] > eps(Float64))
                    ebm.rhosL[k] = (ebm.Sice[k] + ebm.Sliq[k]) / ebm.Ds[k]
                    if (ebm.Tsnow[k] >= cn.Tm)
                        if (ebm.rhosL[k] < ebm.rmlt)
                            ebm.rhosL[k] = ebm.rmlt + (ebm.rhosL[k] - ebm.rmlt) * exp(-ebm.dt / tau)
                        end
                    else
                        if (ebm.rhosL[k] < ebm.rcld)
                            ebm.rhosL[k] = ebm.rcld + (ebm.rhosL[k] - ebm.rcld) * exp(-ebm.dt / tau)
                        end
                    end
                    ebm.Ds[k] = (ebm.Sice[k] + ebm.Sliq[k]) / ebm.rhosL[k]
                end
            end
        end
    end  # Existing snowpack

    Etotal = sum(ebm.Elayer)
    if Etotal > 0
      EIso = sum(ebm.EIso.*ebm.Elayer)/Etotal
    else
      EIso = 0.0
    end

    # Add snowfall and frost to layer 1
    if (ebm.Esnow < -1e-6)
        
        dSice = Sf * ebm.dt - min(ebm.Esnow, 0.0) * ebm.dt 
        
    else
        dSice = Sf * ebm.dt
    end  
    ebm.Ds[1] = ebm.Ds[1] + dSice / ebm.rfs
    ebm.Sice[1] = ebm.Sice[1] + dSice

    if (ebm.Sice[1] > 1e-6)
        ebm.IceIso[1] = (ebm.IceIso[1] * (ebm.Sice[1] - dSice) + dSice * Iso) / ebm.Sice[1]
    else
     ebm.IceIso[1] = ebm.IceIso[1]
    end

    # New snowpack
    if (ebm.Nsnow == 0 && ebm.Sice[1] > 0.0)
        ebm.Nsnow = 1
        ebm.Tsnow[1] = min(Ta, cn.Tm)
    end

    # Calculate snow depth and SWE
    snowdepth = 0.0
    SWE = 0.0
    SiceIsomass = 0.0
    SliqIsomass = 0.0
    SWEIsomass = 0.0
    SWEIsomassL = 0.0
   
  
    for k = 1:ebm.Nsnow
       # global SWE
       # global snowdepth
        snowdepth = snowdepth + ebm.Ds[k]
        SWE = SWE + ebm.Sice[k] + ebm.Sliq[k]

        SiceIsomass = SiceIsomass + ebm.Sice[k] * ebm.IceIso[k]
        SliqIsomass = SliqIsomass + ebm.Sliq[k] * ebm.LiqIso[k]
        SWEIsomass = SiceIsomass + SliqIsomass 
    end
    if (SWE > 1e-6)  
       SWEIso = SWEIsomass/SWE
    else
        SWEIso = 0.0
    end

    if SWE < 1e-6
        for k = 1:ebm.Nsnow
            ebm.Sliq[k] = 0.0
            ebm.LiqIso[k] = 0.0
            ebm.Sice[k] = 0.0
            ebm.IceIso[k] = 0.0
            ebm.Ds[k] = 0.0
        end
        ebm.Nsnow = 0
        SWEIso =0.0               
    end

    # Store state of old layers
    D .= ebm.Ds
    S .= ebm.Sice
    W .= ebm.Sliq
    SIso .= ebm.IceIso
    WIso .= ebm.LiqIso

    for k = 1:ebm.Nsnow
        csnow[k] = ebm.Sice[k] * cn.hcap_ice + ebm.Sliq[k] * cn.hcap_wat
        E[k] = csnow[k] * (ebm.Tsnow[k] - cn.Tm)
    end
    Nold = ebm.Nsnow

    # Initialise new layers
    ebm.Ds[:] .= 0.0
    ebm.Sice[:] .= 0.0
    ebm.Sliq[:] .= 0.0
    ebm.IceIso[:] .= 0.0
    ebm.LiqIso[:] .= 0.0
    ebm.Tsnow[:] .= cn.Tm
    U[:] .= 0.0
    ebm.Nsnow = 0.0

    if (SWE > 0.0)       # Existing or new snowpack

        # Re-assign and count snow layers
        dnew = snowdepth
        ebm.Ds[1] = dnew
        k = 1
        if (ebm.Ds[1] > ebm.Dzsnow[1])
            for k = 1:ebm.Nsmax
                # global dnew   ##########  hack

                ebm.Ds[k] = ebm.Dzsnow[k]
                dnew = dnew - ebm.Dzsnow[k]
                if (dnew <= ebm.Dzsnow[k] || k == ebm.Nsmax)
                    ebm.Ds[k] = ebm.Ds[k] + dnew
                    break   ##### hack: was previously exit
                end
            end
        end
        ebm.Nsnow = 0
        for Ds in ebm.Ds
            if Ds > 0.0
                ebm.Nsnow += 1
            end
        end
        # Fill new layers from the top downwards
        knew = 1
        dnew = ebm.Ds[1]
        for kold = 1:Nold
            while true
                if (D[kold] < dnew)

                    # global dnew   ###### hack
                    # global knew   ###### hack
                    # Transfer all snow from old layer and move to next old layer
                    if (ebm.Sice[knew] + S[kold]) > 1e-6  # Avoid extreme dilution
                        ebm.IceIso[knew] = (ebm.IceIso[knew] * ebm.Sice[knew] + S[kold] * SIso[kold]) / (ebm.Sice[knew] + S[kold])
                    else
                        ebm.IceIso[knew] = 0.0  # Retain isotope signature if mass is small
                    end

                    if (ebm.Sliq[knew] + W[kold]) > 1e-6
                        ebm.LiqIso[knew] = (ebm.LiqIso[knew] * ebm.Sliq[knew] + W[kold] * WIso[kold]) / (ebm.Sliq[knew] + W[kold])
                      else
                        ebm.LiqIso[knew] = 0.0 
                      end

                    ebm.Sice[knew] = ebm.Sice[knew] + S[kold]
                    ebm.Sliq[knew] = ebm.Sliq[knew] + W[kold]
                    
                    U[knew] = U[knew] + E[kold]
                    dnew = dnew - D[kold]
                    break   ##### hack   exit
                else
                    # Transfer some snow from old layer and move to next new layer
                    wt = dnew / D[kold]

                    if ((ebm.Sice[knew] + wt * S[kold]) > 1e-6)
                        ebm.IceIso[knew] = (ebm.IceIso[knew] * ebm.Sice[knew] + wt * S[kold] * SIso[kold]) / (ebm.Sice[knew] + wt * S[kold])
                    else
                        ebm.IceIso[knew] = 0.0 
                    end
  
                    if ((ebm.Sliq[knew] + wt * W[kold]) > 1e-6)
                        ebm.LiqIso[knew] = (ebm.LiqIso[knew] * ebm.Sliq[knew] + wt * W[kold] * WIso[kold]) / (ebm.Sliq[knew] + wt * W[kold])
                    else
                        ebm.LiqIso[knew] = 0.0
                    end

                    ebm.Sice[knew] = ebm.Sice[knew] + wt * S[kold]
                    ebm.Sliq[knew] = ebm.Sliq[knew] + wt * W[kold]
                    U[knew] = U[knew] + wt * E[kold]
                    D[kold] = (1 - wt) * D[kold]
                    E[kold] = (1 - wt) * E[kold]
                    S[kold] = (1 - wt) * S[kold]
                    W[kold] = (1 - wt) * W[kold]
                    knew = knew + 1
                    if (knew > ebm.Nsnow)
                        break #### hack  exit
                    end
                    dnew = ebm.Ds[knew]
                end

            end
        end
      
    SWEIsomassL = 0.0     
    for k = 1:ebm.Nsnow       
        ebm.SWEL[k]= ebm.Sice[k] + ebm.Sliq[k]
        SWEIsomassL = ebm.Sice[k] * ebm.IceIso[k]+ ebm.Sliq[k] * ebm.LiqIso[k]
        if (ebm.SWEL[k] > 1e-6)  
            ebm.SWEIsoL[k] = SWEIsomassL/ebm.SWEL[k]
         else
            ebm.SWEIsoL[k] = 0.0
         end        
    end
        # Diagnose snow layer temperatures
        for k = 1:ebm.Nsnow
            csnow[k] = ebm.Sice[k] * cn.hcap_ice + ebm.Sliq[k] * cn.hcap_wat
            if (csnow[k] > eps(Float64))
                ebm.Tsnow[k] = cn.Tm + U[k] / csnow[k]
            end
        end
    end
    return snowdepth, SWE,snowMeltIso,SWEIso,MeltTotal,Roff,RoffIso,Etotal,EIso
end


