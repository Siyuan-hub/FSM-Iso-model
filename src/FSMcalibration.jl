module FSMCalibration
include("FSM.jl")  # path to your FSM module file
using .FSM         # bring it into scope

using CSV, DataFrames, Random, Statistics,Dates

export run_calibration


# ---------------------------
# Parameter bounds
# ---------------------------
const param_bounds = Dict(

    :frac_A    => (1.0, 5.0),
    :frac_Ck   => (10.0,15.0),
    :frac_ε2   => (0.1, 1.1),
    :Tas   =>      (273.15, 283.15)
)

const param_names = [ :frac_A , :frac_ε2,
    :frac_Ck,:Tas ]

is_valid(x) = !ismissing(x) && !(x isa Real && isnan(x))

function sample_parameters(rng)
    vals = map(param_names) do p
        lo, hi = param_bounds[p]
        rand(rng) * (hi - lo) + lo
    end
    return NamedTuple{Tuple(param_names)}(Tuple(vals))
end
#for calibration
function simulate_with_params(params::NamedTuple, input::Input)
    # Construct the model using only the params you actually use
    ebm = EBM{Float64}(
        zT = 2.0, zvar = false,
        Tsoil = [282.98, 284.17, 284.70, 284.70],
        frac_A = params.frac_A,
        frac_ε2 = params.frac_ε2,
        frac_Ck = params.frac_Ck,
        Tas = params.Tas
    )

    cn = Constants{Float64}()
    n  = length(input.year)

    
    snowdepth  = Vector{Float64}(undef, n)
    SWE        = Vector{Float64}(undef, n)
    snowMeltIso = similar(SWE)
    SWEIso     = Vector{Float64}(undef, n)
    waterbal   = similar(SWE)
    isobal     = similar(SWE)
    MeltTotal  = similar(SWE)
    Roff       = Vector{Float64}(undef, n)
    RoffIso    = Vector{Float64}(undef, n)
    Tsurf      = Vector{Float64}(undef, n)

   
    sd, swe_iso, swe, roff_iso_ret, roff_ret, eps_melt, eps_sub, eps_fre =
        run!(ebm, cn, snowdepth, SWE, snowMeltIso, SWEIso, waterbal,
             isobal, MeltTotal, Roff, RoffIso, Tsurf, input)

    
    return (snowdepth = sd,
            SWE       = swe,
            SWEIso    = swe_iso,
            Roff      = roff_ret,
            RoffIso   = roff_iso_ret,
            εmelt     = eps_melt,
            εsub      = eps_sub,
            εfre      = eps_fre)
end

#=#for snowpit calculation
function simulate_with_params(params::NamedTuple, input::Input)
    # Construct the model using only the params you actually use
    ebm = EBM{Float64}(
        zT = 2.0, zvar = false,
        Tsoil = [282.98, 284.17, 284.70, 284.70],
        frac_A = params.frac_A,
       # frac_k = params.frac_k,
      #  frac_b = params.frac_b,
       # frac_c = params.frac_c,
        frac_ε2 = params.frac_ε2,
        frac_Ck = params.frac_Ck,
        Tas = params.Tas
    )

    cn = Constants{Float64}()
    n  = length(input.year)

    # Preallocate arrays expected by `run!`
    snowdepth  = Vector{Float64}(undef, n)
    SWE        = Vector{Float64}(undef, n)
    snowMeltIso = similar(SWE)
    SWEIso     = Vector{Float64}(undef, n)
    waterbal   = similar(SWE)
    isobal     = similar(SWE)
    MeltTotal  = similar(SWE)
    Roff       = Vector{Float64}(undef, n)
    RoffIso    = Vector{Float64}(undef, n)
    Tsurf      = Vector{Float64}(undef, n)
    Etotal     = Vector{Float64}(undef, n)
    EIso       = Vector{Float64}(undef, n)

    # IMPORTANT: `run!` now *returns* the outputs (including ε-terms)
    sd, swe_iso, swe, roff_iso_ret, roff_ret, eps_melt, eps_sub, eps_fre,Etotal,EIso =
        run!(ebm, cn, snowdepth, SWE, snowMeltIso, SWEIso, waterbal,
             isobal, MeltTotal, Roff, RoffIso, Etotal,EIso,Tsurf, input)

   SWEIsoL1, SWEIsoL2, SWEIsoL3,
    SWEL1,    SWEL2,    SWEL3,
    DSL1,     DSL2,     DSL3,
    DensityL1, DensityL2, DensityL3,
    eps_melt, eps_sub,  eps_fre,Etotal,EIso,LEsrf = run!(ebm, cn,snowdepth, SWE, snowMeltIso, SWEIso,waterbal, isobal, MeltTotal,
             Roff, RoffIso,Etotal,EIso, Tsurf, input)

    # Return values consistent with new run! outputs
    return (SWEIsoL1  = SWEIsoL1, SWEIsoL2 = SWEIsoL2, SWEIsoL3 = SWEIsoL3,
        SWEL1     = SWEL1,    SWEL2    = SWEL2,    SWEL3    = SWEL3,
        DSL1      = DSL1,     DSL2     = DSL2,     DSL3     = DSL3,
        DensityL1 = DensityL1, DensityL2 = DensityL2, DensityL3 = DensityL3,
            εmelt     = eps_melt,
            εsub      = eps_sub,
            εfre      = eps_fre,
            Etotal  = Etotal,
            EIso  = EIso,
            LEsrf = LEsrf)
end=#



function evaluate_params(params, input, obs, dfF)
    sim = simulate_with_params(params, input)

    
    function nrmse(pred::AbstractVector{<:Real}, obsv::AbstractVector{<:Real})
        @assert length(pred) == length(obsv)
        x = Float64.(pred); y = Float64.(obsv)
        se = Float64[]; yy = Float64[]
        @inbounds for i in eachindex(x)
            if isfinite(x[i]) && isfinite(y[i])
                push!(se, (x[i] - y[i])^2); push!(yy, y[i])
            end
        end
        isempty(se) && return NaN
        return sqrt(mean(se))
    end

    dfp = DataFrame(
        year    = input.year,
        month   = input.month,
        day     = input.day,
        hour    = input.hour,
        i_sn    = sim.SWEIso,
        SWE     = sim.SWE,
        i_roff  = sim.RoffIso,
        Q       = sim.Roff,
        obs_swe = obs.Iso_SWE,
        obs_m   = obs.Iso_runoff
    )

pred_swe = combine(
    groupby(filter(:hour => ==(10), dfp), [:year, :month, :day]),
    [:i_sn, :SWE] => ((iso, swe) -> first(iso)) => :daily_i_sn
)

    pred_runoff = combine(groupby(dfp, [:year, :month, :day]),
        [:i_roff, :Q] => ((iso, q) ->
            sum(q) > 0 ? sum(q .* iso) / sum(q) : NaN
        ) => :daily_i_roff
    )

    swe_obs_noon = dfp[dfp.hour .== 12, [:year, :month, :day, :obs_swe]]
    run_obs_noon = dfp[dfp.hour .== 12, [:year, :month, :day, :obs_m]]

    swe_join = innerjoin(pred_swe, swe_obs_noon, on = [:year, :month, :day], makeunique = true)
    run_join = innerjoin(pred_runoff, run_obs_noon, on = [:year, :month, :day], makeunique = true)

    nrmse_SWEiso    = nrmse(swe_join.daily_i_sn,  swe_join.obs_swe)
    nrmse_Runoffiso = nrmse(run_join.daily_i_roff, run_join.obs_m)

    dist = sqrt((nrmse_SWEiso^2 + nrmse_Runoffiso^2) / 2)

    return (dist, nrmse_SWEiso, nrmse_Runoffiso)
end


function run_calibration(Nsim, rng, save_top_k, results_csv, best_params_jl, input, obs, dfF;
                         out_all="calib_all_15000.csv",
                         out_front="pareto_front_ed_le_threshold.csv",  # will contain TOP-150 by ED (no threshold)
                         out_best="best_simulation_all.csv",
                         ed_threshold=1.0)  # ignored

    # --------------------------------------
    # Prepare result DataFrame
    # --------------------------------------
    results = DataFrame(dist=Float64[], nrmse_SWEiso=Float64[], nrmse_Runoffiso=Float64[])
    for p in param_names
        results[!, p] = Float64[]
    end

    best_score = Inf
    best_params = nothing
    best_sim = nothing

    # --------------------------------------
    # Monte Carlo loop
    # --------------------------------------
    println("→ Running $Nsim Monte Carlo iterations...")
    for i in 1:Nsim
        params = sample_parameters(rng)
        dist, nrmse_SWEiso, nrmse_Runoffiso = evaluate_params(params, input, obs, dfF)

        push!(results, merge(Dict(:dist=>dist,
                                  :nrmse_SWEiso=>nrmse_SWEiso,
                                  :nrmse_Runoffiso=>nrmse_Runoffiso),
                             Dict(p => params[p] for p in param_names)))

        if dist < best_score
            best_score = dist
            best_params = params
            # also save the simulation itself
            best_sim = simulate_with_params(params, input)
            println("New best (smaller dist): $(round(dist, digits=4)) at iteration $i")
        end

        if i % 100 == 0
            sort!(results, :dist, rev=false)
            CSV.write(results_csv, first(results, min(i, save_top_k)))
        end
    end

    # --------------------------------------
    # Final save: top-k and best param file
    # --------------------------------------
    sort!(results, :dist, rev=false)
    CSV.write(results_csv, first(results, min(nrow(results), save_top_k)))

    open(best_params_jl, "w") do io
        println(io, "# Best parameters (Score = $best_score)")
        if best_params === nothing
            println(io, "# No valid parameter set found")
        else
            for p in param_names
                println(io, "$p = ", best_params[p])
            end
        end
    end

    # --------------------------------------
    # NEW OUTPUTS
    # --------------------------------------
    println("Saving all solutions → $out_all")
    CSV.write(out_all, results)

    # TOP-150 by ED (dist), NO THRESHOLD
    println("Saving TOP-150 by ED (no threshold) → $out_front")
    top150 = first(results, min(150, nrow(results)))  # results already sorted by :dist asc
    CSV.write(out_front, top150)

    # Best simulation hourly outputs
    if best_sim !== nothing
        println("Saving best simulation → $out_best")
        df_best = DataFrame(
            time = DateTime.(dfF.year, dfF.month, dfF.day, dfF.hour),
            SWE = best_sim.SWE,
            depth = best_sim.snowdepth,
            runoff = best_sim.Roff,
            δ_SWE = best_sim.SWEIso,
            δ_runoff = best_sim.RoffIso
        )
        CSV.write(out_best, df_best)
    end

    return results
end
end # module