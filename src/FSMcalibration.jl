module FSMCalibration
# Monte Carlo calibration of FSM-Iso against SWE, melt flux, δ18O in SWE and
# δ18O in melt flux (Section 2.3 of the paper).

include("FSM.jl")
using .FSM
using CSV, DataFrames, Random, Statistics, Dates

export PARAM_BOUNDS, PARAM_NAMES, simulate_with_params, evaluate_params, run_calibration,
       daily_table_for

# =============================================================================
# 1. Parameters calibrated simultaneously
# =============================================================================
# Snow-process parameters:
#   asmn  : minimum albedo for melting snow [-]
#   tmlt  : albedo decay time scale for melting snow [h]
#   Wirr  : irreducible liquid water content of snow [-]
#
# Isotope parameters:
#   frac_A  : melt fractionation amplitude [per mil]
#   frac_Ck : kinetic coefficient for sublimation fractionation [per mil]
#   frac_ε2 : melt fractionation offset for the warm regime [per mil]
#   Tas     : temperature threshold used in the melt-fractionation formulation [K]
const PARAM_BOUNDS = Dict(
    :asmn    => (0.50, 0.75),
    :tmlt    => (100.0, 500.0),
    :Wirr    => (0.005, 0.02),

    :frac_A  => (1.0, 5.0),
    :frac_Ck => (10.0, 15.0),
    :frac_ε2 => (0.1, 1.1),
    :Tas     => (273.15, 283.15),
)

const PARAM_NAMES = [
    :asmn,
    :tmlt,
    :Wirr,
    :frac_A,
    :frac_Ck,
    :frac_ε2,
    :Tas,
]

function sample_parameters(rng::AbstractRNG)
    values = map(PARAM_NAMES) do p
        lo, hi = PARAM_BOUNDS[p]
        lo + rand(rng) * (hi - lo)
    end
    return NamedTuple{Tuple(PARAM_NAMES)}(Tuple(values))
end

# =============================================================================
# 2. Calibration objectives (Section 2.3)
# =============================================================================
#   - SWE: simulated hourly SWE against every SWE_obs value.
#   - Melt flux: hourly simulated outflow (mm h-1) is summed to calendar-day
#     totals and compared with the daily lysimeter totals in runoff_obs (mm d-1).
#   - δ18O in melt flux: flux-weighted over the same calendar day.
#   - δ18O in SWE: simulated bulk value at 12:00, the hour the observations
#     are stored at.
#   - On an observation date without simulated outflow, the simulated δ18O in
#     melt flux is the simulated bulk-snowpack δ18O at the last hour with
#     SWE > SWE_FILL_MIN up to the end of that date, so every run is scored on
#     the same observation dates.
#   - NRMSE: RMSE divided by the standard deviation of all valid observations
#     of that variable (identical for every run).
#   - DE = sqrt(mean of the four NRMSE^2) (Eq. 33).
# =============================================================================
module Objectives

using Dates, Statistics, DataFrames

export fixed_scales, evaluate_four, daily_table

const OBS_HOUR = 12        # hour at which runoff_obs, Iso_runoff_obs and Iso_SWE_obs are stored
const SWE_FILL_MIN = 0.1   # mm; below this the pack δ18O is not used (numerical residue)

finite_value(x) = !ismissing(x) && isfinite(Float64(x))

# Values at one hour of the day, keyed by date
function value_at_hour(year, month, day, hour, values, h::Int)
    out = Dict{Date, Float64}()
    for i in eachindex(hour)
        if hour[i] == h && finite_value(values[i])
            out[Date(year[i], month[i], day[i])] = Float64(values[i])
        end
    end
    return out
end

observed_by_date(year, month, day, hour, values) =
    value_at_hour(year, month, day, hour, values, OBS_HOUR)

# Calendar-day outflow sums and flux-weighted daily δ18O
function daily_melt(year, month, day, hour, Mf, MfIso)
    qsum = Dict{Date, Float64}()
    imass = Dict{Date, Float64}()
    for i in eachindex(hour)
        key = Date(year[i], month[i], day[i])
        q = finite_value(Mf[i]) ? max(Float64(Mf[i]), 0.0) : 0.0
        qsum[key] = get(qsum, key, 0.0) + q
        if q > 0.0 && finite_value(MfIso[i])
            imass[key] = get(imass, key, 0.0) + q * Float64(MfIso[i])
        end
    end
    dmf = Dict{Date, Float64}(k => (q > 1e-9 ? get(imass, k, 0.0) / q : NaN) for (k, q) in qsum)
    return qsum, dmf
end

# Bulk-snowpack δ18O at the last hour with SWE > SWE_FILL_MIN up to the end of
# each date in `dates` (NaN if there was no snow before that date)
function snowpack_fill(year, month, day, hour, SWE, SWEIso, dates)
    out = Dict{Date, Float64}()
    isempty(dates) && return out
    ds = sort(collect(dates)); j = 1; last = NaN
    for i in eachindex(hour)
        d = Date(year[i], month[i], day[i])
        while j <= length(ds) && ds[j] < d
            out[ds[j]] = last; j += 1
        end
        j > length(ds) && break
        if finite_value(SWE[i]) && Float64(SWE[i]) > SWE_FILL_MIN && finite_value(SWEIso[i])
            last = Float64(SWEIso[i])
        end
    end
    while j <= length(ds)
        out[ds[j]] = last; j += 1
    end
    return out
end

# Simulated δ18O in melt flux on every observed date: daily value where there is
# outflow, snowpack value otherwise
function iso_mf_pairs(year, month, day, hour, SWE, SWEIso, Mf, MfIso, obs_IsoMf)
    _, dmfd = daily_melt(year, month, day, hour, Mf, MfIso)
    od = observed_by_date(year, month, day, hour, obs_IsoMf)
    dates = sort(collect(keys(od)))
    raw = [get(dmfd, d, NaN) for d in dates]
    fill_ = snowpack_fill(year, month, day, hour, SWE, SWEIso, dates)
    used = [isfinite(raw[k]) ? raw[k] : fill_[dates[k]] for k in eachindex(dates)]
    return (dates = dates, raw = raw, used = used, obs = [od[d] for d in dates])
end

# One normalizer (standard deviation) per variable, from all valid observations
function fixed_scales(year, month, day, hour, obs_SWE, obs_Mf, obs_IsoSWE, obs_IsoMf)
    swe = [Float64(x) for x in obs_SWE if finite_value(x)]
    mf = collect(values(observed_by_date(year, month, day, hour, obs_Mf)))
    isw = collect(values(observed_by_date(year, month, day, hour, obs_IsoSWE)))
    imf = collect(values(observed_by_date(year, month, day, hour, obs_IsoMf)))
    return (SWE = std(swe), Mf = std(mf), Iso_SWE = std(isw), Iso_Mf = std(imf),
            n_obs_SWE = length(swe), n_obs_Mf = length(mf),
            n_obs_Iso_SWE = length(isw), n_obs_Iso_Mf = length(imf))
end

function rmse_fixed(pred, obs, scale)
    p = Float64[]; o = Float64[]
    for (a, b) in zip(pred, obs)
        if finite_value(a) && finite_value(b)
            push!(p, Float64(a)); push!(o, Float64(b))
        end
    end
    isempty(p) && return (NaN, NaN, 0)
    r = sqrt(mean((p .- o) .^ 2))
    return r, r / scale, length(p)
end

function paired(simd::Dict{Date, Float64}, obsd::Dict{Date, Float64})
    dates = sort(collect(keys(obsd)))
    return [get(simd, d, NaN) for d in dates], [obsd[d] for d in dates]
end

"""
    evaluate_four(year, month, day, hour, SWE, Mf, SWEIso, MfIso,
                  obs_SWE, obs_Mf, obs_IsoSWE, obs_IsoMf, scales)

All inputs are hourly vectors of equal length. `Mf` is the hourly simulated
outflow from the snowpack (mm per hourly step). Returns the four RMSE/NRMSE
values, DE (Eq. 33) as `score`, and the pair counts.
"""
function evaluate_four(year, month, day, hour, SWE, Mf, SWEIso, MfIso,
                       obs_SWE, obs_Mf, obs_IsoSWE, obs_IsoMf, scales)
    RMSE_SWE, NRMSE_SWE, n_SWE = rmse_fixed(SWE, obs_SWE, scales.SWE)

    mfd, _ = daily_melt(year, month, day, hour, Mf, MfIso)
    p, o = paired(mfd, observed_by_date(year, month, day, hour, obs_Mf))
    RMSE_Mf, NRMSE_Mf, n_Mf = rmse_fixed(p, o, scales.Mf)

    p, o = paired(value_at_hour(year, month, day, hour, SWEIso, OBS_HOUR),
                  observed_by_date(year, month, day, hour, obs_IsoSWE))
    RMSE_Iso_SWE, NRMSE_Iso_SWE, n_Iso_SWE = rmse_fixed(p, o, scales.Iso_SWE)

    ip = iso_mf_pairs(year, month, day, hour, SWE, SWEIso, Mf, MfIso, obs_IsoMf)
    RMSE_Iso_Mf, NRMSE_Iso_Mf, n_Iso_Mf = rmse_fixed(ip.used, ip.obs, scales.Iso_Mf)
    n_Iso_Mf_missing = count(!isfinite, ip.raw)

    nm = (NRMSE_SWE, NRMSE_Mf, NRMSE_Iso_SWE, NRMSE_Iso_Mf)
    score = any(!isfinite, nm) ? Inf : sqrt(sum(x^2 for x in nm) / 4.0)   # Eq. 33

    return (score = score,
            RMSE_SWE = RMSE_SWE, RMSE_Mf = RMSE_Mf,
            RMSE_Iso_SWE = RMSE_Iso_SWE, RMSE_Iso_Mf = RMSE_Iso_Mf,
            NRMSE_SWE = NRMSE_SWE, NRMSE_Mf = NRMSE_Mf,
            NRMSE_Iso_SWE = NRMSE_Iso_SWE, NRMSE_Iso_Mf = NRMSE_Iso_Mf,
            n_SWE = n_SWE, n_Mf = n_Mf, n_Iso_SWE = n_Iso_SWE,
            n_Iso_Mf = n_Iso_Mf, n_Iso_Mf_missing = n_Iso_Mf_missing)
end

"""
    daily_table(year, month, day, hour, Mf, MfIso, obs_Mf, obs_IsoMf)

Daily series of one run.
Columns: date, Mf_daily_sim, Mf_daily_obs, dMf_daily_sim, dMf_obs.
"""
function daily_table(year, month, day, hour, Mf, MfIso, obs_Mf, obs_IsoMf)
    mfd, dmfd = daily_melt(year, month, day, hour, Mf, MfIso)
    mo = observed_by_date(year, month, day, hour, obs_Mf)
    io = observed_by_date(year, month, day, hour, obs_IsoMf)
    dates = sort(collect(keys(mfd)))
    return DataFrame(date = dates,
                     Mf_daily_sim = [mfd[d] for d in dates],
                     Mf_daily_obs = [get(mo, d, NaN) for d in dates],
                     dMf_daily_sim = [dmfd[d] for d in dates],
                     dMf_obs = [get(io, d, NaN) for d in dates])
end

end # module Objectives
using .Objectives

scales_for(input::Input, obs) = fixed_scales(input.year, input.month, input.day, input.hour,
                                             obs.SWE, obs.Mf, obs.Iso_SWE, obs.Iso_runoff)

# =============================================================================
# 3. Evaluate one parameter set
# =============================================================================
function evaluate_params(params::NamedTuple, input::Input, obs; scales = scales_for(input, obs))
    sim = simulate_with_params(params, input)
    return evaluate_four(input.year, input.month, input.day, input.hour,
                         sim.SWE, sim.Mf, sim.SWEIso, sim.RoffIso,
                         obs.SWE, obs.Mf, obs.Iso_SWE, obs.Iso_runoff, scales)
end

# daily series of one run
daily_table_for(sim, input::Input, obs) =
    daily_table(input.year, input.month, input.day, input.hour,
                sim.Mf, sim.RoffIso, obs.Mf, obs.Iso_runoff)

# Run FSM-Iso with one parameter set (also returns the snow-layer diagnostics)
function simulate_with_params(params::NamedTuple, input::Input)

    # -------------------------------------------------------------------------
    # 1. Construct FSM-Iso with calibrated parameters
    # -------------------------------------------------------------------------
    ebm = EBM{Float64}(
        zT    = 2.0,
        zvar  = false,
        Tsoil = [282.98, 284.17, 284.70, 284.70],

        # Calibrated snow parameters
        asmn = params.asmn,
        tmlt = params.tmlt,
        Wirr = params.Wirr,

        # Calibrated isotope parameters
        frac_A  = params.frac_A,
        frac_Ck = params.frac_Ck,
        frac_ε2 = params.frac_ε2,
        Tas      = params.Tas,

        # Fixed snow parameters
        asmx = 0.9,
       bthr = 2.0,
       rcld = 270.0,
       rmlt = 400.0,
       Salb = 2.0,
       tcld = 1600.0,
    )

    cn = Constants{Float64}()
    n  = length(input.year)

    # -------------------------------------------------------------------------
    # 2. Arrays mutated by run!
    # -------------------------------------------------------------------------
    snowdepth   = zeros(Float64, n)
    SWE         = zeros(Float64, n)
    snowMeltIso = zeros(Float64, n)
    SWEIso      = zeros(Float64, n)

    waterbal  = zeros(Float64, n)
    isobal    = zeros(Float64, n)
    MeltTotal = zeros(Float64, n)

    Roff    = zeros(Float64, n)
    RoffIso = zeros(Float64, n)

    Etotal = zeros(Float64, n)
    EIso   = zeros(Float64, n)
    Tsurf  = zeros(Float64, n)

    # -------------------------------------------------------------------------
    # 3. Run model and collect snow-layer diagnostics
    # -------------------------------------------------------------------------
    (
        SWEIsoL1, SWEIsoL2, SWEIsoL3,
        SWEL1,    SWEL2,    SWEL3,
        DSL1,     DSL2,     DSL3,
        DensityL1, DensityL2, DensityL3,
        snowdepth,SWEIso,SWE,RunoffIso,Runoff,
        eps_melt, eps_sub, eps_fre,

    ) = run!(
        ebm,
        cn,
        snowdepth,
        SWE,
        snowMeltIso,
        SWEIso,
        waterbal,
        isobal,
        MeltTotal,
        Roff,
        RoffIso,
        Etotal,
        EIso,
        Tsurf,
        input,
    )

    # -------------------------------------------------------------------------
    # 4. Return both calibration and snowpit outputs
    # -------------------------------------------------------------------------
    return (
        # Standard model outputs

        # Layer-wise snowpit isotope composition
        SWEIsoL1 = SWEIsoL1,
        SWEIsoL2 = SWEIsoL2,
        SWEIsoL3 = SWEIsoL3,

        # Layer-wise SWE
        SWEL1 = SWEL1,
        SWEL2 = SWEL2,
        SWEL3 = SWEL3,

        # Layer thickness
        DSL1 = DSL1,
        DSL2 = DSL2,
        DSL3 = DSL3,

        # Layer density
        DensityL1 = DensityL1,
        DensityL2 = DensityL2,
        DensityL3 = DensityL3,
        snowdepth   = snowdepth,
        SWE         = SWE,
        Mf          = Roff,
        SWEIso      = SWEIso,
        RoffIso     = RoffIso,
        # Fractionation diagnostics
        εmelt = eps_melt,
        εsub  = eps_sub,
        εfre  = eps_fre,
    )
end

# =============================================================================
# 4. Monte Carlo calibration of all seven parameters simultaneously
# =============================================================================
function run_calibration(
    Nsim::Integer,
    rng::AbstractRNG,
    save_top_k::Integer,
    input::Input,
    obs,
    dfF::DataFrame;
    out_top::AbstractString = "all7_calibration_top150.csv",
    out_all::AbstractString = "all7_calibration_all.csv",
    out_best_params::AbstractString = "all7_best_params.jl",
    out_best_sim::AbstractString = "all7_best_simulation.csv",
    out_best_daily::AbstractString = "all7_best_daily.csv",
)
    results = DataFrame(
        score = Float64[],
        RMSE_SWE = Float64[],
        RMSE_Mf = Float64[],
        RMSE_Iso_SWE = Float64[],
        RMSE_Iso_Mf = Float64[],
        NRMSE_SWE = Float64[],
        NRMSE_Mf = Float64[],
        NRMSE_Iso_SWE = Float64[],
        NRMSE_Iso_Mf = Float64[],
        n_SWE = Int[],             # pairs behind each metric
        n_Mf = Int[],
        n_Iso_SWE = Int[],
        n_Iso_Mf = Int[],
        n_Iso_Mf_missing = Int[],  # observed dates without simulated outflow
        asmn = Float64[],
        tmlt = Float64[],
        Wirr = Float64[],
        frac_A = Float64[],
        frac_Ck = Float64[],
        frac_ε2 = Float64[],
        Tas = Float64[],
    )

    best_score = Inf
    best_params = nothing
    best_metrics = nothing
    best_sim = nothing

    # normalizers fixed once from the observations
    scales = scales_for(input, obs)
    println("Fixed normalizers: ", scales)

    println("Running $Nsim Monte Carlo simulations for all 7 parameters simultaneously...")

    for i in 1:Nsim
        params = sample_parameters(rng)
        metrics = evaluate_params(params, input, obs; scales = scales)

        push!(results, (
            metrics.score,
            metrics.RMSE_SWE,
            metrics.RMSE_Mf,
            metrics.RMSE_Iso_SWE,
            metrics.RMSE_Iso_Mf,
            metrics.NRMSE_SWE,
            metrics.NRMSE_Mf,
            metrics.NRMSE_Iso_SWE,
            metrics.NRMSE_Iso_Mf,
            metrics.n_SWE,
            metrics.n_Mf,
            metrics.n_Iso_SWE,
            metrics.n_Iso_Mf,
            metrics.n_Iso_Mf_missing,
            params.asmn,
            params.tmlt,
            params.Wirr,
            params.frac_A,
            params.frac_Ck,
            params.frac_ε2,
            params.Tas,
        ))

        if metrics.score < best_score
            best_score = metrics.score
            best_params = params
            best_metrics = metrics
            best_sim = simulate_with_params(params, input)

            println(
                "New best at iteration $i: " *
                "score=$(round(metrics.score, digits=4)), " *
                "RMSE_SWE=$(round(metrics.RMSE_SWE, digits=4)), " *
                "RMSE_Mf=$(round(metrics.RMSE_Mf, digits=4)), " *
                "RMSE_Iso_SWE=$(round(metrics.RMSE_Iso_SWE, digits=4)), " *
                "RMSE_Iso_Mf=$(round(metrics.RMSE_Iso_Mf, digits=4))"
            )
        end

        if i % 100 == 0
            sort!(results, :score)
            CSV.write(out_top, first(results, min(save_top_k, nrow(results))))
        end
    end

    sort!(results, :score)
    CSV.write(out_all, results)
    CSV.write(out_top, first(results, min(save_top_k, nrow(results))))

    open(out_best_params, "w") do io
        println(io, "# Best simultaneous 7-parameter FSM-Iso calibration")
        println(io, "# Combined normalized score = ", best_score)
        if best_params === nothing
            println(io, "# No valid parameter set found")
        else
            println(io, "# RMSE_SWE = ", best_metrics.RMSE_SWE)
            println(io, "# RMSE_Mf = ", best_metrics.RMSE_Mf)
            println(io, "# RMSE_Iso_SWE = ", best_metrics.RMSE_Iso_SWE)
            println(io, "# RMSE_Iso_Mf = ", best_metrics.RMSE_Iso_Mf)
            println(io, "# Normalizers (std of observations) = ", scales)
            println(io, "# n pairs: SWE=", best_metrics.n_SWE, " Mf=", best_metrics.n_Mf,
                    " IsoSWE=", best_metrics.n_Iso_SWE, " IsoMf=", best_metrics.n_Iso_Mf,
                    " IsoMf missing=", best_metrics.n_Iso_Mf_missing)
            for p in PARAM_NAMES
                println(io, string(p), " = ", best_params[p])
            end
        end
    end

    if best_sim !== nothing
        best_df = DataFrame(
            time = DateTime.(dfF.year, dfF.month, dfF.day, dfF.hour),
            SWE_sim = best_sim.SWE,
            SWE_obs = obs.SWE,
            Mf_sim = best_sim.Mf,
            Mf_obs = obs.Mf,
            SWEIso_sim = best_sim.SWEIso,
            SWEIso_obs = obs.Iso_SWE,
            MfIso_sim = best_sim.RoffIso,
            MfIso_obs = obs.Iso_runoff,
            snowdepth_sim = best_sim.snowdepth,
        )
        CSV.write(out_best_sim, best_df)
        CSV.write(out_best_daily, daily_table_for(best_sim, input, obs))
    end

    println("Calibration complete.")
    println("Best score = $best_score")
    if best_metrics !== nothing
        println("Best RMSE_SWE = $(best_metrics.RMSE_SWE)")
        println("Best RMSE_Mf = $(best_metrics.RMSE_Mf)")
        println("Best RMSE_Iso_SWE = $(best_metrics.RMSE_Iso_SWE)")
        println("Best RMSE_Iso_Mf = $(best_metrics.RMSE_Iso_Mf)")
    end

    return results
end

end # module FSMCalibration
