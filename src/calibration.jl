include("FSMcalibration.jl")

using .FSMCalibration
using Random, CSV, DataFrames

# =============================================================================
# Settings
# =============================================================================
# Monte Carlo sample: Nsim uniform draws within the Table 1 parameter ranges
Nsim = 15000
rng = Random.MersenneTwister(20261216)
save_top_k = 150                         # behavioural runs (lowest DE)

forcing_path = joinpath(@__DIR__, "..", "data", "input.csv")

# =============================================================================
# Load forcing and observations
# =============================================================================
dfF = CSV.read(forcing_path, DataFrame)

input = FSMCalibration.FSM.Input(
    dfF.year,
    dfF.month,
    dfF.day,
    dfF.hour,
    dfF.SW,
    dfF.LW,
    dfF.Sf,
    dfF.Rf,
    dfF.Ta,
    dfF.RH,
    dfF.Ua,
    dfF.Ps,
    dfF.Iso,
    dfF.TaDay,
)

# Four calibration targets: SWE, daily melt flux (lysimeter totals),
# δ18O in SWE and δ18O in melt flux
obs = (
    SWE = dfF.SWE_obs,
    Mf = dfF.runoff_obs,
    Iso_SWE = dfF.Iso_SWE_obs,
    Iso_runoff = dfF.Iso_runoff_obs,
)

# =============================================================================
# Score the parameter sets
# =============================================================================
const M = FSMCalibration

results = M.run_calibration(
    Nsim,
    rng,
    save_top_k,
    input,
    obs,
    dfF;
    out_top = "calibration_top150.csv",
    out_all = "calibration_all_15000.csv",
    out_best_params = "best_params.jl",
    out_best_sim = "best_simulation.csv",
    out_best_daily = "best_daily.csv",
)

println("\nTop 10 parameter sets:")
show(first(results, min(10, nrow(results))), allcols=true)
println()
