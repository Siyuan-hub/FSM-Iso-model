include("FSM.jl")
include("FSMCalibration.jl")

using .FSMCalibration
using .FSM
using Random, CSV, DataFrames, Statistics

# ---------------------------
# Hyperparameters
# ---------------------------

Nsim = 200         # Number of Monte Carlo samples
rng = Random.MersenneTwister(round(Int, time()))
save_top_k = 150           # Keep top parameter sets
results_csv = "fsmCali_complinew(Tamean_modrunoff)2.csv"
best_params_jl = "fsm_best_cali_complinew(Tamean_modrunoff)2.jl"

# ---------------------------
# Load forcing data
# ---------------------------
forcing_path = "C:/Users/siywang24/OneDrive - University of Oulu and Oamk/Desktop/First step/FSM-Iso Model/data/input_Kenttarova_iso_2020adjusted_wind adjust(modrunoffmeaniso).csv"
dfF = CSV.File(forcing_path) |> DataFrame

# Build Input structure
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
    dfF.runoffpeak,
    dfF.TaDay
)

obs = (
    SWE = dfF.SWE_obs,
    depth = dfF.depth_obs,
    Iso_SWE = dfF.Iso_SWE_obs,
    Iso_runoff = dfF.Iso_runoff_obs,
    runoff = dfF.runoff_obs
)

run_calibration(
    Nsim, rng, save_top_k,
    "fsmCali_complinew(Tamean_modrunoff)2.csv",
    "fsm_best_cali_complinew(Tamean_modrunoff)2.jl",
    input, obs, dfF;
    out_all   = "calib_all_15000_2.csv",
    out_front = "pareto_front_ed_le_threshold_2.csv",
    out_best  = "best_simulation_all_2.csv",
    ed_threshold = 1.0
)
