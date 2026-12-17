# FSM-Iso-model
FSM-Iso is a Julia implementation of an isotope-enabled snowpack model developed from the original Factorial Snow Model (FSM). The model extends the physical snow mass and energy balance framework of FSM by adding stable water isotope tracking and isotope fractionation within the snowpack, allowing simulation of snow water equivalent, snow depth, melt flux, and their associated isotopic composition.

FSM-Iso is based on the original FSM developed by Richard Essery. The original FSM is a multi-physics energy balance model of snow accumulation and melt on the ground, written in Fortran and documented in Essery (2015). This repository adapts that modelling framework to Julia and extends it with isotope-enabled process representations.

## Attribution

This model builds on the original **Factorial Snow Model (FSM)** developed by **Richard Essery**:

- Original repository: [RichardEssery/FSM](https://github.com/RichardEssery/FSM)
- Original model description: Essery (2015)

The present repository is an independent Julia-based development that retains the physical basis of FSM while extending it to simulate snow isotope dynamics.

## Repository structure

The repository currently contains:

- `src/` — Julia source code for the FSM-Iso model
- `data/` — example input and observation data files
- `LICENSE` — MIT license
- `README.md` — repository documentation

The `src` directory includes the main model module and supporting routines for snow physics, soil processes, surface energy balance, turbulent exchange, isotope calculations, and calibration workflows. Key source files include:

- `FSM.jl`
- `run.jl`
- `snow_iso.jl`
- `surf_ebal.jl`
- `surf_exch.jl`
- `surf_props.jl`
- `soil.jl`
- `constants.jl`
- `types_isot.jl`
- `FSMcalibration.jl`
- `calibration.jl`

## Building the model

FSM-Iso is written in **Julia**. No separate compilation step is required in the same sense as the original Fortran FSM. Instead, the model is loaded and run through the Julia source files in `src/`.

The main module is defined in:

```julia
include("constants.jl")
include("types_isot.jl")
include("run.jl")
include("qsat.jl")
include("tridiag.jl")
include("surf_props.jl")
include("surf_exch.jl")
include("surf_ebal.jl")
include("snow_iso.jl")
include("soil.jl")
```

Required Julia packages used in the current workflow include:

* `CSV`
* `DataFrames`
* `Random`
* `Statistics`
* `Dates`

Depending on your Julia environment, you may also need to install any additional packages imported in the source files.

## Running the model

The calibration workflow used in the paper is provided through `src/calibration.jl` (run it with `julia src/calibration.jl`). This script:

1. loads the forcing and observation data from `data/`,
2. constructs the model input structure,
3. runs the model for 15,000 Monte Carlo parameter sets drawn uniformly within the parameter ranges,
4. evaluates each run against the four calibration objectives defined in `src/FSMcalibration.jl`: SWE, daily melt flux (simulated hourly melt flux summed per calendar day against the daily lysimeter totals), δ18O in SWE and flux-weighted daily δ18O in melt flux, each as RMSE normalised by the standard deviation of the observations, combined into DE,
5. writes all runs sorted by DE (`calibration_all_15000.csv`), the 150 behavioural runs (`calibration_top150.csv`) and the best parameter set and simulation.

## Driving data

The model reads hourly forcing and observations from `data/input.csv`. The input structure defined in `types_isot.jl` expects the following forcing variables:

| Variable | Description                                      | Units           |
| -------- | ------------------------------------------------ | --------------- |
| `year`   | Year                                             | –               |
| `month`  | Month                                            | –               |
| `day`    | Day                                              | –               |
| `hour`   | Hour                                             | 0–23            |
| `SW`     | Incoming shortwave radiation                     | W m⁻²           |
| `LW`     | Incoming longwave radiation                      | W m⁻²           |
| `Sf`     | Snowfall rate                                    | kg m⁻² s⁻¹      |
| `Rf`     | Rainfall rate                                    | kg m⁻² s⁻¹      |
| `Ta`     | Air temperature                                  | K               |
| `RH`     | Relative humidity                                | %               |
| `Ua`     | Wind speed                                       | m s⁻¹           |
| `Ps`     | Surface air pressure                             | Pa              |
| `Iso`    | δ18O of precipitation                            | ‰ (VSMOW)       |
| `TaDay`  | Daily mean air temperature                       | K               |

The calibration also reads the following observation columns (NaN where there is no observation):

| Variable         | Description                                    | Units     | Stored at |
| ---------------- | ---------------------------------------------- | --------- | --------- |
| `SWE_obs`        | Snow water equivalent                          | mm        | 00:00     |
| `Iso_SWE_obs`    | Bulk δ18O of the snowpack                      | ‰ (VSMOW) | 12:00     |
| `runoff_obs`     | Daily lysimeter melt flux (calendar-day total) | mm d⁻¹    | 12:00     |
| `Iso_runoff_obs` | δ18O of the daily lysimeter melt flux          | ‰ (VSMOW) | 12:00     |

The `data/` directory contains one file:

* `input.csv`: hourly forcing and observations, 01/07/2019–30/06/2020 (SWE on 28 days, δ18O in SWE on 31 days, lysimeter melt flux and its δ18O on 46 days).

## Model outputs

The core model run returns time series of:

* Snow depth
* Snow water equivalent (SWE)
* SWE isotopic composition
* Melt flux
* Melt flux isotopic composition
* Isotope fractionation terms related to melt, sublimation, and refreezing

The calibration workflow can also write:

* Calibration summary tables (all runs with RMSE, NRMSE and DE),
* The 150 behavioural (lowest DE) parameter sets.

## References

**Essery, R.** (2015).
*A Factorial Snowpack Model (FSM 1.0).*
Geoscientific Model Development, **8**, 3867–3876.
[https://doi.org/10.5194/gmd-8-3867-2015](https://doi.org/10.5194/gmd-8-3867-2015)

## License

This repository is distributed under the MIT License. Please also acknowledge the original FSM model and repository when using or adapting this code.
