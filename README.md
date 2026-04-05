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
````

Required Julia packages used in the current workflow include:

* `CSV`
* `DataFrames`
* `Random`
* `Statistics`
* `Dates`

Depending on your Julia environment, you may also need to install any additional packages imported in the source files.

## Running the model

A calibration and simulation workflow is currently provided through `src/calibration.jl`. In its present form, this script:

1. loads forcing and observation data from a CSV file,
2. constructs the model input structure,
3. samples parameter sets,
4. runs Monte Carlo calibration,
5. evaluates model performance against observed SWE and runoff isotope data,
6. writes calibration results and best simulations to output files.

At present, the forcing file path in `src/calibration.jl` is hard-coded, so it should be edited before running the model on another system.

## Driving data

The current implementation reads forcing data from a CSV file. The input structure defined in `types_isot.jl` expects the following variables:

| Variable     | Description                                 |
| ------------ | ------------------------------------------- |
| `year`       | Year                                        |
| `month`      | Month                                       |
| `day`        | Day                                         |
| `hour`       | Hour                                        |
| `SW`         | Incoming shortwave radiation                |
| `LW`         | Incoming longwave radiation                 |
| `Sf`         | Snowfall                                    |
| `Rf`         | Rainfall                                    |
| `Ta`         | Air temperature                             |
| `RH`         | Relative humidity                           |
| `Ua`         | Wind speed                                  |
| `Ps`         | Surface air pressure                        |
| `Iso`        | Isotopic composition of precipitation input |
| `runoffpeak` | Runoff-related calibration/input variable   |
| `TaDay`      | Daily air temperature metric                |

The `data/` directory currently includes:

* `input_Kenttarova_iso_2020adjusted_wind adjust(modrunoffmeaniso).csv`
* `SWEsnowdepth_obs.xlsx`

These files provide an example forcing/observation dataset for the model workflow.

## Model outputs

The core model run returns time series of:

* Snow depth
* Snow water equivalent (SWE)
* SWE isotopic composition
* Melt flux
* Melt flux isotopic composition
* Isotope fractionation terms related to melt, sublimation, and refreezing

The calibration workflow can also write:

* Calibration summary tables,
* Pareto/front or top-performing parameter sets,
* Best-parameter files,
* Best-simulation output time series.

## References

**Essery, R.** (2015).
*A Factorial Snowpack Model (FSM 1.0).*
Geoscientific Model Development, **8**, 3867–3876.
[https://doi.org/10.5194/gmd-8-3867-2015](https://doi.org/10.5194/gmd-8-3867-2015)

## License

This repository is distributed under the MIT License. Please also acknowledge the original FSM model and repository when using or adapting this code.
