"""
    NextGenExplorer

Automatic bifurcation analysis and simulation of the E–I next-generation
neural mass model with gap junctions.

Interactive use (cli/interactive.jl): [`load_params`](@ref) then
[`check`](@ref), [`bif`](@ref), [`field`](@ref), [`potassium`](@ref),
[`sim`](@ref), [`simfield`](@ref), [`sample`](@ref), [`sweep`](@ref),
[`sensitivity`](@ref), [`autoexplore`](@ref) (the pipeline), [`reproduce`](@ref). Each takes a
preset name, parameter file or loaded config plus keyword changes, saves its
results, and returns a [`Run`](@ref). They call the functions below, which
the `make` commands also use:

- [`run_bifurcation`](@ref)(cfg): automatic bifurcation diagram (`make analyse MODE=bif`)
- [`run_simulation`](@ref)(cfg): time simulation, same parameters (`make sim`)
- [`run_field_simulation`](@ref)(cfg): field time simulation on a ring, perturbed along a chosen mode (`make sim FIELD=1`)
- [`run_select`](@ref), [`run_events`](@ref), [`run_simpast`](@ref): the pipeline stages (`make pipeline STAGE=select`, `make pipeline STAGE=events`, `make pipeline STAGE=simpast`)
- [`run_pipeline`](@ref)(cfg): all stages chained (`make pipeline`)
- [`run_field`](@ref)(cfg): field instabilities: bulk Hopf, Turing, Turing–Hopf (`make analyse MODE=field`)
- [`run_sensitivity`](@ref)(cfg): how much each parameter moves each bifurcation (`make explore MODE=sensitivity`)
- [`run_sample`](@ref)(cfg): sample many parameters, label regimes (`make explore MODE=sample`)
- [`run_sweep`](@ref)(cfg): 2-parameter diagrams over a third parameter (`make explore MODE=sweep`)
- [`run_potassium`](@ref)(cfg): fast–slow picture with extracellular K⁺ (`make analyse MODE=potassium`)
- [`MODELS`](@ref): named model variants (gap layout × K⁺ model), chosen by `[model] variant`
- [`load_config`](@ref)(path; overrides): read a parameter file
- [`find_equilibria`](@ref), [`point_rhs!`](@ref), [`point_jacobian`](@ref): model building blocks

Source layout: `core/` holds model-agnostic numerics (kernels as transfer
functions, root finding, event location, ring grid), `model/` the E–I model
itself, `analysis/` what the commands run, `cli/` parameter files and
commands. See the documentation (docs/) for guides and the full API. In the REPL, `?name` shows the
docstring of any function.
"""
module NextGenExplorer

using LinearAlgebra, Printf, Random, TOML
using BifurcationKit
import BifurcationKit: set   # extended for TiedLens (core/tied_lens.jl)
const BK = BifurcationKit
import OrdinaryDiffEq as ODE
using Plots

# core/: model-agnostic numerics (no knowledge of the E–I model)
include("core/roots.jl")
include("core/kernels.jl")
include("core/events.jl")
include("core/ring.jl")
include("core/tied_lens.jl")

# model/: the E–I next-generation neural mass / field model
include("model/parameters.jl")
include("model/variants.jl")
include("model/equations.jl")
include("model/potassium.jl")
include("model/field.jl")
include("model/levels.jl")

# analysis/: what the commands run
include("analysis/continuation.jl")
include("analysis/crossings.jl")
include("analysis/simulate_mass.jl")
include("analysis/simulate_field.jl")
include("analysis/fast_slow.jl")
include("analysis/sensitivity.jl")
include("analysis/field_scan.jl")
include("analysis/sample.jl")
include("analysis/sweep.jl")
include("analysis/pipeline.jl")
include("analysis/reproduce.jl")

# cli/: parameter files, presets and the `make` commands
include("cli/config.jl")
include("cli/presets.jl")
include("cli/commands.jl")
include("cli/interactive.jl")

# interactive (REPL) interface: cli/interactive.jl
export load_params, check, bif, field, potassium, sim, simfield, sample, sweep, autoexplore, reproduce,
       Run, figure, save_figure

export run_check, list_models, config_from_args, apply_overrides!,
       presets, load_preset, run_reproduce, reproduce_all, list_presets, mass_crossings, field_crossings, check_expectation,
       point_rhs!, point_rhs, point_jacobian, find_equilibria, steady_residuals, synchrony,
       load_config, model_params, param_lens,
       explore_point_model, summarize, plot_atlas, run_bifurcation,
       simulate_mass, run_simulation, initial_state, describe_states, pick_state, leading_mode,
       RingGrid, field_rhs, simulate_field, run_field_simulation, homogeneous_field_state,
       add_field_mode!, measured_growth, classify_field_run, save_field_run,
       run_pipeline, pipeline_sets, run_select, run_events, run_simpast, read_events, write_param_file,
       locate_events, Event, Probe, MASS, field_level,
       field_params, field_steady_states, field_matrix, dispersion, unstable_modes, regime,
       sensitivity, run_sensitivity, run_field, field_onset_map,
       sample_regimes, run_sample, run_sweep,
       potassium_equilibria, fast_params, fast_slow_diagram, run_potassium, is_model_param,
       MODELS, model_name, model_spec, free_params, effective_drive

end
