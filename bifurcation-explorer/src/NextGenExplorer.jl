"""
    NextGenExplorer

Automatic bifurcation analysis and simulation of the E–I next-generation
neural mass model with gap junctions. Main entry points:

- [`run_bifurcation`](@ref)(cfg): automatic bifurcation diagram (`make bif`)
- [`run_simulation`](@ref)(cfg): time simulation, same parameters (`make sim`)
- [`load_config`](@ref)(path; overrides): read a parameter file
- [`find_equilibria`](@ref), [`point_rhs!`](@ref), [`point_jacobian`](@ref): model building blocks

See docs/ in the project folder for guides. In the REPL, `?name` shows the
docstring of any function.
"""
module NextGenExplorer

using LinearAlgebra, Printf, TOML
using BifurcationKit
const BK = BifurcationKit
import OrdinaryDiffEq as ODE
using Plots

include("model.jl")
include("config.jl")
include("explore_mass.jl")
include("simulate.jl")

export point_rhs!, point_rhs, point_jacobian, find_equilibria, steady_residuals, synchrony,
       load_config, model_params, param_lens,
       explore_point_model, summarize, plot_atlas, run_bifurcation,
       simulate_mass, run_simulation

end
