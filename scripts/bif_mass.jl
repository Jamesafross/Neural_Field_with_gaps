# Automatic bifurcation diagram of the E–I mass model.
#   julia --project=. scripts/bif_mass.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_bifurcation(config_from_args(ARGS))
