# How far each parameter moves each bifurcation.
#   julia --project=. scripts/sensitivity.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_sensitivity(config_from_args(ARGS))
