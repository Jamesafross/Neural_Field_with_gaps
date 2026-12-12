# Two-parameter diagrams for several values of a third parameter.
#   julia --project=. scripts/sweep.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_sweep(config_from_args(ARGS))
