# Whole exploration: sample -> bifurcations -> simulations past each one.
#   julia --project=. scripts/pipeline.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_pipeline(config_from_args(ARGS))
