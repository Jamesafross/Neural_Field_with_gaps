# Sample many parameters and label the regime of each sample.
#   julia --project=. scripts/sample.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_sample(config_from_args(ARGS))
