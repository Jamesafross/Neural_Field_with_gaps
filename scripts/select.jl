# Pipeline stage: select (see docs/pipeline.md).
#   julia --project=. scripts/select.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_select(config_from_args(ARGS))
