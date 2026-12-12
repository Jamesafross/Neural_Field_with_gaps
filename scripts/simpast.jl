# Pipeline stage: simpast (see docs/pipeline.md).
#   julia --project=. scripts/simpast.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_simpast(config_from_args(ARGS))
