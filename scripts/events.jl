# Pipeline stage: events (see docs/pipeline.md).
#   julia --project=. scripts/events.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_events(config_from_args(ARGS))
