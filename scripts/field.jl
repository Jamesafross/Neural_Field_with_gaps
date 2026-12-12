# Field instabilities (bulk Hopf, Turing, Turing–Hopf) and their onset map.
#   julia --project=. scripts/field.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_field(config_from_args(ARGS))
