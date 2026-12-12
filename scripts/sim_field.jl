# Time simulation of the E–I neural field on a ring, same parameter file.
#   julia --project=. scripts/sim_field.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_field_simulation(config_from_args(ARGS))
