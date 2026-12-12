# Time simulation of the E–I mass model, same parameter file as bif_mass.jl.
#   julia --project=. scripts/sim_mass.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_simulation(config_from_args(ARGS))
