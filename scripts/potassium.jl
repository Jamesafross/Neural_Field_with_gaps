# Fast–slow picture with extracellular K+ (thesis Ch 6).
#   julia --project=. scripts/potassium.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
run_potassium(config_from_args(ARGS))
