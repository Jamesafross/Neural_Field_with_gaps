# Shared command-line handling: julia --project=. scripts/X.jl [params.toml] [key=value ...]
using NextGenExplorer

"""
    config_from_args(args)

Turn command-line arguments into a config. An argument ending in `.toml` is
the parameter file (default `params/default.toml`); every other argument is
an override `key=value` or `section.key=value` (see `load_config`).
"""
function config_from_args(args)
    params = "params/default.toml"
    overrides = String[]
    for a in args
        if endswith(a, ".toml")
            params = a
        else
            push!(overrides, a)
        end
    end
    isfile(params) || error("Parameter file not found: $params")
    println("Parameters: $params", isempty(overrides) ? "" : "  with  " * join(overrides, " "))
    return load_config(params; overrides)
end
