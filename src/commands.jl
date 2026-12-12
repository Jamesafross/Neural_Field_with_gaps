# commands.jl
# The command line: every make target calls scripts/run.jl, which calls
# `main(ARGS)` here. One command per kind of work, with a mode:
#
#   analyse  check | bif | field | potassium | models
#   sim      mass | field
#   explore  sample | sweep | sensitivity
#   pipeline all | select | events | simpast

"""
    run_check(cfg)

Steady states and the leading eigenvalue of each, for the point model
(`make analyse`, the default mode). Instant; no plots.
"""
function run_check(cfg)
    p = model_params(cfg)
    eqs = find_equilibria(p)
    println("Model \"", p.variant, "\" (", model_spec(p.variant).doc, "), ",
            p.conductance ? "conductance" : "current", " synapses")
    println(length(eqs), " steady state(s)")
    for u in eqs
        λ = sort(eigvals(point_jacobian(u, p)), by = real, rev = true)
        println("  R_E = ", round(u[1], sigdigits = 5), "  R_I = ", round(u[3], sigdigits = 5),
                "  V_E = ", round(u[2], sigdigits = 5), "  V_I = ", round(u[4], sigdigits = 5),
                length(u) > 12 ? "  K = $(round(u[13], sigdigits = 5))" : "",
                "  leading λ = ", round(λ[1], sigdigits = 4), real(λ[1]) < 0 ? "  (stable)" : "  (unstable)")
    end
    return eqs
end

"""
    list_models(cfg = nothing)

Print the named model variants (`make analyse MODE=models`).
"""
function list_models(cfg = nothing)
    for (k, v) in sort(collect(MODELS))
        println(rpad(k, 26), v.doc)
    end
end

"""
    COMMANDS

`command => (default mode, mode => (function, description))`. The
functions take a config from [`load_config`](@ref).
"""
const COMMANDS = Dict(
    "analyse" => ("check", Dict(
        "check" => (run_check, "steady states + stability (instant)"),
        "bif" => (run_bifurcation, "mass model: automatic bifurcation diagram (continuation)"),
        "field" => (run_field, "field: bulk Hopf / Turing / Turing–Hopf onsets and onset map"),
        "potassium" => (run_potassium, "extracellular K⁺: fast–slow diagram (a -potassium model)"),
        "models" => (list_models, "list the named model variants (use with MODEL=…)"))),
    "sim" => ("mass", Dict(
        "mass" => (run_simulation, "mass model time series"),
        "field" => (run_field_simulation, "field on a ring, kicked along the critical mode"))),
    "explore" => ("sample", Dict(
        "sample" => (run_sample, "sample parameter space, label regimes"),
        "sweep" => (run_sweep, "2-parameter diagrams over a third parameter"),
        "sensitivity" => (run_sensitivity, "how far each parameter moves each bifurcation"))),
    "reproduce" => ("all", Dict(
        "all" => (nothing, "check against the thesis and redraw the figure (all presets: checks only)"),
        "check" => (nothing, "only check the numbers, no plots"),
        "list" => (nothing, "list the presets"))),
    "pipeline" => ("all", Dict(
        "all" => (run_pipeline, "select → events → simpast for every selected set, with summary"),
        "select" => (run_select, "sample; save interesting sets as parameter files"),
        "events" => (run_events, "steady states + bifurcations near PARAMS → events.csv"),
        "simpast" => (run_simpast, "simulate the set and just past each bifurcation in events.csv")))
)

"Print every command and mode."
function print_usage(io = stdout)
    println(io, "make <command> [MODE=… | STAGE=… | FIELD=1] [PARAMS=file.toml | PRESET=name] [MODEL=name] [SET=\"key=value …\"]\n")
    println(io, "  setup                 install packages (first time only)")
    println(io, "  test                  run the test suite")
    for cmd in ("analyse", "sim", "explore", "pipeline", "reproduce")
        def, modes = COMMANDS[cmd]
        println(io, "  ", cmd)
        for m in sort(collect(keys(modes)), by = m -> (m != def, m))
            println(io, "      ", rpad(m * (m == def ? " (default)" : ""), 22), modes[m][2])
        end
    end
    println(io, "\nModes: analyse/explore use MODE=…, sim uses FIELD=1 (or MODE=field), pipeline uses STAGE=….")
end

"""
    config_from_args(args)

Turn command-line arguments into a config. An argument ending in `.toml` is
the parameter file (default `params/default.toml`); every other argument is
an override `key=value` or `section.key=value` (see `load_config`).
`preset=name` uses a preset from params/presets.toml instead of a file.
"""
function config_from_args(args)
    params = joinpath(PROJECT_ROOT, "params", "default.toml")
    overrides = String[]
    preset = nothing
    for a in args
        isempty(strip(a)) && continue
        if startswith(a, "preset=")
            preset = String(a[8:end])
        elseif endswith(a, ".toml")
            params = a
        else
            push!(overrides, a)
        end
    end
    if !isnothing(preset)
        println("Preset: ", preset, isempty(overrides) ? "" : "  with  " * join(overrides, " "))
        return load_preset(preset; overrides)
    end
    isfile(params) || error("Parameter file not found: $params")
    println("Parameters: ", relpath(abspath(params), PROJECT_ROOT), isempty(overrides) ? "" : "  with  " * join(overrides, " "))
    return load_config(params; overrides)
end

"""
    main(args)

`scripts/run.jl <command> [mode] [params.toml] [key=value …]`: run one
command of [`COMMANDS`](@ref). An empty mode means the default.
"""
function main(args)
    args = filter(a -> !isempty(strip(a)), collect(String, args))
    if isempty(args) || args[1] in ("help", "-h", "--help")
        print_usage()
        return nothing
    end
    cmd = args[1]
    haskey(COMMANDS, cmd) || (print_usage(); error("Unknown command '$cmd'"))
    def, modes = COMMANDS[cmd]
    rest = args[2:end]
    mode = (!isempty(rest) && haskey(modes, rest[1])) ? popfirst!(rest) : def
    if !isempty(rest) && !endswith(rest[1], ".toml") && !occursin('=', rest[1])
        error("Unknown mode '$(rest[1])' for $cmd. Modes: $(join(sort(collect(keys(modes))), ", "))")
    end
    if cmd == "reproduce"
        mode == "list" && return list_presets()
        if any(a -> startswith(a, "preset="), rest)
            return run_reproduce(config_from_args(rest); plots = mode == "all")
        end
        return reproduce_all(filter(a -> occursin('=', a) && !endswith(a, ".toml"), rest))
    end
    f = modes[mode][1]
    f === list_models && return list_models()
    return f(config_from_args(rest))
end
