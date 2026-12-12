# config.jl
# Read the shared parameter file (params/*.toml), apply command-line
# overrides, and decide where results go.

const PROJECT_ROOT = dirname(@__DIR__)

const MODEL_KEYS = (:tauE, :tauI, :DeltaE, :DeltaI, :etaE, :etaI, :kappavE, :kappavI,
                    :kappaEE, :kappaEI, :kappaIE, :kappaII,
                    :alphaEE, :alphaEI, :alphaIE, :alphaII,
                    :VsynEE, :VsynEI, :VsynIE, :VsynII)

# Parameters that may be left out of the TOML file, with their defaults.
# (Reversal potentials are only used with conductance-based synapses.)
const MODEL_DEFAULTS = Dict("VsynEE" => 0.0, "VsynEI" => 0.0, "VsynIE" => 0.0, "VsynII" => 0.0)

"""
    load_config(path; overrides = String[])

Parse a TOML parameter file and apply overrides of the form `key=value`
(a [model] key) or `section.key=value`. Values use TOML syntax, e.g.
`etaI=-14.5`, `explore.range1=[-20.0,0.0]`, `explore.param2=kappaIE`.
"""
function load_config(path; overrides = String[])
    cfg = TOML.parsefile(path)
    cfg["_source"] = abspath(path)
    cfg["_overrides"] = collect(String, overrides)
    for ov in overrides
        occursin('=', ov) || error("Override '$ov' should look like key=value")
        key, val = strip.(split(ov, '=', limit = 2))
        section, name = occursin('.', key) ? split(key, '.', limit = 2) : ("model", key)
        haskey(cfg, section) || error("Unknown section '$section' in override '$ov'")
        if section == "model" && !(Symbol(name) in MODEL_KEYS) && name != "synapses"
            error("Unknown model parameter '$name'. Known: $(join(MODEL_KEYS, ", "))")
        end
        # TOML syntax if it parses (numbers, booleans, lists), else a plain string
        cfg[section][name] = try
            TOML.parse("v = $val")["v"]
        catch
            String(val)
        end
    end
    return cfg
end

"""
    model_params(cfg)

Model parameters from the `[model]` section as a NamedTuple: every name in
`MODEL_KEYS` as a Float64, plus `conductance::Bool` from
`synapses = "current" | "conductance"` (default "current"). Missing reversal
potentials default to 0. Errors on a missing required parameter.
"""
function model_params(cfg)
    m = cfg["model"]
    val(k) = haskey(m, String(k)) ? Float64(m[String(k)]) :
             haskey(MODEL_DEFAULTS, String(k)) ? MODEL_DEFAULTS[String(k)] :
             error("Parameter '$k' missing from [model]")
    syn = get(m, "synapses", "current")
    syn in ("current", "conductance") || error("synapses must be \"current\" or \"conductance\", got \"$syn\"")
    nums = NamedTuple{MODEL_KEYS}(Tuple(val(k) for k in MODEL_KEYS))
    return merge(nums, (conductance = syn == "conductance",))
end

"""
    param_lens(name)

Optic (lens) that BifurcationKit uses to vary the model parameter called
`name`, e.g. `param_lens("etaI")`.
"""
function param_lens(name::AbstractString)
    Symbol(name) in MODEL_KEYS || error("Unknown model parameter '$name'")
    return PropertyLens{Symbol(name)}()
end

"""
    results_dir(cfg, kind)

results/<parameter file name>[__<overrides>]/<kind>/ in the repository root.
Also writes params_used.toml there, so every result folder records exactly
the parameters that produced it (and can be passed back in as PARAMS).
"""
function results_dir(cfg, kind)
    base = splitext(basename(cfg["_source"]))[1]
    ovs = cfg["_overrides"]
    tag = isempty(ovs) ? base : base * "__" * replace(join(ovs, "_"), r"[^A-Za-z0-9_.=+-]" => "")
    dir = joinpath(PROJECT_ROOT, "results", tag, kind)
    mkpath(dir)
    open(joinpath(dir, "params_used.toml"), "w") do io
        TOML.print(io, filter(kv -> !startswith(kv.first, "_"), cfg))
    end
    return dir
end
