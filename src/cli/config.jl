# config.jl
# Read the shared parameter file (params/*.toml), apply command-line
# overrides, and decide where results go. The model's own parameter names
# and the parameter NamedTuple are in model/parameters.jl.

"Repository root (results/ and params/ are found from here)."
const PROJECT_ROOT = dirname(dirname(@__DIR__))

"""
    load_config(path; overrides = String[])

Parse a TOML parameter file and apply overrides of the form `key=value`
(a [model] key) or `section.key=value`. Values use TOML syntax, e.g.
`etaI=-14.5`, `explore.range1=[-20.0,0.0]`, `explore.param2=kappaIE`,
`variant=gap-all-potassium` (the named model, see model/variants.jl).
"""
function load_config(path; overrides = String[])
    cfg = TOML.parsefile(path)
    cfg["_source"] = abspath(path)
    cfg["_overrides"] = String[]
    return apply_overrides!(cfg, overrides)
end

"""
    apply_overrides!(cfg, overrides)

Apply `key=value` / `section.key=value` overrides to a config (see
[`load_config`](@ref)) and record them in `cfg["_overrides"]`.
"""
function apply_overrides!(cfg, overrides)
    append!(cfg["_overrides"], String.(overrides))
    for ov in overrides
        occursin('=', ov) || error("Override '$ov' should look like key=value")
        key, val = strip.(split(ov, '=', limit = 2))
        section, name = occursin('.', key) ? split(key, '.', limit = 2) : ("model", key)
        section == "potassium" && !haskey(cfg, section) && (cfg[section] = Dict{String,Any}())
        haskey(cfg, section) || error("Unknown section '$section' in override '$ov'")
        if section == "model" && !(Symbol(name) in MODEL_KEYS) && !(name in ("synapses", "variant"))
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
    results_dir(cfg, kind)

results/<parameter file name>[__<overrides>]/<kind>/ in the repository root.
Also writes params_used.toml there, so every result folder records exactly
the parameters that produced it (and can be passed back in as PARAMS).
"""
function results_dir(cfg, kind)
    base = splitext(basename(cfg["_source"]))[1]
    ovs = cfg["_overrides"]
    tag = isempty(ovs) ? base : base * "__" * replace(join(ovs, "_"), r"[^A-Za-z0-9_.=+,-]" => "")
    dir = joinpath(PROJECT_ROOT, "results", tag, kind)
    mkpath(dir)
    open(joinpath(dir, "params_used.toml"), "w") do io
        TOML.print(io, filter(kv -> !startswith(kv.first, "_"), cfg))
    end
    return _record_dir(dir)
end
