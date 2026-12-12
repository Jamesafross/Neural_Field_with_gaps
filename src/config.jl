# config.jl
# Read the shared parameter file (params/*.toml), apply command-line
# overrides, and decide where results go.

const PROJECT_ROOT = dirname(@__DIR__)

const MODEL_KEYS = (:tauE, :tauI, :DeltaE, :DeltaI, :etaE, :etaI, :kappavE, :kappavI, :kappavEI,
                    :kappaEE, :kappaEI, :kappaIE, :kappaII,
                    :alphaEE, :alphaEI, :alphaIE, :alphaII,
                    :VsynEE, :VsynEI, :VsynIE, :VsynII)

# Parameters that may be left out of the TOML file, with their defaults.
# (Reversal potentials are only used with conductance-based synapses;
# kappavEI, the E–I gap strength, only by the "gap-all" models.)
const MODEL_DEFAULTS = Dict("VsynEE" => 0.0, "VsynEI" => 0.0, "VsynIE" => 0.0, "VsynII" => 0.0,
                            "kappavEI" => 0.0)

"""
    load_config(path; overrides = String[])

Parse a TOML parameter file and apply overrides of the form `key=value`
(a [model] key) or `section.key=value`. Values use TOML syntax, e.g.
`etaI=-14.5`, `explore.range1=[-20.0,0.0]`, `explore.param2=kappaIE`,
`variant=gap-all-potassium` (the named model, see models.jl).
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
    model_params(cfg)

Model parameters as a NamedTuple:
- every name in `MODEL_KEYS` from `[model]`, as a Float64 (missing reversal
  potentials and kappavEI default to 0). Gap strengths that the model
  variant leaves out are set to 0, so one params file serves every variant.
- all K⁺ parameters from the optional `[potassium]` section (defaults
  otherwise): `K_KEYS` (analytical model) and `POTASSIUM_KEYS` (thesis model)
- `conductance::Bool` from `synapses = "current" | "conductance"`
- `variant` (name), `gaps` (:none, :ii, :all), `ecs` (:none, :k, :thesis)
  and `potassium::Bool` (ecs ≠ :none), from `[model] variant` (models.jl)

Errors on a missing required parameter or an unknown variant. An
[explore]/[sweep] parameter that the variant does not have (e.g. kappavI
with "nogap") is replaced in `cfg` by another one, with a note.
"""
function model_params(cfg)
    m = cfg["model"]
    val(k) = haskey(m, String(k)) ? Float64(m[String(k)]) :
             haskey(MODEL_DEFAULTS, String(k)) ? MODEL_DEFAULTS[String(k)] :
             error("Parameter '$k' missing from [model]")
    syn = get(m, "synapses", "current")
    syn in ("current", "conductance") || error("synapses must be \"current\" or \"conductance\", got \"$syn\"")
    name = model_name(cfg)
    spec = model_spec(name)
    gaps = GAP_LAYOUTS[spec.gaps]
    nums = NamedTuple{MODEL_KEYS}(Tuple(k in (:kappavE, :kappavI, :kappavEI) && !(k in gaps) ? 0.0 : val(k)
                                        for k in MODEL_KEYS))
    k = get(cfg, "potassium", Dict{String,Any}())
    kval(s) = Float64(get(k, String(s), POTASSIUM_DEFAULTS[String(s)]))
    knums = NamedTuple{POTASSIUM_KEYS}(Tuple(kval(s) for s in POTASSIUM_KEYS))
    aval(s) = Float64(get(k, String(s), K_DEFAULTS[String(s)]))
    anums = NamedTuple{K_KEYS}(Tuple(aval(s) for s in K_KEYS))
    p = merge(nums, knums, anums, (conductance = syn == "conductance", variant = name,
                                   gaps = spec.gaps, ecs = spec.ecs, potassium = spec.ecs !== :none))
    _check_free(p, cfg)
    return p
end

# [explore] param1/param2 and [sweep] param3 must be parameters of the variant
# (e.g. kappavI does not exist in "nogap"). If one is not, replace it in `cfg`
# by a drive or coupling parameter and say so, so that one params file works
# with every MODEL=...
function _check_free(p, cfg)
    free = free_params(p)
    for (sec, key) in (("explore", "param1"), ("explore", "param2"), ("sweep", "param3"))
        haskey(cfg, sec) || continue
        nm = get(cfg[sec], key, nothing)
        (isnothing(nm) || Symbol(nm) in free) && continue
        used = [get(get(cfg, s, Dict{String,Any}()), k, "") for (s, k) in
                (("explore", "param1"), ("explore", "param2"), ("sweep", "param3"))]
        alt = first(x for x in ("etaE", "etaI", "kappaEE", "kappaIE", "tauE") if !(x in used) && Symbol(x) in free)
        println("Note: [$sec] $key = \"$nm\" is not a parameter of model \"$(p.variant)\"; using \"$alt\" ",
                "(set it with SET=\"$sec.$key=...\"). Parameters: $(join(free, ", "))")
        cfg[sec][key] = alt
        rk = key == "param1" ? "range1" : key == "param2" ? "range2" : nothing
        if !isnothing(rk)
            v = getproperty(p, Symbol(alt))
            cfg[sec][rk] = [v - max(abs(v), 1.0), v + max(abs(v), 1.0)]
        end
    end
end

"True for a parameter of the model NamedTuple: a [model] or [potassium] parameter."
is_model_param(name) = Symbol(name) in MODEL_KEYS || Symbol(name) in POTASSIUM_KEYS ||
                       Symbol(name) in K_KEYS

"""
    param_lens(name)

Optic (lens) that BifurcationKit uses to vary the model parameter called
`name`, e.g. `param_lens("etaI")` or `param_lens("gammaK")` ([potassium]).
"""
function param_lens(name::AbstractString)
    is_model_param(name) || error("Unknown model parameter '$name'")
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
