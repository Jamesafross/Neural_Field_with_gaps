# parameters.jl
# The model's parameter names and defaults, and the parameter NamedTuple
# built from the [model] and [potassium] sections of a config.

"Parameters of the [model] section, in the order of the parameter NamedTuple."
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
    model_params(cfg)

Model parameters as a NamedTuple:
- every name in `MODEL_KEYS` from `[model]`, as a Float64 (missing reversal
  potentials and kappavEI default to 0). Gap strengths that the model
  variant leaves out are set to 0, so one params file serves every variant.
- all K⁺ parameters from the optional `[potassium]` section (defaults
  otherwise): `K_KEYS` (analytical model) and `POTASSIUM_KEYS` (thesis model)
- `conductance::Bool` from `synapses = "current" | "conductance"`
- `variant` (name), `gaps` (:none, :ii, :all), `ecs` (:none, :k, :thesis)
  and `potassium::Bool` (ecs ≠ :none), from `[model] variant` (variants.jl)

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
    _replace_params_missing_from_variant!(p, cfg)
    return p
end

# [explore] param1/param2 and [sweep] param3 must be parameters of the variant
# (e.g. kappavI does not exist in "nogap"). If one is not, replace it in `cfg`
# by a drive or coupling parameter and say so, so that one params file works
# with every MODEL=...
function _replace_params_missing_from_variant!(p, cfg)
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
