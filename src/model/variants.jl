# variants.jl
# Named model variants: a gap-junction layout × an extracellular K⁺ model.
#
#   name                        gaps                       K⁺
#   nogap                       none                       –
#   gap-ii                      I–I (κv_I)                 –
#   gap-all                     E–E, I–I, E–I (κv_EI = κv_IE)   –
#   nogap-potassium             none                       analytical ("k")
#   gap-ii-potassium            I–I                        analytical
#   gap-all-potassium           all                        analytical
#   gap-ii-potassium-thesis     I–I                        thesis Ch 6 sigmoids
#
# Chosen by `variant = "..."` in the [model] section of params/*.toml (or
# MODEL=... on make). Synapse type (`[model] synapses`) is independent of the name.
# The K⁺ equations are in potassium.jl.

"Gap layouts: which of κv_E, κv_I, κv_EI may be non-zero."
const GAP_LAYOUTS = Dict(:none => (), :ii => (:kappavI,), :all => (:kappavE, :kappavI, :kappavEI))

"""
    MODELS

Registry of named models: name => (gaps, extracellular, description).
`gaps` ∈ (:none, :ii, :all); `extracellular` ∈ (:none, :k, :thesis).
"""
const MODELS = Dict(
    "nogap"                   => (gaps = :none, ecs = :none,   doc = "no gap junctions"),
    "gap-ii"                  => (gaps = :ii,   ecs = :none,   doc = "I–I gap junctions"),
    "gap-all"                 => (gaps = :all,  ecs = :none,   doc = "E–E, I–I and E–I gap junctions (κv_EI = κv_IE)"),
    "nogap-potassium"         => (gaps = :none, ecs = :k,      doc = "no gaps, analytical extracellular K⁺"),
    "gap-ii-potassium"        => (gaps = :ii,   ecs = :k,      doc = "I–I gaps, analytical extracellular K⁺"),
    "gap-all-potassium"       => (gaps = :all,  ecs = :k,      doc = "all gaps, analytical extracellular K⁺"),
    "gap-ii-potassium-thesis" => (gaps = :ii,   ecs = :thesis, doc = "I–I gaps, thesis Ch 6 sigmoidal K⁺ (4 slow states)"),
)

const DEFAULT_MODEL = "gap-ii"

"""
    model_name(cfg)

Name of the model variant in `cfg` (`[model] variant = "..."`). Files
without it: "gap-ii-potassium-thesis" if `[potassium] enabled = true`,
else "gap-ii".
"""
function model_name(cfg)
    v = get(cfg["model"], "variant", nothing)
    isnothing(v) || return String(v)
    k = get(cfg, "potassium", Dict{String,Any}())
    return Bool(get(k, "enabled", false)) ? "gap-ii-potassium-thesis" : DEFAULT_MODEL
end

"""
    model_spec(name)

`(gaps, ecs, doc)` of a registered model; errors listing the known names.
"""
function model_spec(name)
    haskey(MODELS, name) ||
        error("Unknown model '$name'. Known: $(join(sort(collect(keys(MODELS))), ", "))")
    return MODELS[name]
end

"Number of extra (extracellular) states for `ecs`: 0, 1 (:k) or 4 (:thesis)."
n_extra(ecs) = ecs === :k ? 1 : ecs === :thesis ? 4 : 0

"Total state length of the point model for parameters `p`."
n_states(p) = 12 + n_extra(p.ecs)

"""
    free_params(p)

Model parameters that can be varied for model `p`: every [model] parameter
except gap strengths that the layout fixes at 0 (and, for the thesis K⁺
model, η_E, η_I, κv_I, which are states there), plus the K⁺ parameters of
the active K⁺ model.
"""
function free_params(p)
    gaps = GAP_LAYOUTS[p.gaps]
    keys_ = [k for k in MODEL_KEYS
             if !(k in (:kappavE, :kappavI, :kappavEI)) || k in gaps]
    p.ecs === :thesis && filter!(k -> !(k in (:etaE, :etaI, :kappavI)), keys_)
    p.ecs === :k && append!(keys_, K_KEYS)
    p.ecs === :thesis && append!(keys_, POTASSIUM_KEYS)
    return keys_
end
