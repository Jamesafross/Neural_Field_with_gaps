# models.jl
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
#
# Analytical K⁺ model ("k"); K is extracellular K⁺ relative to rest:
#   τ_K dK/dt = -δ_K (K - 1) + γ_K (R_E + R_I)        [+ D_K ∇²K in the field]
#   η_A  → η_A + g_KA ln K           (Nernst: a shift of E_K enters as an η shift)
#   κv_X → κv_X exp(s_K (K - 1))     (every gap that is on; s_K signed:
#                                     < 0 K closes gaps, as Martinet 2017 / thesis;
#                                     > 0 K opens them, as acidified Cx36)
# η and κv follow K instantly, so K is the only extra state (index 13) and at
# a steady state K = 1 + γ_K (R_E + R_I) / δ_K explicitly.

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

"Parameters of the analytical K⁺ model (in the [potassium] section)."
const K_KEYS = (:tauK, :deltaK, :gammaK, :gKE, :gKI, :sK, :DK)

const K_DEFAULTS = Dict("tauK" => 1000.0, "deltaK" => 1.0, "gammaK" => 10.0,
                        "gKE" => 1.0, "gKI" => 1.0, "sK" => -1.0, "DK" => 1.0)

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
    effective_drive(u, p)

`(η_E, η_I, κv_E, κv_I, κv_EI)` felt by the neurons at state `u`: the
[model] values, modified by extracellular K⁺ if the model has it.
"""
@inline function effective_drive(u, p)
    if p.ecs === :k
        K = u[13]
        lK, f = log(K), exp(p.sK * (K - 1))
        return (p.etaE + p.gKE * lK, p.etaI + p.gKI * lK,
                p.kappavE * f, p.kappavI * f, p.kappavEI * f)
    elseif p.ecs === :thesis
        return (u[14], u[15], p.kappavE, u[16], p.kappavEI)
    end
    return (p.etaE, p.etaI, p.kappavE, p.kappavI, p.kappavEI)
end

"""
    k_rhs!(du, u, p)

`du[13]` for the analytical K⁺ model: τ_K K̇ = -δ_K (K - 1) + γ_K (R_E + R_I).
"""
function k_rhs!(du, u, p)
    du[13] = (-p.deltaK * (u[13] - 1) + p.gammaK * (u[1] + u[3])) / p.tauK
    return du
end

"""
    k_diffusion(p)

Coefficient d with K̇ ∋ d ∇²K in the field model (0 without K⁺).
"""
k_diffusion(p) = p.ecs === :k ? p.DK / p.tauK : p.ecs === :thesis ? p.A4 / p.betaK : 0.0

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
