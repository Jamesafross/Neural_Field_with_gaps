# tied_lens.jl
# Model-agnostic: a parameter "lens" that moves several parameters together.

"""
    TiedLens

Varies one parameter and moves others with it by fixed ratios
(`[tie]` in a preset: e.g. all gap strengths together, or κ_EE with
κ_EI = 0.98 κ_EE). Used by the reproduction checks.
"""
struct TiedLens
    main::Symbol
    ties::Vector{Pair{Symbol,Float64}}
end
set(p::NamedTuple, lens::TiedLens, v) =
    merge(p, NamedTuple{(lens.main, first.(lens.ties)...)}((v, (ratio * v for (_, ratio) in lens.ties)...)))
