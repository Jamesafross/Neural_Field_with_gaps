# presets.jl
# Named parameter sets (presets), e.g. one per thesis figure. The checks
# against the thesis that use them are in analysis/reproduce.jl.
#
# Presets live in params/presets.toml, one table per preset (see
# docs/src/reproducing.md for every key):
#
#   [thesis_fig4_5b]
#   figure = "Fig 4.5b (p. 77)"
#   description = "…"
#   variant = "gap-ii"
#   command = "bif"                   # check | bif | field | sim | simfield: redraws the figure
#   same_as = "thesis_fig4_5a"        # inherit another preset, then override
#   [thesis_fig4_5b.model]            # any section: values replacing the base file's
#   kappavI = 0.5
#   [thesis_fig4_5b.vary]             # becomes [explore] param1/range1/param2/range2
#   [thesis_fig4_5b.expect]           # what the thesis says (human-readable notes)
#   [[thesis_fig4_5b.check]]          # machine checks against the thesis numbers
#   kind = "event"                    # a bifurcation along param1
#   type = "hopf"
#   at = 3.0
#   tol = 0.5
#
# Every command accepts PRESET=name instead of PARAMS=file.

const PRESETS_FILE = joinpath(PROJECT_ROOT, "params", "presets.toml")

"All presets, as parsed from params/presets.toml."
presets() = isfile(PRESETS_FILE) ? TOML.parsefile(PRESETS_FILE) : Dict{String,Any}()

_deepmerge(a, b) = mergewith((x, y) -> x isa AbstractDict && y isa AbstractDict ? _deepmerge(x, y) : y, a, b)

"""
    resolve_preset(name)

Preset `name` with its `same_as` chain merged in (the preset's own values
win). Returns the merged Dict, with `"name"` set.
"""
function resolve_preset(name, all_presets = presets(); depth = 0)
    haskey(all_presets, name) || error("Unknown preset '$name'. Known: $(join(sort(collect(keys(all_presets))), ", "))")
    depth > 10 && error("same_as chain too deep at '$name'")
    preset = deepcopy(all_presets[name])
    if haskey(preset, "same_as")
        parent = resolve_preset(preset["same_as"], all_presets; depth = depth + 1)
        # human notes and checks belong to each preset, not inherited
        for k in ("expect", "check", "unconfirmed", "runs", "figure", "description", "command")
            haskey(preset, k) || delete!(parent, k)
        end
        # a tie belongs to the parent's param1: drop it if the child varies something else
        if get(get(preset, "vary", Dict()), "param1", nothing) ∉ (nothing, get(get(parent, "vary", Dict()), "param1", nothing))
            delete!(parent, "tie")
        end
        preset = _deepmerge(parent, preset)
    end
    preset["name"] = name
    return preset
end

"""
    load_preset(name; overrides = String[])

Config for preset `name`: its `base` parameter file (default
params/default.toml), then the preset's `variant`, `[model]`, `[field]`,
`[potassium]` (and any other section), `[vary]` as `[explore]` param1/2 and
ranges, `[tie]`, then `overrides` (as in [`load_config`](@ref)).
Results go to results/<name>/….
"""
function load_preset(name; overrides = String[])
    preset = resolve_preset(name)
    cfg = TOML.parsefile(joinpath(PROJECT_ROOT, "params", get(preset, "base", "default.toml")))
    for (sec, tbl) in preset
        (tbl isa AbstractDict && !(sec in ("vary", "tie", "expect"))) || continue
        cfg[sec] = merge(get(cfg, sec, Dict{String,Any}()), tbl)
    end
    haskey(preset, "variant") && (cfg["model"]["variant"] = preset["variant"])
    haskey(preset, "vary") && merge!(cfg["explore"], preset["vary"])
    haskey(preset, "tie") && (cfg["explore"]["tie"] = preset["tie"])
    cfg["_source"] = joinpath(PROJECT_ROOT, "params", name * ".toml")
    cfg["_overrides"] = String[]
    cfg["_preset"] = preset
    apply_overrides!(cfg, overrides)
    return cfg
end

"Lens for explore.param1 of `cfg`, tied to other parameters if the config has `explore.tie`."
function explore_lens(cfg)
    e = cfg["explore"]
    tie = get(e, "tie", nothing)
    isnothing(tie) && return param_lens(e["param1"])
    return TiedLens(Symbol(e["param1"]), [Symbol(k) => Float64(v) for (k, v) in tie])
end
