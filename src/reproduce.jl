# reproduce.jl
# Named parameter sets (presets) and automatic checks against published
# results, in particular the figures of the thesis (`make reproduce`).
#
# Presets live in params/presets.toml, one table per preset (see
# docs/reproducing.md for every key):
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
function resolve_preset(name, all_ = presets(); depth = 0)
    haskey(all_, name) || error("Unknown preset '$name'. Known: $(join(sort(collect(keys(all_))), ", "))")
    depth > 10 && error("same_as chain too deep at '$name'")
    pr = deepcopy(all_[name])
    if haskey(pr, "same_as")
        parent = resolve_preset(pr["same_as"], all_; depth = depth + 1)
        # human notes and checks belong to each preset, not inherited
        for k in ("expect", "check", "unconfirmed", "runs", "figure", "description", "command")
            haskey(pr, k) || delete!(parent, k)
        end
        # a tie belongs to the parent's param1: drop it if the child varies something else
        if get(get(pr, "vary", Dict()), "param1", nothing) ∉ (nothing, get(get(parent, "vary", Dict()), "param1", nothing))
            delete!(parent, "tie")
        end
        pr = _deepmerge(parent, pr)
    end
    pr["name"] = name
    return pr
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
    pr = resolve_preset(name)
    cfg = TOML.parsefile(joinpath(PROJECT_ROOT, "params", get(pr, "base", "default.toml")))
    for (sec, tbl) in pr
        (tbl isa AbstractDict && !(sec in ("vary", "tie", "expect"))) || continue
        cfg[sec] = merge(get(cfg, sec, Dict{String,Any}()), tbl)
    end
    haskey(pr, "variant") && (cfg["model"]["variant"] = pr["variant"])
    haskey(pr, "vary") && merge!(cfg["explore"], pr["vary"])
    haskey(pr, "tie") && (cfg["explore"]["tie"] = pr["tie"])
    cfg["_source"] = joinpath(PROJECT_ROOT, "params", name * ".toml")
    cfg["_overrides"] = String[]
    cfg["_preset"] = pr
    apply_overrides!(cfg, overrides)
    return cfg
end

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
set(p::NamedTuple, l::TiedLens, v) =
    merge(p, NamedTuple{(l.main, first.(l.ties)...)}((v, (r * v for (_, r) in l.ties)...)))

"Lens for explore.param1 of `cfg`, tied to other parameters if the config has `explore.tie`."
function explore_lens(cfg)
    e = cfg["explore"]
    tie = get(e, "tie", nothing)
    isnothing(tie) && return param_lens(e["param1"])
    return TiedLens(Symbol(e["param1"]), [Symbol(k) => Float64(v) for (k, v) in tie])
end

# --------------------------------------------------------------------------
# Every bifurcation of the point model along a parameter, including those
# of a state that is already unstable (a second pair of eigenvalues
# crossing), which locate_events, tracking only the leading eigenvalue,
# does not report.

_n_unstable(u, p) = count(λ -> real(λ) > 0, eigvals(point_jacobian(u, p)))

"""
    mass_crossings(p, lens, prange; n = 400, steps = 50)

Every Hopf (complex pair) and real crossing of the imaginary axis by any
eigenvalue of any steady state, and every fold (change in the number of
steady states), as the parameter `lens` goes through `prange`. Returns
[`Event`](@ref)s sorted by parameter.
"""
function mass_crossings(p, lens, prange; n = 400, steps = 50)
    vals = range(prange[1], prange[2], length = n)
    data = [[(u, _n_unstable(u, set(p, lens, v))) for u in find_equilibria(set(p, lens, v))] for v in vals]
    events = Event[]
    for i in 1:n-1
        length(data[i]) != length(data[i+1]) &&
            push!(events, _bisect_count(MASS, p, lens, vals[i], vals[i+1]; steps))
        isempty(data[i+1]) && continue
        for (u, c) in data[i]
            j = argmin([_state_distance(u, w) for (w, _) in data[i+1]])
            w, c2 = data[i+1][j]
            _state_distance(u, w) > 0.2 * (1 + sum(abs, u[1:4])) && continue
            c == c2 && continue
            a, b, ref = vals[i], vals[i+1], u
            for _ in 1:steps
                m = (a + b) / 2
                um = _nearest_state(MASS, p, lens, m, ref)
                isnothing(um) && break
                if _n_unstable(um, set(p, lens, m)) == c
                    a, ref = m, um
                else
                    b = m
                end
            end
            pm = set(p, lens, (a + b) / 2)
            λ = eigvals(point_jacobian(ref, pm))
            λc = λ[argmin(abs.(real.(λ)))]
            push!(events, Event(_is_complex(λc) ? :hopf : :real, (a + b) / 2, abs(imag(λc)), 0.0, ref[1]))
        end
    end
    sort!(events, by = e -> e.param)
    out = Event[]
    for e in events
        any(f -> f.type == e.type && abs(f.param - e.param) < 1e-6 * (1 + abs(e.param)), out) || push!(out, e)
    end
    return out
end

"""
    field_crossings(p, f, lens, prange; n = 120, steps = 40)

Field-level counterpart of [`mass_crossings`](@ref): every parameter value
where an unstable band of a given mode type (hopf, turing, turing_hopf, …)
appears or disappears in the dispersion relation of any homogeneous steady
state, even if the state is already unstable to another mode (e.g. a
Turing–Hopf band appearing beyond a bulk Hopf). Returns [`Event`](@ref)s.
"""
function field_crossings(p, f, lens, prange; n = 120, steps = 40)
    bands(u, q) = unstable_modes(f.ks, dispersion(u, q, f))
    has(u, q, t) = any(b -> b.type == t, bands(u, q))
    vals = range(prange[1], prange[2], length = n)
    data = map(vals) do v
        q = set(p, lens, v)
        [(u, Set(b.type for b in bands(u, q))) for u in field_steady_states(q, f)]
    end
    lvl = field_level(f)
    events = Event[]
    for i in 1:n-1
        length(data[i]) != length(data[i+1]) && push!(events, _bisect_count(lvl, p, lens, vals[i], vals[i+1]; steps))
        isempty(data[i+1]) && continue
        for (u, ts) in data[i]
            j = argmin([_state_distance(u, w) for (w, _) in data[i+1]])
            w, ts2 = data[i+1][j]
            _state_distance(u, w) > 0.2 * (1 + sum(abs, u[1:4])) && continue
            for t in symdiff(ts, ts2)
                t == :short_wave && continue
                a, b, ref = vals[i], vals[i+1], u
                ina = t in ts
                for _ in 1:steps
                    m = (a + b) / 2
                    um = _nearest_state(lvl, p, lens, m, ref)
                    isnothing(um) && break
                    if has(um, set(p, lens, m), t) == ina
                        a, ref = m, um
                    else
                        b = m
                    end
                end
                # describe the band on its unstable side
                side = ina ? a : b
                q = set(p, lens, side)
                us = _nearest_state(lvl, p, lens, side, ref)
                bs = filter(x -> x.type == t, bands(us, q))
                bnd = isempty(bs) ? nothing : bs[argmin([x.growth for x in bs])]
                push!(events, Event(t, (a + b) / 2, isnothing(bnd) ? NaN : bnd.ω, isnothing(bnd) ? NaN : bnd.k, ref[1]))
            end
        end
    end
    sort!(events, by = e -> e.param)
    return events
end

# --------------------------------------------------------------------------
# Checks

_fmt(x) = isnan(x) ? "–" : @sprintf("%.4g", x)

# Config for one expectation's `set = ["key=value", …]` changes.
_with_set(cfg, ex) = (c = deepcopy(cfg); apply_overrides!(c, String.(get(ex, "set", String[]))); c)

"""
    check_expectation(cfg, ex, level)

Check one `[[check]]` entry of a preset. Kinds:

- `"event"`: a bifurcation of `type` (hopf, fold, real, turing,
  turing_hopf) along `explore.param1` (with its `tie`), or along `param`,
  within `range` (default `explore.range1`), at `at ± tol`; optional
  `k`/`k_tol`, `omega`/`omega_tol`, grid size `n`
- `"state"`: the steady state (number `which`, default 1) after `set`
  changes is `stable = true/false`, with leading mode `type`, `k`, `omega`
- `"n_states"`: after `set`, there are `n` steady states

Returns `(pass::Bool, what::String, found::String)`.
"""
function check_expectation(cfg, ex, level)
    c = _with_set(cfg, ex)
    p = model_params(c)
    f = level == "field" ? field_params(c) : nothing
    kind = get(ex, "kind", "event")
    setdesc = isempty(get(ex, "set", [])) ? "" : " [" * join(ex["set"], ", ") * "]"
    okk(x, key) = !haskey(ex, key) || abs(x - ex[key]) <= get(ex, key * "_tol", 0.1 * (1 + abs(ex[key])))
    if kind == "event"
        e = c["explore"]
        s1 = get(ex, "param", e["param1"])
        r = Tuple(Float64.(get(ex, "range", e["range1"])))
        nn = Int(get(ex, "n", level == "field" ? 100 : 400))
        lens = haskey(ex, "param") ? param_lens(s1) : explore_lens(c)
        evs = level == "field" ? field_crossings(p, f, lens, r; n = nn) : mass_crossings(p, lens, r; n = nn)
        typ = Symbol(ex["type"])
        same = filter(x -> x.type == typ, evs)
        what = "$(ex["type"]) at $s1 ≈ $(ex["at"]) ± $(ex["tol"])" * (haskey(e, "tie") && !haskey(ex, "param") ? " (tied: " * join(["$k = $(v)×$s1" for (k, v) in e["tie"]], ", ") * ")" : "") *
               (haskey(ex, "k") ? ", k ≈ $(ex["k"])" : "") * (haskey(ex, "omega") ? ", ω ≈ $(ex["omega"])" : "") * setdesc
        isempty(same) && return (false, what, "no $(ex["type"]) in $r (found: " *
                                 join(["$(x.type)@$(_fmt(x.param))" for x in evs], ", ") * ")")
        best = same[argmin([abs(x.param - ex["at"]) for x in same])]
        found = "$s1 = $(_fmt(best.param))" * (level == "field" ? ", k = $(_fmt(best.k))" : "") * ", ω = $(_fmt(best.ω))"
        pass = abs(best.param - ex["at"]) <= ex["tol"] && okk(best.k, "k") && okk(best.ω, "omega")
        return (pass, what, found)
    elseif kind == "state"
        states = isnothing(f) ? find_equilibria(p) : field_steady_states(p, f)
        i = Int(get(ex, "which", 1))
        what = "state $i " * (get(ex, "stable", false) ? "stable" : "unstable") *
               (haskey(ex, "type") ? " ($(ex["type"]))" : "") * (haskey(ex, "k") ? ", k ≈ $(ex["k"])" : "") *
               (haskey(ex, "omega") ? ", ω ≈ $(ex["omega"])" : "") * setdesc
        length(states) >= i || return (false, what, "only $(length(states)) steady state(s)")
        pr = isnothing(f) ? mass_probe(states[i], p) : field_probe(states[i], p, f)
        found = "growth = $(_fmt(pr.growth)), $(pr.type), k = $(_fmt(pr.k)), ω = $(_fmt(pr.ω))"
        pass = (pr.growth < 0) == get(ex, "stable", false) &&
               (!haskey(ex, "type") || pr.type == Symbol(ex["type"])) && okk(pr.k, "k") && okk(pr.ω, "omega")
        return (pass, what, found)
    elseif kind == "n_states"
        states = isnothing(f) ? find_equilibria(p) : field_steady_states(p, f)
        return (length(states) == ex["n"], "$(ex["n"]) steady state(s)$setdesc", "$(length(states))")
    end
    error("Unknown expectation kind '$kind'")
end

"""
    run_reproduce(cfg; plots = true)

Reproduce one preset: check every `[[expect]]` entry against the model and
print PASS/FAIL with what was found, then (if `plots`) run the preset's
`run` commands to redraw the figure. Saves check.txt in
results/<preset>/reproduce/. Returns `(name, n_pass, n_total)`.
"""
function run_reproduce(cfg; plots = true)
    pr = get(cfg, "_preset", nothing)
    isnothing(pr) && error("make reproduce needs PRESET=name (or no PRESET for all); `make reproduce MODE=list` lists them")
    name = pr["name"]
    level = get(pr, "level", get(pr, "command", "") in ("field", "simfield") ? "field" : "mass")
    dir = results_dir(cfg, "reproduce")
    lines = String[]
    say(s) = (println(s); push!(lines, s))
    say("\n=== $name: $(get(pr, "figure", ""))")
    haskey(pr, "description") && say("    " * pr["description"])
    ex_notes = get(pr, "expect", Dict{String,Any}())
    haskey(ex_notes, "thesis") && say("    thesis: " * ex_notes["thesis"])
    for u in get(pr, "unconfirmed", String[])
        say("    unconfirmed: " * u)
    end
    np = 0
    nknown = 0
    exs = get(pr, "check", Any[])
    for ex in exs
        pass, what, found = try
            check_expectation(cfg, ex, get(ex, "level", level))
        catch err
            (false, string(get(ex, "kind", "event"), " ", get(ex, "type", "")), "error: " * sprint(showerror, err))
        end
        known = !pass && get(ex, "known_thesis_issue", false)
        np += pass
        nknown += known
        say(@sprintf("  %s  thesis: %s\n        model:  %s%s", pass ? "PASS" : known ? "KNOWN" : "FAIL", what, found,
                     haskey(ex, "note") ? "\n        note:   " * ex["note"] : ""))
    end
    isempty(exs) && say("  (no numeric checks: compare the plots with the figure)")
    say("  $np / $(length(exs)) checks pass" * (nknown > 0 ? " ($nknown known thesis issue$(nknown > 1 ? "s" : ""): the model's value is taken as correct)" : ""))
    open(io -> foreach(l -> println(io, l), lines), joinpath(dir, "check.txt"), "w")
    plots && redraw_preset(cfg)
    return (name, np + nknown, length(exs))
end

const _PRESET_COMMANDS = Dict("check" => ("analyse", "check"), "bif" => ("analyse", "bif"),
                              "field" => ("analyse", "field"), "sim" => ("sim", "mass"),
                              "simfield" => ("sim", "field"), "potassium" => ("analyse", "potassium"))

"""
    redraw_preset(cfg)

Run the preset's `command` (check, bif, field, sim, simfield) to redraw its
figure; with `runs = [...]`, once per run (a number sets param1, a table
sets those parameters).
"""
function redraw_preset(cfg)
    pr = cfg["_preset"]
    cmd = get(pr, "command", "")
    haskey(_PRESET_COMMANDS, cmd) || return nothing
    c1, mode = _PRESET_COMMANDS[cmd]
    f = COMMANDS[c1][2][mode][1]
    runs = get(pr, "runs", Any[nothing])
    for r in runs
        c = deepcopy(cfg)
        ovs = r isa Number ? ["$(c["explore"]["param1"])=$(r)"] :
              r isa AbstractDict ? [(Symbol(k) in MODEL_KEYS ? "" : "potassium.") * "$k=$v" for (k, v) in r] : String[]
        apply_overrides!(c, ovs)
        println("\n--- $(pr["name"]): make $c1 MODE=$mode ", join(ovs, " "))
        try
            f(c)
        catch err
            @warn "'$cmd' failed for $(pr["name"])" exception = err
        end
    end
end

"Print every preset with its figure and description."
function list_presets(io = stdout)
    for k in sort(collect(keys(presets())))
        v = resolve_preset(k)
        println(io, rpad(k, 24), get(v, "description", ""))
        println(io, " "^24, get(v, "figure", ""), "   [", get(v, "command", ""), "]")
    end
end

"""
    reproduce_all(overrides; plots = false)

Run the checks of every preset (`make reproduce` without PRESET) and save
results/reproduce_summary.txt.
"""
function reproduce_all(overrides = String[]; plots = false)
    rows = [run_reproduce(load_preset(n; overrides); plots) for n in sort(collect(keys(presets())))]
    path = joinpath(PROJECT_ROOT, "results", "reproduce_summary.txt")
    mkpath(dirname(path))
    open(path, "w") do io
        for out in (io, stdout)
            println(out, "\nReproduction summary")
            for (n, a, b) in rows
                println(out, "  ", rpad(n, 26), b == 0 ? "no numeric checks (compare plots)" : a == b ? "all $b pass" : "$a / $b pass")
            end
        end
    end
    return rows
end
