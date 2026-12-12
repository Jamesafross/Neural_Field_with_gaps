# reproduce.jl
# Automatic checks of the model against published results, in particular
# the figures of the thesis (`make reproduce`). The presets they use are
# loaded by cli/presets.jl; params/presets.toml holds them and
# docs/src/reproducing.md lists every key.

# --------------------------------------------------------------------------
# Checks

_fmt(x) = isnan(x) ? "–" : @sprintf("%.4g", x)

# Config for one check's `set = ["key=value", …]` changes.
_with_set(cfg, check) = (c = deepcopy(cfg); apply_overrides!(c, String.(get(check, "set", String[]))); c)

"""
    check_expectation(cfg, check, level)

Check one `[[check]]` entry of a preset (`check`, a Dict) at `level`
("mass" or "field"). Kinds:

- `"event"`: a bifurcation of `type` (hopf, fold, real, turing,
  turing_hopf) along `explore.param1` (with its `tie`), or along `param`,
  within `range` (default `explore.range1`), at `at ± tol`; optional
  `k`/`k_tol`, `omega`/`omega_tol`, grid size `n`
- `"state"`: the steady state (number `which`, default 1) after `set`
  changes is `stable = true/false`, with leading mode `type`, `k`, `omega`
- `"n_states"`: after `set`, there are `n` steady states

Returns `(pass::Bool, expected::String, found::String)`.
"""
function check_expectation(cfg, check, level)
    cfg_set = _with_set(cfg, check)
    p = model_params(cfg_set)
    field = level == "field" ? field_params(cfg_set) : nothing
    kind = get(check, "kind", "event")
    set_note = isempty(get(check, "set", [])) ? "" : " [" * join(check["set"], ", ") * "]"
    # optional k / omega targets, with tolerance `<key>_tol` (default 10%)
    within_tol(x, key) = !haskey(check, key) ||
                         abs(x - check[key]) <= get(check, key * "_tol", 0.1 * (1 + abs(check[key])))
    target_note = (haskey(check, "k") ? ", k ≈ $(check["k"])" : "") *
                  (haskey(check, "omega") ? ", ω ≈ $(check["omega"])" : "")
    if kind == "event"
        explore = cfg_set["explore"]
        param = get(check, "param", explore["param1"])
        prange = Tuple(Float64.(get(check, "range", explore["range1"])))
        n_grid = Int(get(check, "n", level == "field" ? 100 : 400))
        tied = haskey(explore, "tie") && !haskey(check, "param")
        lens = tied ? explore_lens(cfg_set) : param_lens(param)
        events = isnothing(field) ? mass_crossings(p, lens, prange; n = n_grid) :
                                    field_crossings(p, field, lens, prange; n = n_grid)
        candidates = filter(e -> e.type == Symbol(check["type"]), events)
        tie_note = tied ? " (tied: " * join(["$k = $(v)×$param" for (k, v) in explore["tie"]], ", ") * ")" : ""
        expected = "$(check["type"]) at $param ≈ $(check["at"]) ± $(check["tol"])$tie_note$target_note$set_note"
        isempty(candidates) && return (false, expected, "no $(check["type"]) in $prange (found: " *
                                       join(["$(e.type)@$(_fmt(e.param))" for e in events], ", ") * ")")
        best = candidates[argmin([abs(e.param - check["at"]) for e in candidates])]
        found = "$param = $(_fmt(best.param))" * (isnothing(field) ? "" : ", k = $(_fmt(best.k))") * ", ω = $(_fmt(best.ω))"
        pass = abs(best.param - check["at"]) <= check["tol"] && within_tol(best.k, "k") && within_tol(best.ω, "omega")
        return (pass, expected, found)
    end
    states = isnothing(field) ? find_equilibria(p) : field_steady_states(p, field)
    if kind == "state"
        which = Int(get(check, "which", 1))
        want_stable = get(check, "stable", false)
        expected = "state $which " * (want_stable ? "stable" : "unstable") *
                   (haskey(check, "type") ? " ($(check["type"]))" : "") * target_note * set_note
        length(states) >= which || return (false, expected, "only $(length(states)) steady state(s)")
        probe = isnothing(field) ? mass_probe(states[which], p) : field_probe(states[which], p, field)
        found = "growth = $(_fmt(probe.growth)), $(probe.type), k = $(_fmt(probe.k)), ω = $(_fmt(probe.ω))"
        pass = (probe.growth < 0) == want_stable &&
               (!haskey(check, "type") || probe.type == Symbol(check["type"])) &&
               within_tol(probe.k, "k") && within_tol(probe.ω, "omega")
        return (pass, expected, found)
    elseif kind == "n_states"
        return (length(states) == check["n"], "$(check["n"]) steady state(s)$set_note", "$(length(states))")
    end
    error("Unknown check kind '$kind'")
end

"""
    run_reproduce(cfg; plots = true)

Reproduce one preset: check every `[[check]]` entry against the model and
print PASS/FAIL with what was found, then (if `plots`) run the preset's
`command` to redraw the figure. Saves check.txt in
results/<preset>/reproduce/. Returns `(name, n_pass, n_total)`.
"""
function run_reproduce(cfg; plots = true)
    preset = get(cfg, "_preset", nothing)
    isnothing(preset) && error("make reproduce needs PRESET=name (or no PRESET for all); `make reproduce MODE=list` lists them")
    name = preset["name"]
    level = get(preset, "level", get(preset, "command", "") in ("field", "simfield") ? "field" : "mass")
    dir = results_dir(cfg, "reproduce")
    lines = String[]
    say(s) = (println(s); push!(lines, s))
    say("\n=== $name: $(get(preset, "figure", ""))")
    haskey(preset, "description") && say("    " * preset["description"])
    notes = get(preset, "expect", Dict{String,Any}())
    haskey(notes, "thesis") && say("    thesis: " * notes["thesis"])
    for u in get(preset, "unconfirmed", String[])
        say("    unconfirmed: " * u)
    end
    n_pass = 0
    n_known = 0
    checks = get(preset, "check", Any[])
    for check in checks
        pass, expected, found = try
            check_expectation(cfg, check, get(check, "level", level))
        catch err
            (false, string(get(check, "kind", "event"), " ", get(check, "type", "")), "error: " * sprint(showerror, err))
        end
        known = !pass && get(check, "known_thesis_issue", false)
        n_pass += pass
        n_known += known
        say(@sprintf("  %s  thesis: %s\n        model:  %s%s", pass ? "PASS" : known ? "KNOWN" : "FAIL", expected, found,
                     haskey(check, "note") ? "\n        note:   " * check["note"] : ""))
    end
    isempty(checks) && say("  (no numeric checks: compare the plots with the figure)")
    say("  $n_pass / $(length(checks)) checks pass" * (n_known > 0 ? " ($n_known known thesis issue$(n_known > 1 ? "s" : ""): the model's value is taken as correct)" : ""))
    open(io -> foreach(l -> println(io, l), lines), joinpath(dir, "check.txt"), "w")
    plots && redraw_preset(cfg)
    return (name, n_pass + n_known, length(checks))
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
    preset = cfg["_preset"]
    cmd = get(preset, "command", "")
    haskey(_PRESET_COMMANDS, cmd) || return nothing
    command, mode = _PRESET_COMMANDS[cmd]
    run_command = COMMANDS[command][2][mode][1]
    runs = get(preset, "runs", Any[nothing])
    for run in runs
        run_cfg = deepcopy(cfg)
        overrides = run isa Number ? ["$(run_cfg["explore"]["param1"])=$(run)"] :
                    run isa AbstractDict ? [(Symbol(k) in MODEL_KEYS ? "" : "potassium.") * "$k=$v" for (k, v) in run] :
                    String[]
        apply_overrides!(run_cfg, overrides)
        println("\n--- $(preset["name"]): make $command MODE=$mode ", join(overrides, " "))
        try
            run_command(run_cfg)
        catch err
            @warn "'$cmd' failed for $(preset["name"])" exception = err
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
