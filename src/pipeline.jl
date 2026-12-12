# pipeline.jl
# The whole exploration, as three stages that each run on their own and
# save what the next one reads, plus `make pipeline` to chain them:
#   make pipeline STAGE=select   sample parameter space ([sample]) and save the interesting
#                 sets (nearest onset first) as complete parameter files
#   make pipeline STAGE=events   for one parameter file: steady states + every bifurcation
#                 along param1 near it (field level), saved as events.csv;
#                 optionally the full mass continuation too
#   make pipeline STAGE=simpast  for one parameter file: read its events.csv, step just past
#                 each bifurcation, kick the state that lost stability along
#                 the critical mode (eigenvector at k_c), simulate the field
#   make pipeline select → events → simpast for every selected set + summary

"""
    pipeline_sets(cfg, pc)

Parameter sets for the pipeline, as a vector of NamedTuples `(name, p, f,
values)`. `pc["source"] = "current"` uses the parameter file as it is;
`"sample"` runs [`sample_regimes`](@ref) with the [sample] settings and keeps,
for each label in `pc["labels"]`, the `per_label` samples with the smallest
positive growth rate (the ones nearest an onset).
"""
function pipeline_sets(cfg, pc)
    p, f = model_params(cfg), field_params(cfg)
    source = String(get(pc, "source", "sample"))
    source == "current" && return [(name = "current", p, f, values = Dict{String,Float64}())]
    source == "sample" || error("pipeline.source must be \"sample\" or \"current\", got \"$source\"")
    sc = cfg["sample"]
    ranges = Dict(String(k) => Tuple(Float64.(v)) for (k, v) in sc["ranges"])
    n = Int(get(sc, "n", 500))
    println("Stage 1: sampling $n parameter sets over $(join(sort(collect(keys(ranges))), ", ")) …")
    names, X, res = sample_regimes(p, f, ranges; n, method = get(sc, "method", "lhs"),
                                   seed = Int(get(sc, "seed", 1)))
    wanted = String.(get(pc, "labels", ["turing", "turing_hopf", "hopf"]))
    per = Int(get(pc, "per_label", 2))
    sets = NamedTuple[]
    taken = Set{Int}()
    for lab in wanted
        idx = findall(i -> lab in split(res[i].label, '+') && res[i].growth > 0 && !(i in taken), 1:n)
        sort!(idx, by = i -> res[i].growth)
        println("  $(length(idx)) samples labelled $lab", isempty(idx) ? "" : "; keeping the $(min(per, length(idx))) nearest onset")
        for i in first(idx, per)
            push!(taken, i)
            pi_, fi = p, f
            vals = Dict{String,Float64}()
            for (j, nm) in enumerate(names)
                vals[nm] = X[i, j]
                if Symbol(nm) in MODEL_KEYS
                    pi_ = set(pi_, PropertyLens{Symbol(nm)}(), X[i, j])
                else
                    fi = _set_field(fi, nm, X[i, j])
                end
            end
            push!(sets, (name = "$(lab)_sample$(i)", p = pi_, f = fi, values = vals))
        end
    end
    return sets
end

# Steady state that has just lost stability with the event's mode type, a
# small step past the event. Returns (param value, state) or nothing.
function _past_event(p, f, lens, ev, δ)
    for side in (1, -1)
        v = ev.param + side * δ
        pv = set(p, lens, v)
        states = field_steady_states(pv, f)
        isempty(states) && continue
        u = states[argmin([abs(w[1] - ev.RE) for w in states])]
        pr = field_probe(u, pv, f)
        pr.growth > 0 && pr.type == ev.type && return (v, pv, u)
    end
    return nothing
end


"""
    write_param_file(cfg, path; values = Dict())

Save `cfg` (with [model] / [field] entries replaced by `values`) as a
complete parameter file that every command accepts as PARAMS.
"""
function write_param_file(cfg, path; values = Dict{String,Float64}())
    c = deepcopy(filter(kv -> !startswith(kv.first, "_"), cfg))
    for (nm, v) in values
        c[Symbol(nm) in MODEL_KEYS ? "model" : "field"][nm] = v
    end
    haskey(c, "pipeline") && (c["pipeline"]["source"] = "current")
    open(io -> TOML.print(io, c), path, "w")
    return path
end

"""
    run_select(cfg)

Stage 1 (`make pipeline STAGE=select`): sample parameter space and save each selected set
as a parameter file `<name>_setNN_<label>.toml`, plus `sets.csv`, in
results/<name>/select/. Returns the file paths.
"""
function run_select(cfg)
    pc = merge(get(cfg, "pipeline", Dict{String,Any}()), Dict{String,Any}("source" => "sample"))
    sets = pipeline_sets(cfg, pc)
    dir = results_dir(cfg, "select")
    base = splitext(basename(cfg["_source"]))[1]
    paths = String[]
    open(joinpath(dir, "sets.csv"), "w") do io
        names = isempty(sets) ? String[] : sort(collect(keys(sets[1].values)))
        println(io, "file,", join(names, ","))
        for (i, s) in enumerate(sets)
            path = joinpath(dir, @sprintf("%s_set%02d_%s.toml", base, i, first(split(s.name, "_sample"))))
            write_param_file(cfg, path; values = s.values)
            push!(paths, path)
            println(io, basename(path), ",", join((@sprintf("%.8g", s.values[n]) for n in names), ","))
        end
    end
    println("\nSaved $(length(paths)) parameter file(s) in ", dir)
    for pth in paths
        println("  ", relpath(pth, PROJECT_ROOT))
    end
    return paths
end

_events_dir(cfg) = results_dir(cfg, "events")

"""
    run_events(cfg)

Stage 2 (`make pipeline STAGE=events`): list the homogeneous steady states and locate every
bifurcation along `explore.param1` within ± `pipeline.window` × range width
of the current value (field level). Saves steady_states.txt and events.csv
in results/<name>/events/ (and runs `make analyse MODE=bif` too if
`pipeline.continuation = true`). Returns the events.
"""
function run_events(cfg)
    pc = get(cfg, "pipeline", Dict{String,Any}())
    p, f = model_params(cfg), field_params(cfg)
    e = cfg["explore"]
    s1 = e["param1"]
    range1 = Tuple(Float64.(e["range1"]))
    window = Float64(get(pc, "window", 0.25)) * (range1[2] - range1[1])
    dir = _events_dir(cfg)
    states = field_steady_states(p, f)
    probes = [field_probe(u, p, f) for u in states]
    describe_states(states, probes)
    open(io -> describe_states(states, probes; io), joinpath(dir, "steady_states.txt"), "w")
    v0 = getproperty(p, Symbol(s1))
    r = (max(range1[1], v0 - window), min(range1[2], v0 + window))
    events = locate_events(p, param_lens(s1), r; level = field_level(f), n = Int(get(pc, "n_events", 150)))
    println("Bifurcations along $s1 in $(round.(r, sigdigits = 4)) ($s1 = $(round(v0, sigdigits = 5)) now):")
    isempty(events) && println("  none")
    for ev in events
        @printf("  %-28s at %s = %.6g   k_c = %.4g   ω_c = %.4g\n", TYPE_NAMES[ev.type], s1, ev.param, ev.k, ev.ω)
    end
    open(joinpath(dir, "events.csv"), "w") do io
        println(io, "type,$s1,k_c,omega_c,RE")
        for ev in events
            @printf(io, "%s,%.10g,%.6g,%.6g,%.6g\n", ev.type, ev.param, ev.k, ev.ω, ev.RE)
        end
    end
    if Bool(get(pc, "continuation", false))
        println("Continuation (make analyse MODE=bif) …")
        try
            run_bifurcation(cfg)
        catch err
            @warn "Continuation failed" exception = err
        end
    end
    println("Saved results in ", dir)
    return events
end

"""
    read_events(path)

Read an events.csv written by [`run_events`](@ref) or `make analyse MODE=field`.
"""
function read_events(path)
    lines = readlines(path)
    return [begin
        c = split(l, ',')
        Event(Symbol(c[1]), parse(Float64, c[2]), parse(Float64, c[4]), parse(Float64, c[3]), parse(Float64, c[5]))
    end for l in lines[2:end] if !isempty(strip(l))]
end

"""
    run_simpast(cfg; events = nothing)

Stage 3 (`make pipeline STAGE=simpast`). Reads events.csv from `pipeline.events_file` if
set, else from results/<name with the same overrides>/events/, else from
results/<name>/events/ (so `SET="simulate_field.t_end=…"` needs no new
`make pipeline STAGE=events`). If the parameter set itself is already unstable
with a mode in `pipeline.types` (and `pipeline.simulate_set = true`),
simulate it first. Then, for each bifurcation in results/<name>/events/events.csv
(run `make pipeline STAGE=events` first) whose type is in `pipeline.types`, move param1
`pipeline.offset` × range width onto the unstable side, take the steady state
that has just lost stability, kick it along the critical mode and simulate
the field ([simulate_field] settings). One folder per simulation and
summary.csv in results/<name>/simpast/. Returns the summary rows.
"""
function run_simpast(cfg; events = nothing)
    pc = get(cfg, "pipeline", Dict{String,Any}())
    p, f = model_params(cfg), field_params(cfg)
    e = cfg["explore"]
    s1 = e["param1"]
    lens1 = param_lens(s1)
    range1 = Tuple(Float64.(e["range1"]))
    δ = Float64(get(pc, "offset", 0.03)) * (range1[2] - range1[1])
    types = Symbol.(get(pc, "types", ["hopf", "turing", "turing_hopf"]))
    maxsims = Int(get(pc, "max_sims", 20))
    if isnothing(events)
        # events.csv of this file with the same overrides, else of the plain file
        base = splitext(basename(cfg["_source"]))[1]
        cands = [joinpath(dirname(_events_dir(cfg)), "events", "events.csv"),
                 joinpath(PROJECT_ROOT, "results", base, "events", "events.csv")]
        explicit = get(pc, "events_file", "")
        isempty(explicit) || pushfirst!(cands, isabspath(explicit) ? explicit : joinpath(PROJECT_ROOT, explicit))
        i = findfirst(isfile, cands)
        isnothing(i) && error("No events.csv found (looked for $(join(unique(cands), ", "))): run `make pipeline STAGE=events` with the same PARAMS first")
        evfile = cands[i]
        events = read_events(evfile)
        println("Read $(length(events)) bifurcation(s) from ", relpath(evfile, PROJECT_ROOT))
    end
    simsc = field_sim_settings(cfg)
    dir = results_dir(cfg, "simpast")
    rows = NamedTuple[]
    # the parameter set itself, if it is already unstable with a wanted mode
    if Bool(get(pc, "simulate_set", true))
        v0 = getproperty(p, Symbol(s1))
        for (ui, u) in enumerate(field_steady_states(p, f))
            pr = field_probe(u, p, f)
            (pr.growth > 0 && pr.type in types) || continue
            edir = joinpath(dir, @sprintf("00_set_state%d_%s_%s=%.5g", ui, pr.type, s1, v0))
            mkpath(edir)
            println("\n--- The parameter set itself: state $ui is unstable ($(TYPE_NAMES[pr.type]))")
            sm = try
                save_field_run(simulate_field(p, f, simsc; state = u), edir; title = "set itself: $(pr.type), $s1 = $(round(v0, sigdigits = 5))")
            catch err
                @warn "Simulation failed" exception = err
                nothing
            end
            isnothing(sm) || push!(rows, (event = Symbol("set_", pr.type), event_at = NaN, sim_at = v0, k_c = pr.k,
                                          omega_c = pr.ω, predicted_growth = sm.lambda_re,
                                          measured_growth = sm.growth_measured, end_state = sm.label,
                                          k_dom = sm.k_dom, folder = relpath(edir, PROJECT_ROOT)))
        end
    end
    for (ei, ev) in enumerate(events)
        ev.type in types || continue
        length(rows) >= maxsims && (println("Reached max_sims = $maxsims; skipping the rest"); break)
        past = _past_event(p, f, lens1, ev, δ)
        if isnothing(past)
            println("Could not find the unstable side of the $(ev.type) at $s1 = $(round(ev.param, sigdigits = 5)); skipped")
            continue
        end
        v, pv, u = past
        edir = joinpath(dir, @sprintf("%02d_%s_%s=%.5g", ei, ev.type, s1, v))
        mkpath(edir)
        println("\n--- Just past the $(TYPE_NAMES[ev.type]) at $s1 = $(round(ev.param, sigdigits = 5)): simulating at $s1 = $(round(v, sigdigits = 5))")
        sm = try
            save_field_run(simulate_field(pv, f, simsc; state = u), edir;
                           title = "$(ev.type) at $s1 = $(round(v, sigdigits = 5))")
        catch err
            @warn "Simulation failed" exception = err
            nothing
        end
        isnothing(sm) && continue
        push!(rows, (event = ev.type, event_at = ev.param, sim_at = v, k_c = ev.k, omega_c = ev.ω,
                     predicted_growth = sm.lambda_re, measured_growth = sm.growth_measured,
                     end_state = sm.label, k_dom = sm.k_dom, folder = relpath(edir, PROJECT_ROOT)))
    end
    _write_summary(joinpath(dir, "summary.csv"), s1, rows)
    println("Saved results in ", dir)
    return rows
end

function _write_summary(path, s1, rows; set = "")
    open(path, "w") do io
        println(io, "set,event,$(s1)_event,$(s1)_sim,k_c,omega_c,predicted_growth,measured_growth,end_state,k_dom,folder")
        for r in rows
            @printf(io, "%s,%s,%.8g,%.8g,%.6g,%.6g,%.6g,%.6g,%s,%.6g,%s\n", get(r, :set, set), r.event,
                    r.event_at, r.sim_at, r.k_c, r.omega_c, r.predicted_growth, r.measured_growth,
                    r.end_state, r.k_dom, r.folder)
        end
    end
end

"""
    run_pipeline(cfg)

`make pipeline`: [`run_select`](@ref) (if `pipeline.source = "sample"`),
then [`run_events`](@ref) and [`run_simpast`](@ref) for every selected
parameter file (or just this one with `source = "current"`). Each stage
writes its usual results; summary.csv / summary.txt over all simulations
go in results/<name>/pipeline/.
"""
function run_pipeline(cfg)
    pc = get(cfg, "pipeline", Dict{String,Any}())
    source = String(get(pc, "source", "sample"))
    cfgs = source == "sample" ? [load_config(pth) for pth in run_select(cfg)] : [cfg]
    s1 = cfg["explore"]["param1"]
    allrows = NamedTuple[]
    for (i, c) in enumerate(cfgs)
        name = splitext(basename(c["_source"]))[1]
        println("\n=== Set $i of $(length(cfgs)): $name")
        evs = run_events(c)
        for r in run_simpast(c; events = evs)
            push!(allrows, merge((set = name,), r))
        end
    end
    dir = results_dir(cfg, "pipeline")
    _write_summary(joinpath(dir, "summary.csv"), s1, allrows)
    open(joinpath(dir, "summary.txt"), "w") do io
        for out in (io, stdout)
            println(out, "\nPipeline summary: $(length(allrows)) simulation(s)")
            for r in allrows
                @printf(out, "  %-28s %-12s at %s = %-10.5g → %-18s growth %9.3g (predicted %9.3g)%s\n",
                        r.set, r.event, s1, r.sim_at, r.end_state, r.measured_growth, r.predicted_growth,
                        r.k_dom > 0 ? @sprintf(", k = %.3g", r.k_dom) : "")
            end
        end
    end
    println("Saved summary in ", dir)
    return allrows
end
