# sensitivity.jl
# How far does each bifurcation move when each parameter changes a little?
# Answers "which parameters matter?" before running expensive sweeps.

"""
    sensitivity(p, lens1, range1; parameters, rel_step = 0.01, n_grid = 300, level = MASS)

Locate every bifurcation along `lens1` in `range1` with
[`locate_events`](@ref) (mass level: Hopf / fold / real crossing; with
`level = field_level(f)` also Turing and Turing–Hopf onsets), then for every parameter θ in `parameters`
re-locate each event at θ(1 ± rel_step) and take a central difference.

Returns `(events, table)` where `table` is a vector of NamedTuples
`(event, parameter, value, dparam, shift_per_percent)`:
- `dparam`: d(event location)/dθ
- `shift_per_percent`: how far the event moves in `lens1` units when θ
  increases by 1 % (θ = 0: by +0.01 in absolute terms)
sorted by |shift_per_percent| within each event.
"""
function sensitivity(p, lens1, range1; parameters = nothing, rel_step = 0.01, n_grid = 300, level = MASS)
    s1 = lens_symbol(lens1)
    allkeys = free_params(p)
    gapkeys = GAP_LAYOUTS[p.gaps]
    names = isnothing(parameters) ? [k for k in allkeys if (k != s1 && !iszero(getproperty(p, k))) ||
                                     k in gapkeys || k == :sK] : Symbol.(parameters)
    filter!(k -> k != s1, names)
    events = locate_events(p, lens1, range1; level, n = n_grid)
    width = 5 * (range1[2] - range1[1]) / n_grid
    table = NamedTuple[]
    for (ie, e) in enumerate(events), θ in names
        θ0 = getproperty(p, θ)
        δ = iszero(θ0) ? rel_step : rel_step * abs(θ0)
        lens = PropertyLens{θ}()
        xp = relocate_event(set(p, lens, θ0 + δ), lens1, e, width; level)
        xm = relocate_event(set(p, lens, θ0 - δ), lens1, e, width; level)
        d = (xp - xm) / (2δ)
        unit = iszero(θ0) ? 0.01 : 0.01 * abs(θ0)
        push!(table, (event = ie, parameter = θ, value = θ0, dparam = d, shift_per_percent = d * unit))
    end
    sort!(table, by = r -> (r.event, -abs(isnan(r.shift_per_percent) ? Inf : r.shift_per_percent)))
    return events, table
end

"""
    run_sensitivity(cfg)

Sensitivity scan with `[model]`, `[explore]` (param1, range1) and the
optional `[sensitivity]` section (`parameters = "all"` or a list,
`rel_step = 0.01`, `n_grid = 300`, `level = "mass"` or `"field"`). Prints a ranked table per event and saves
sensitivity.csv, sensitivity.png and params_used.toml in
results/<name>/sensitivity/.
"""
function run_sensitivity(cfg)
    p = model_params(cfg)
    e = cfg["explore"]
    sc = get(cfg, "sensitivity", Dict{String,Any}())
    pars = get(sc, "parameters", "all")
    lens1 = param_lens(e["param1"])
    range1 = Tuple(Float64.(e["range1"]))
    lvl = get(sc, "level", "mass") == "field" ? field_level(field_params(cfg)) : MASS
    events, table = sensitivity(p, lens1, range1; level = lvl,
        parameters = pars == "all" ? nothing : pars,
        rel_step = Float64(get(sc, "rel_step", 0.01)),
        n_grid = Int(get(sc, "n_grid", 300)))

    s1 = e["param1"]
    dir = results_dir(cfg, "sensitivity")
    if isempty(events)
        println("No bifurcations of steady states found for $s1 in $range1.")
        return events, table
    end
    for (ie, ev) in enumerate(events)
        @printf("\nEvent %d: %s at %s = %.6g  (ω ≈ %.4g, k ≈ %.4g)\n", ie, ev.type, s1, ev.param, ev.ω, ev.k)
        println("  parameter      shift in $s1 per +1%")
        for r in filter(r -> r.event == ie, table)[1:min(end, 10)]
            @printf("  %-12s  %+.4g\n", r.parameter, r.shift_per_percent)
        end
    end
    open(joinpath(dir, "sensitivity.csv"), "w") do io
        println(io, "event,type,location,omega,k,parameter,value,dlocation_dparam,shift_per_percent")
        for r in table
            ev = events[r.event]
            @printf(io, "%d,%s,%.10g,%.6g,%.6g,%s,%.10g,%.6g,%.6g\n", r.event, ev.type, ev.param, ev.ω, ev.k,
                    r.parameter, r.value, r.dparam, r.shift_per_percent)
        end
    end
    panels = map(enumerate(events)) do (ie, ev)
        rows = filter(r -> r.event == ie && !isnan(r.shift_per_percent), table)[1:min(end, 12)]
        bar(string.(getfield.(rows, :parameter)), getfield.(rows, :shift_per_percent),
            orientation = :h, yflip = true, legend = false, xlabel = "shift in $s1 per +1%",
            title = @sprintf("%s at %s = %.4g", ev.type, s1, ev.param), titlefontsize = 9)
    end
    save_figure(plot(panels..., layout = length(panels), size = (500 * min(length(panels), 3),
                 400 * cld(length(panels), 3))), joinpath(dir, "sensitivity.png"))
    println("\nSaved results in ", dir)
    return events, table
end
