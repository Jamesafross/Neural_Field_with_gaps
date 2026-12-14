# field_scan.jl
# Field-level bifurcation diagram (`make analyse MODE=field`): every instability of the
# homogeneous state (bulk Hopf, Turing, Turing–Hopf, fold) along param1,
# and the onset curves of each type in the (param1, param2) plane.

"""
    field_onset_map(p, f, lens1, range1, lens2, range2; n1 = 150, n2 = 30)

For `n2` values of the second parameter, locate every field instability
along the first (with [`locate_events`](@ref) at field level). Returns a
vector of `(p2, event)` pairs; plotted, these trace the onset curves of each
instability type in the two-parameter plane.
"""
function field_onset_map(p, f, lens1, range1, lens2, range2; n1 = 150, n2 = 30)
    level = field_level(f)
    out = Tuple{Float64,Event}[]
    for v in range(range2[1], range2[2], length = n2)
        for e in locate_events(set(p, lens2, v), lens1, range1; level, n = n1)
            push!(out, (v, e))
        end
    end
    return out
end

const TYPE_COLORS = Dict(:hopf => :red, :turing => :blue, :turing_hopf => :purple,
                         :real => :orange, :fold => :green, :short_wave => :gray)
const TYPE_NAMES = Dict(:hopf => "bulk Hopf (k=0)", :turing => "Turing (static pattern)",
                        :turing_hopf => "Turing–Hopf (waves)", :real => "real, k=0",
                        :fold => "fold of homogeneous states",
                        :short_wave => "short-wave (k → k_max)")

"""
    run_field(cfg)

Field instability analysis using `[model]`, `[field]`, `[explore]`
(param1/range1, param2/range2) and optional `[field_scan]` (`n1`, `n2`).
Prints every instability along param1, then saves:
- `events.csv` and `onset_map.csv`
- `dispersion.png`: Re λ(k) just past each instability along param1
- `onset_map.png`: onset points of each type in the (param1, param2) plane
in results/<name>/field/.
"""
function run_field(cfg)
    p = model_params(cfg)
    f = field_params(cfg)
    e = cfg["explore"]
    fs = get(cfg, "field_scan", Dict{String,Any}())
    n1, n2 = Int(get(fs, "n1", 150)), Int(get(fs, "n2", 30))
    lens1, lens2 = param_lens(e["param1"]), param_lens(e["param2"])
    range1, range2 = Tuple(Float64.(e["range1"])), Tuple(Float64.(e["range2"]))
    s1, s2 = e["param1"], e["param2"]
    dir = results_dir(cfg, "field")

    println("Kernels $(f.kernels), σ = $(f.sigmas), c = $(f.c), k ∈ [0, $(round(maximum(f.ks), sigdigits = 3))]")
    events = locate_events(p, lens1, range1; level = field_level(f), n = n1)
    println("\nInstabilities of the homogeneous state along $s1 (", s2, " = ", getproperty(p, Symbol(s2)), "):")
    isempty(events) && println("  none in $range1")
    for ev in events
        @printf("  %-28s at %s = %.6g   k_c = %.4g   ω_c = %.4g\n",
                TYPE_NAMES[ev.type], s1, ev.param, ev.k, ev.ω)
    end
    open(joinpath(dir, "events.csv"), "w") do io
        println(io, "type,$s1,k_c,omega_c,RE")
        for ev in events
            @printf(io, "%s,%.10g,%.6g,%.6g,%.6g\n", ev.type, ev.param, ev.k, ev.ω, ev.RE)
        end
    end

    # dispersion curves just past each event
    pd = plot(xlabel = "k", ylabel = "Re λ(k)", title = "Dispersion just past each instability", legend = :outerright)
    hline!(pd, [0.0], color = :black, ls = :dash, label = "")
    δ = 0.01 * (range1[2] - range1[1])
    for ev in events, side in (-1, 1)
        pv = set(p, lens1, ev.param + side * δ)
        states = field_steady_states(pv, f)
        isempty(states) && continue
        u = states[argmin([abs(w[1] - ev.RE) for w in states])]
        λs = dispersion(u, pv, f)
        plot!(pd, f.ks, real.(λs), color = TYPE_COLORS[ev.type], ls = side < 0 ? :dot : :solid,
              label = side > 0 ? "$(ev.type) at $s1=$(round(ev.param, sigdigits = 4))" : "")
    end
    save_figure(pd, joinpath(dir, "dispersion.png"))

    println("\nOnset map: $n2 values of $s2 × $n1 of $s1 …")
    om = field_onset_map(p, f, lens1, range1, lens2, range2; n1, n2)
    open(joinpath(dir, "onset_map.csv"), "w") do io
        println(io, "$s2,type,$s1,k_c,omega_c")
        for (v, ev) in om
            @printf(io, "%.10g,%s,%.10g,%.6g,%.6g\n", v, ev.type, ev.param, ev.k, ev.ω)
        end
    end
    pm = plot(xlabel = s1, ylabel = s2, title = "Onset of field instabilities",
              xlims = range1, ylims = range2, legend = :outerright)
    for t in (:hopf, :turing, :turing_hopf, :real, :fold, :short_wave)
        pts = filter(x -> x[2].type == t, om)
        isempty(pts) && continue
        scatter!(pm, [x[2].param for x in pts], first.(pts), color = TYPE_COLORS[t],
                 ms = 3, msw = 0, label = TYPE_NAMES[t])
    end
    save_figure(pm, joinpath(dir, "onset_map.png"))
    println("Saved results in ", dir)
    return events, om
end
