# sweep.jl
# Re-run the two-parameter continuation (explore_point_model) for several
# values of a third parameter (`make explore MODE=sweep`), and see how fold / Hopf curves
# and codim-2 points move, appear and disappear.

"""
    sweep_values(sw)

Values of the swept parameter from the `[sweep]` section: either an explicit
`values = [...]` list or `range = [lo, hi]` with `n` points.
"""
sweep_values(sw) = haskey(sw, "values") ? Float64.(sw["values"]) :
    collect(range(Float64(sw["range"][1]), Float64(sw["range"][2]), length = Int(get(sw, "n", 5))))

"""
    run_sweep(cfg)

For each value of `[sweep] param3`, run the mass-model explorer with the
`[explore]` settings (periodic orbits off unless `sweep.periodic_orbits =
true`, since they dominate the run time). Saves in results/<name>/sweep/:
- `curves.png`: all fold (dashed) and Hopf (solid) curves in the
  (param1, param2) plane, coloured by param3
- `codim2_points.png` and `.csv`: where each BT / cusp / GH / ZH / HH point
  sits as param3 changes (a point appearing or vanishing between two values
  hints at a codim-3 point)
- `curves.csv`: every curve point with its param3 value
"""
function run_sweep(cfg)
    sw = cfg["sweep"]
    name3 = sw["param3"]
    vals = sweep_values(sw)
    e = cfg["explore"]
    s1, s2 = e["param1"], e["param2"]
    settings = settings_from_config(cfg)
    settings = @set settings.periodic_orbits = Bool(get(sw, "periodic_orbits", false))
    p0 = model_params(cfg)
    lens3 = param_lens(name3)
    runs = Any[]
    for (i, v) in enumerate(vals)
        @printf("[%d/%d] %s = %.6g\n", i, length(vals), name3, v)
        res = explore_point_model(set(p0, lens3, v);
            lens1 = param_lens(s1), range1 = Tuple(Float64.(e["range1"])),
            lens2 = param_lens(s2), range2 = Tuple(Float64.(e["range2"])), settings)
        push!(runs, (value = v, res = res))
        @printf("        %d fold curve(s), %d Hopf curve(s), codim-2 points: %s\n",
                length(res.folds), length(res.hopfs),
                isempty(res.codim2_points) ? "none" : join(string.(getfield.(res.codim2_points, :type)), ", "))
    end

    dir = results_dir(cfg, "sweep")
    sym1 = Symbol(s1)
    lo, hi = extrema(vals)
    pc = plot(xlabel = s1, ylabel = s2, title = "Fold (dashed) and Hopf (solid) curves vs $name3",
              xlims = Tuple(Float64.(e["range1"])), ylims = Tuple(Float64.(e["range2"])),
              legend = false, colorbar_title = name3)
    open(joinpath(dir, "curves.csv"), "w") do io
        println(io, "$name3,kind,curve,$s1,$s2")
        for r in runs, (kind, curves) in ((:fold, r.res.folds), (:hopf, r.res.hopfs)), (ic, c) in enumerate(curves)
            x, y = getproperty(c, sym1), c.param
            for j in eachindex(x)
                @printf(io, "%.8g,%s,%d,%.8g,%.8g\n", r.value, kind, ic, x[j], y[j])
            end
            plot!(pc, x, y, line_z = fill(r.value, length(x)), color = :viridis, clims = (lo, hi + eps(hi)),
                  ls = kind == :fold ? :dash : :solid, colorbar = true)
        end
    end
    save_figure(pc, joinpath(dir, "curves.png"))

    pts = [(r.value, q) for r in runs for q in r.res.codim2_points]
    open(joinpath(dir, "codim2_points.csv"), "w") do io
        println(io, "$name3,type,on,$s1,$s2")
        for (v, q) in pts
            @printf(io, "%.8g,%s,%s,%.8g,%.8g\n", v, q.type, q.on, q.p1, q.p2)
        end
    end
    p1 = plot(xlabel = name3, ylabel = s1, legend = :outerright, title = "codim-2 points")
    p2 = plot(xlabel = name3, ylabel = s2, legend = false)
    for t in unique(getfield.(last.(pts), :type))
        sel = filter(x -> x[2].type == t, pts)
        scatter!(p1, first.(sel), [x[2].p1 for x in sel], label = uppercase(string(t)))
        scatter!(p2, first.(sel), [x[2].p2 for x in sel])
    end
    save_figure(plot(p1, p2, layout = (1, 2), size = (1100, 420)), joinpath(dir, "codim2_points.png"))
    println("Saved results in ", dir)
    return runs
end
