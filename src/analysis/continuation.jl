# continuation.jl
# Automatic bifurcation exploration of the E–I point model with
# BifurcationKit.jl. Replaces the XPP/AUTO workflow.
#
# Pipeline (explore_point_model):
#   1. Seed: find every steady state (find_equilibria) at several values of
#      the main parameter and continue each one not already on a branch.
#   2. Codim 1: folds, Hopfs and branch points are detected on each branch.
#   3. Codim 2: every fold and Hopf is continued in a second parameter
#      (skipping curves already found); BT, cusp, Bautin (GH), zero-Hopf and
#      Hopf–Hopf points are detected.
#   4. Periodic orbits from every Hopf (collocation); folds of cycles,
#      period doublings and Neimark–Sacker points are detected.
#   5. From BT / ZH / HH points, switch onto the curves that start there.
#
# Run it with `make analyse MODE=bif` (see README.md). Written against BifurcationKit v0.9.

# --------------------------------------------------------------------------
# Settings

"""
    ExplorerSettings(; kwargs...)

Numerical settings for [`explore_point_model`](@ref). All fields have
defaults and can be set from the `[explore]` section of the TOML file:

- `n_seeds = 9`: number of values of the main parameter at which all steady
  states are searched for (more seeds = more chance to find isolated branches)
- `ds = 0.01`, `dsmax = 0.1`: initial and maximum continuation step
- `max_steps = 2000`: steps per equilibrium branch
- `max_steps_codim2 = 2000`: steps per fold / Hopf curve
- `periodic_orbits = true`: continue periodic orbits from every Hopf point
- `po_mesh = (40, 4)`: collocation mesh (number of intervals, polynomial degree)
- `max_steps_po = 300`: steps per periodic-orbit branch
- `switch_at_codim2 = true`: follow the curves that start at BT / ZH / HH points
- `verbosity = 0`: BifurcationKit verbosity (0 silent … 3 very chatty)
"""
Base.@kwdef struct ExplorerSettings
    n_seeds::Int = 9                 # parameter values at which to look for steady states
    ds::Float64 = 0.01
    dsmax::Float64 = 0.1
    max_steps::Int = 2000            # equilibrium branches
    max_steps_codim2::Int = 2000     # fold / Hopf curves
    periodic_orbits::Bool = true
    po_mesh::Tuple{Int,Int} = (40, 4) # collocation: number of intervals, degree
    max_steps_po::Int = 300
    switch_at_codim2::Bool = true    # follow curves out of BT / ZH / HH points
    verbosity::Int = 0
end

"Build ExplorerSettings from the [explore] section of the config."
function settings_from_config(cfg)
    e = get(cfg, "explore", Dict{String,Any}())
    kw = Dict{Symbol,Any}()
    for k in ("n_seeds", "max_steps", "max_steps_codim2", "max_steps_po")
        haskey(e, k) && (kw[Symbol(k)] = Int(e[k]))
    end
    for k in ("ds", "dsmax")
        haskey(e, k) && (kw[Symbol(k)] = Float64(e[k]))
    end
    haskey(e, "periodic_orbits") && (kw[:periodic_orbits] = Bool(e["periodic_orbits"]))
    haskey(e, "switch_at_codim2") && (kw[:switch_at_codim2] = Bool(e["switch_at_codim2"]))
    haskey(e, "verbosity") && (kw[:verbosity] = Int(e["verbosity"]))
    return ExplorerSettings(; kw...)
end

"ContinuationPar for equilibrium branches in the main parameter over `prange`."
opts_eq(prange, s) = ContinuationPar(p_min = prange[1], p_max = prange[2],
    ds = s.ds, dsmax = s.dsmax, max_steps = s.max_steps,
    detect_bifurcation = 3, n_inversion = 8, nev = 12, tol_stability = 1e-8)

"ContinuationPar for fold / Hopf curves; `prange2` bounds the second parameter."
opts_codim2(prange2, s) = ContinuationPar(p_min = prange2[1], p_max = prange2[2],
    ds = s.ds, dsmax = s.dsmax, max_steps = s.max_steps_codim2,
    detect_bifurcation = 1, n_inversion = 6, nev = 12)

"ContinuationPar for periodic-orbit branches (collocation)."
opts_po(prange, s) = ContinuationPar(opts_eq(prange, s);
    ds = 1e-3, dsmax = 0.05, max_steps = s.max_steps_po,
    detect_bifurcation = 3, tol_stability = 1e-5)

# --------------------------------------------------------------------------
# Recording

"What is stored at each point of an equilibrium branch (shown in plots and tables)."
record_eq(x, p; k...) = (RE = x[1], VE = x[2], RI = x[3], VI = x[4])

"What is stored along a periodic-orbit branch: max/min of R_E over the orbit and the period."
@views function record_po(x, p; iter, state, k...)
    orbit = BK.get_periodic_orbit(iter, state)
    return (RE_max = maximum(orbit[1, :]), RE_min = minimum(orbit[1, :]),
            period = getperiod(iter, state))
end

"Name of the parameter a lens points to, e.g. `:etaI`."
lens_symbol(lens) = BK.get_lens_symbol(lens)

"""
    _try(f, what)

Run `f()`. On an error, print a warning naming `what` and return `nothing`,
so that one failed branch does not stop the whole exploration.
"""
function _try(f, what)
    try
        return f()
    catch err
        @warn "Skipped: $what" exception = (err, catch_backtrace())
        return nothing
    end
end

# --------------------------------------------------------------------------
# Geometry helpers for de-duplication

"Distance from the point (qx, qy) to the polyline through (xs[i], ys[i]), axes scaled by (sx, sy)."
function _polyline_distance(xs, ys, qx, qy; sx = 1.0, sy = 1.0)
    d = Inf
    for i in 1:length(xs)-1
        ax, ay = xs[i] / sx, ys[i] / sy
        bx, by = xs[i+1] / sx, ys[i+1] / sy
        px, py = qx / sx, qy / sy
        vx, vy = bx - ax, by - ay
        L2 = vx^2 + vy^2
        t = L2 == 0 ? 0.0 : clamp(((px - ax) * vx + (py - ay) * vy) / L2, 0.0, 1.0)
        d = min(d, hypot(px - ax - t * vx, py - ay - t * vy))
    end
    return d
end

"Is steady state `u` (at parameter value `pv`) already on equilibrium branch `br`? Used to avoid recomputing branches."
function _on_branch(br, pv, u; tol = 1e-2)
    d1 = _polyline_distance(br.param, br.VE, pv, u[2])
    d2 = _polyline_distance(br.param, br.VI, pv, u[4])
    return max(d1, d2) < tol * (1 + abs(u[2]) + abs(u[4]))
end

"Does codim-2 curve `c` pass through the point (p1, p2)? Used to avoid recomputing curves."
_curve_contains(c, s1, p1, p2; tol = 1e-3) =
    _polyline_distance(getproperty(c, s1), c.param, p1, p2) < tol * (1 + abs(p1) + abs(p2))

# --------------------------------------------------------------------------
# Step 1: all equilibrium branches

"""
    equilibrium_branches(p, lens, prange; settings)

Continue every distinct steady state found at `settings.n_seeds` values of
the parameter picked out by `lens` within `prange`.
"""
function equilibrium_branches(p, lens, prange; settings = ExplorerSettings())
    opts = opts_eq(prange, settings)
    branches = Any[]
    for pv in range(prange[1], prange[2], length = settings.n_seeds)
        ps = set(p, lens, pv)
        for u0 in find_equilibria(ps)
            any(br -> _on_branch(br, pv, u0), branches) && continue
            br = _try("equilibrium branch from $(lens_symbol(lens)) = $pv") do
                prob = BifurcationProblem(point_rhs!, u0, ps, lens; record_from_solution = record_eq)
                continuation(prob, PALC(), opts; bothside = Val(true),
                             normC = norminf, verbosity = settings.verbosity)
            end
            isnothing(br) || push!(branches, br)
        end
    end
    return branches
end

# --------------------------------------------------------------------------
# Steps 2–5: the explorer

const CODIM2_TYPES = (:bt, :cusp, :gh, :zh, :hh)

"""
    explore_point_model(p; lens1, range1, lens2, range2, settings)

Run the full pipeline. `lens1` is the main (codim-1) parameter and `lens2`
the second parameter for codim-2 curves. Returns a NamedTuple with the
equilibrium branches, fold curves, Hopf curves, periodic-orbit branches,
curves switched from codim-2 points, and a list of codim-2 points.

Note: codim-2 curves are bounded in `lens2` by `range2`; in `lens1` they are
bounded only by `max_steps_codim2`, so they may run outside `range1`.
"""
function explore_point_model(p;
                             lens1 = param_lens("etaI"), range1 = (-40.0, 10.0),
                             lens2 = param_lens("kappavI"), range2 = (0.0, 2.0),
                             settings = ExplorerSettings())
    s1 = lens_symbol(lens1)
    p2_base = lens2(p)
    o2 = opts_codim2(range2, settings)

    eq = equilibrium_branches(p, lens1, range1; settings)
    folds, hopfs, orbits, switched = Any[], Any[], Any[], Any[]

    for br in eq, (i, sp) in pairs(br.specialpoint)
        sp.type in (:fold, :hopf) || continue
        store = sp.type == :fold ? folds : hopfs

        # codim-2 curve through this point, unless one already passes through it
        if !any(c -> _curve_contains(c, s1, sp.param, p2_base), store)
            c = _try("$(sp.type) curve from $s1 = $(sp.param)") do
                continuation(br, i, lens2, o2;
                             start_with_eigen = true,
                             detect_codim2_bifurcation = 2,
                             update_minaug_every_step = 1,
                             bothside = Val(true),
                             bdlinsolver = MatrixBLS(),
                             normC = norminf, verbosity = settings.verbosity)
            end
            isnothing(c) || push!(store, c)
        end

        # periodic orbits from the Hopf point
        if sp.type == :hopf && settings.periodic_orbits
            po = _try("periodic orbits from Hopf at $s1 = $(sp.param)") do
                continuation(br, i, opts_po(range1, settings),
                             Collocation(settings.po_mesh...; meshadapt = true);
                             record_from_solution = record_po,
                             normC = norminf, verbosity = settings.verbosity)
            end
            isnothing(po) || push!(orbits, (from = sp, branch = po))
        end
    end

    # codim-2 points, and branch switching at BT / ZH / HH
    points = Any[]
    for (kind, curves) in ((:fold, folds), (:hopf, hopfs)), c in curves, (i, sp) in pairs(c.specialpoint)
        sp.type in CODIM2_TYPES || continue
        p1 = get(sp.printsol, s1, NaN)
        any(q -> q.type == sp.type && abs(q.p1 - p1) + abs(q.p2 - sp.param) < 1e-4, points) && continue
        push!(points, (type = sp.type, on = kind, p1 = p1, p2 = sp.param))
        if settings.switch_at_codim2 && sp.type in (:bt, :zh, :hh)
            newc = _try("curve switched from $(sp.type) at ($p1, $(sp.param))") do
                continuation(c, i, o2; detect_codim2_bifurcation = 2,
                             normC = norminf, verbosity = settings.verbosity)
            end
            isnothing(newc) || push!(switched, (from = sp.type, curve = newc))
        end
    end

    return (; equilibria = eq, folds, hopfs, orbits, switched, codim2_points = points,
              lens1, lens2, range1, range2)
end

# --------------------------------------------------------------------------
# Reporting

const PO_LABELS = Dict(:fold => "fold of cycles", :pd => "period doubling",
                       :ns => "Neimark–Sacker", :bp => "branch point")

"""
    summarize(res; io = stdout)

Print a plain-text table of everything [`explore_point_model`](@ref) found:
folds and Hopf points (with frequency ω) on each equilibrium branch, codim-2
points, and bifurcations of periodic orbits.
"""
function summarize(res; io = stdout)
    s1, s2 = lens_symbol(res.lens1), lens_symbol(res.lens2)
    println(io, "== Equilibrium branches: ", length(res.equilibria))
    for (b, br) in enumerate(res.equilibria), sp in br.specialpoint
        sp.type in (:fold, :hopf, :bp) || continue
        ω = sp.type == :hopf ? "  (ω ≈ $(round(abs(imag(_hopf_eig(br, sp))), sigdigits = 4)))" : ""
        println(io, "  branch $b: $(sp.type) at $s1 = $(round(sp.param, sigdigits = 6))$ω")
    end
    println(io, "== Codim-2 curves in ($s1, $s2): $(length(res.folds)) fold, $(length(res.hopfs)) Hopf, ",
            "$(length(res.switched)) switched from codim-2 points")
    for q in res.codim2_points
        println(io, "  $(q.type) on $(q.on) curve at $s1 = $(round(q.p1, sigdigits = 6)), $s2 = $(round(q.p2, sigdigits = 6))")
    end
    println(io, "== Periodic-orbit branches: ", length(res.orbits))
    for o in res.orbits, sp in o.branch.specialpoint
        haskey(PO_LABELS, sp.type) || continue
        println(io, "  from Hopf at $s1 = $(round(o.from.param, sigdigits = 6)): ",
                PO_LABELS[sp.type], " at $s1 = $(round(sp.param, sigdigits = 6))")
    end
end

"Eigenvalue closest to the imaginary axis at a Hopf point (its imaginary part is the frequency ω)."
function _hopf_eig(br, sp)
    ps = set(getparams(br), BK.getlens(br), sp.param)
    λ = eigvals(point_jacobian(sp.x, ps))
    return λ[argmin(abs.(real.(λ)))]
end

"""
    plot_atlas(res)

Two-panel figure: (left) equilibrium branches against the main parameter,
unstable parts marked grey, folds green, Hopfs red, periodic orbits blue
(max and min of R_E); (right) fold (green) and Hopf (red) curves in the
two-parameter plane, with codim-2 points labelled.
"""
function plot_atlas(res)
    s1, s2 = lens_symbol(res.lens1), lens_symbol(res.lens2)

    pl1 = plot(xlabel = string(s1), ylabel = "R_E", title = "Equilibria and periodic orbits", legend = false)
    for br in res.equilibria
        plot!(pl1, br.param, br.RE, color = :black)
        un = .!br.stable
        scatter!(pl1, br.param[un], br.RE[un], ms = 1, msw = 0, color = :gray)
        for sp in br.specialpoint
            sp.type in (:fold, :hopf, :bp) || continue
            scatter!(pl1, [sp.param], [sp.printsol.RE], color = sp.type == :hopf ? :red : :green, ms = 5)
        end
    end
    for o in res.orbits
        plot!(pl1, o.branch.param, o.branch.RE_max, color = :blue)
        plot!(pl1, o.branch.param, o.branch.RE_min, color = :blue)
    end

    pl2 = plot(xlabel = string(s1), ylabel = string(s2), title = "Two-parameter diagram",
               xlims = res.range1, ylims = res.range2, legend = :outerright)
    for (i, c) in enumerate(res.folds)
        plot!(pl2, getproperty(c, s1), c.param, color = :green, label = i == 1 ? "fold" : "")
    end
    for (i, c) in enumerate(res.hopfs)
        plot!(pl2, getproperty(c, s1), c.param, color = :red, label = i == 1 ? "Hopf" : "")
    end
    for (i, sw) in enumerate(res.switched)
        plot!(pl2, getproperty(sw.curve, s1), sw.curve.param, color = :purple, ls = :dash,
              label = i == 1 ? "from codim-2 pt" : "")
    end
    for q in res.codim2_points
        scatter!(pl2, [q.p1], [q.p2], color = :black, ms = 4, label = "")
        annotate!(pl2, q.p1, q.p2, text(" " * uppercase(string(q.type)), 8, :left))
    end
    return plot(pl1, pl2, layout = (1, 2), size = (1200, 450), margin = 5Plots.mm)
end

# --------------------------------------------------------------------------
# Entry point used by scripts/run.jl analyse bif

"""
    run_bifurcation(cfg)

Run the explorer with the [model] and [explore] sections of `cfg`, print the
summary, and save summary.txt, atlas.png and params_used.toml in
results/<name>/bif_mass/. Returns the result NamedTuple.
"""
function run_bifurcation(cfg)
    p = model_params(cfg)
    e = cfg["explore"]
    res = explore_point_model(p;
        lens1 = param_lens(e["param1"]), range1 = Tuple(Float64.(e["range1"])),
        lens2 = param_lens(e["param2"]), range2 = Tuple(Float64.(e["range2"])),
        settings = settings_from_config(cfg))
    dir = results_dir(cfg, "bif_mass")
    summarize(res)
    open(io -> summarize(res; io), joinpath(dir, "summary.txt"), "w")
    save_figure(plot_atlas(res), joinpath(dir, "atlas.png"))
    println("\nSaved results in ", dir)
    return res
end
