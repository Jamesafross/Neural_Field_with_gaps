# simulate_mass.jl
# Time simulation of the point model with the SAME parameter file as the
# bifurcation runs. Use it to check a point of a diagram, e.g.
#   make sim SET="etaI=-14.5"

"""
    describe_states(states, growths; io = stdout)

Print a numbered table of steady states (R_E, R_I) with their leading growth
rate and stability, so a state can be chosen with `which_state`.
"""
function describe_states(states, probes; io = stdout)
    println(io, length(states), " steady state(s):")
    for (i, (u, pr)) in enumerate(zip(states, probes))
        @printf(io, "  %d:  R_E = %.5g  R_I = %.5g  V_E = %.5g  V_I = %.5g   growth = %+.4g  %s%s\n",
                i, u[1], u[3], u[2], u[4], pr.growth, pr.growth < 0 ? "stable" : "UNSTABLE",
                pr.growth < 0 ? "" : " ($(pr.type)" * (pr.k > 0 ? ", k = $(round(pr.k, sigdigits = 4))" : "") *
                (pr.ω > 0 ? ", ω = $(round(pr.ω, sigdigits = 4))" : "") * ")")
    end
end

"""
    pick_state(states, probes, which)

Index of the steady state chosen by `which`: a number (1 = lowest R_E, as
listed by [`describe_states`](@ref)), `"stable"` (first stable one),
`"unstable"` (first unstable one), `"lowest"` or `"highest"` (by R_E).
"""
function pick_state(states, probes, which)
    n = length(states)
    which isa Integer && return clamp(Int(which), 1, n)
    which isa AbstractFloat && return clamp(round(Int, which), 1, n)
    w = String(which)
    w == "lowest" && return argmin([u[1] for u in states])
    w == "highest" && return argmax([u[1] for u in states])
    if w in ("stable", "unstable")
        i = findfirst(pr -> (pr.growth < 0) == (w == "stable"), probes)
        isnothing(i) && (@warn "No $w steady state; using number 1"; return 1)
        return i
    end
    error("which_state must be a number, \"stable\", \"unstable\", \"lowest\" or \"highest\", got \"$w\"")
end

"""
    leading_mode(M)

Eigenvalue with the largest real part of the matrix `M` and its eigenvector,
scaled so that its largest entry among the first four (R_E, V_E, R_I, V_I)
is exactly 1. Returns `(λ, v)`.
"""
function leading_mode(M)
    F = eigen(M)
    i = argmax(real.(F.values))
    v = F.vectors[:, i]
    j = argmax(abs.(v[1:4]))
    return F.values[i], v ./ v[j]
end

"""
    perturb_settings(sc)

`(kind, amplitude, seed)` from a [simulate] / [simulate_field] section:
`perturb` ("eigenvector", "relative", "cos", "random" or "none"),
`amplitude` (default 1e-3) and `seed`. The older key `perturbation` still
works and means a relative kick of that size.
"""
function perturb_settings(sc; default = "relative")
    kind = String(get(sc, "perturb", default))
    a = Float64(get(sc, "amplitude", get(sc, "perturbation", 1e-3)))
    return kind, a, Int(get(sc, "seed", 1))
end

"""
    initial_state(p, sc)

Initial condition from the [simulate] section. With `initial =
"steady_state"` (default), all steady states are listed and one is chosen by
`which_state` (see [`pick_state`](@ref)), then kicked according to `perturb`:

- `"relative"`: R_E → (1 + a) R_E, R_I → (1 - a) R_I
- `"eigenvector"`: u + a·Re(v), v the leading eigenvector of the Jacobian
  (largest of its R/V entries = 1), i.e. along the mode that is about to
  grow (or decays slowest)
- `"random"`: R and V of both populations moved by a·N(0,1)·(1 + |value|)
- `"none"`: start exactly on the steady state

with `a = amplitude`. `initial` can also be an explicit list of
`n_states(p)` numbers (12, 13 with the analytical K⁺ model, 16 with the
thesis one).
"""
function initial_state(p, sc)
    init = get(sc, "initial", "steady_state")
    if init isa AbstractVector
        n = n_states(p)
        length(init) == n || error("simulate.initial needs $n numbers for model \"$(p.variant)\", got $(length(init))")
        return Float64.(init)
    end
    eqs = find_equilibria(p)
    if isempty(eqs)
        @warn "No steady state found; starting from R = 0.1, V = -1, U = 0.1"
        u = zeros(n_states(p))
        u[1:12] .= [0.1, -1.0, 0.1, -1.0, 0.1, 0.0, 0.1, 0.0, 0.1, 0.0, 0.1, 0.0]
        return u
    end
    probes = [mass_probe(u, p) for u in eqs]
    describe_states(eqs, probes)
    k = pick_state(eqs, probes, get(sc, "which_state", 1))
    u0 = copy(eqs[k])
    kind, a, seed = perturb_settings(sc)
    println("Starting from steady state $k, perturbation: $kind, amplitude $a")
    if kind == "relative"
        u0[1] *= 1 + a
        u0[3] *= 1 - a
    elseif kind == "eigenvector"
        λ, v = leading_mode(point_jacobian(u0, p))
        @printf("Leading eigenvalue λ = %.5g %+.5gi (predicted growth rate %.4g)\n", real(λ), imag(λ), real(λ))
        u0 .+= a .* real.(v)
    elseif kind == "random"
        rng = Random.MersenneTwister(seed)
        for i in 1:4
            u0[i] += a * randn(rng) * (1 + abs(u0[i]))
        end
    elseif kind != "none"
        error("simulate.perturb must be \"relative\", \"eigenvector\", \"random\" or \"none\", got \"$kind\"")
    end
    u0[1] = max(u0[1], 1e-12)
    u0[3] = max(u0[3], 1e-12)
    return u0
end

"""
    simulate_mass(p, sc)

Integrate the point model (Tsit5, in-place RHS, no allocations per step).
Returns the ODE solution.
"""
function simulate_mass(p, sc)
    u0 = initial_state(p, sc)
    tspan = (0.0, Float64(get(sc, "t_end", 500.0)))
    prob = ODE.ODEProblem(point_rhs!, u0, tspan, p)
    return ODE.solve(prob, ODE.Tsit5(); saveat = Float64(get(sc, "save_every", 0.05)),
                     abstol = 1e-9, reltol = 1e-7)
end

"Mean period from upward crossings of `x` through its mean (NaN if fewer than 3 crossings)."
function _estimate_period(t, x)
    m = sum(x) / length(x)
    ups = [t[i] for i in 1:length(x)-1 if x[i] < m <= x[i+1]]
    return length(ups) >= 3 ? (ups[end] - ups[1]) / (length(ups) - 1) : NaN
end

"""
    run_simulation(cfg)

Simulate with [model] and [simulate] from `cfg`. Prints a short summary of
the final window and saves timeseries.png, timeseries.csv and
params_used.toml in results/<name>/sim_mass/.
"""
function run_simulation(cfg)
    p = model_params(cfg)
    sc = get(cfg, "simulate", Dict{String,Any}())
    sol = simulate_mass(p, sc)
    t = sol.t
    RE, VE = sol[1, :], sol[2, :]
    RI, VI = sol[3, :], sol[4, :]

    tw = Float64(get(sc, "t_plot", 100.0))
    w = findall(>=(t[end] - tw), t)
    amp = maximum(RE[w]) - minimum(RE[w])
    T = _estimate_period(t[w], RE[w])
    @printf("Final %.0f time units: R_E in [%.4g, %.4g], R_I in [%.4g, %.4g]\n",
            tw, minimum(RE[w]), maximum(RE[w]), minimum(RI[w]), maximum(RI[w]))
    if amp < 1e-4 * (1 + abs(sum(RE[w]) / length(w)))
        println("Settled to a steady state (or still decaying slowly).")
    else
        @printf("Oscillating: amplitude(R_E) = %.4g, period ≈ %.4g (ω ≈ %.4g)\n", amp, T, 2π / T)
    end

    dir = results_dir(cfg, "sim_mass")
    ZE = synchrony.(RE, VE, p.tauE)
    ZI = synchrony.(RI, VI, p.tauI)
    p1 = plot(t[w], [RE[w] RI[w]], label = ["R_E" "R_I"], xlabel = "t", ylabel = "rate")
    p2 = plot(t[w], [ZE[w] ZI[w]], label = ["|Z_E|" "|Z_I|"], xlabel = "t", ylabel = "synchrony")
    p3 = plot(RE[w], VE[w], xlabel = "R_E", ylabel = "V_E", label = "", title = "phase plane (E)")
    p4 = plot(t, RE, xlabel = "t", ylabel = "R_E", label = "", title = "whole run")
    save_figure(plot(p1, p2, p3, p4, layout = (2, 2), size = (1100, 700)), joinpath(dir, "timeseries.png"))
    open(joinpath(dir, "timeseries.csv"), "w") do io
        println(io, "t,RE,VE,RI,VI")
        for i in eachindex(t)
            @printf(io, "%.6g,%.10g,%.10g,%.10g,%.10g\n", t[i], RE[i], VE[i], RI[i], VI[i])
        end
    end
    println("Saved results in ", dir)
    return sol
end
