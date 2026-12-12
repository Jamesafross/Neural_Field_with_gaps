# simulate.jl
# Time simulation of the point model with the SAME parameter file as the
# bifurcation runs. Use it to check a point of a diagram, e.g.
#   make sim SET="etaI=-14.5"

"""
    initial_state(p, sc)

Initial condition from the [simulate] section: either a steady state
(`initial = "steady_state"`, chosen by `which_state`, with a relative kick of
size `perturbation` to R_E and R_I) or an explicit list of 12 numbers.
"""
function initial_state(p, sc)
    init = get(sc, "initial", "steady_state")
    if init isa AbstractVector
        length(init) == 12 || error("simulate.initial needs 12 numbers, got $(length(init))")
        return Float64.(init)
    end
    eqs = find_equilibria(p)
    if isempty(eqs)
        @warn "No steady state found; starting from R = 0.1, V = -1, U = 0.1"
        return [0.1, -1.0, 0.1, -1.0, 0.1, 0.0, 0.1, 0.0, 0.1, 0.0, 0.1, 0.0]
    end
    k = clamp(Int(get(sc, "which_state", 1)), 1, length(eqs))
    length(eqs) > 1 && println("Found $(length(eqs)) steady states; starting near number $k (R_E = $(round(eqs[k][1], sigdigits = 4)))")
    u0 = copy(eqs[k])
    ε = Float64(get(sc, "perturbation", 1e-3))
    u0[1] *= 1 + ε
    u0[3] *= 1 - ε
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
    savefig(plot(p1, p2, p3, p4, layout = (2, 2), size = (1100, 700)), joinpath(dir, "timeseries.png"))
    open(joinpath(dir, "timeseries.csv"), "w") do io
        println(io, "t,RE,VE,RI,VI")
        for i in eachindex(t)
            @printf(io, "%.6g,%.10g,%.10g,%.10g,%.10g\n", t[i], RE[i], VE[i], RI[i], VI[i])
        end
    end
    println("Saved results in ", dir)
    return sol
end
