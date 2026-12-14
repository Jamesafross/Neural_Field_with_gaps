# fast_slow.jl
# Fast–slow picture of the models with extracellular K⁺ (`make analyse
# MODE=potassium`): the fast neural subsystem's steady states as the slow K
# is frozen at each level, with the full steady states and a simulation on top.

"""
    fast_slow_diagram(p; Ks)

Fast-subsystem steady states as K varies (K frozen): for each K in `Ks`,
every fast steady state with its R_E, R_I, stability, leading frequency and
the K-nullcline residual h. Full steady states sit where h = 0; slow K
dynamics move the system along these fast branches, so a fast Hopf or fold
crossed by K explains transitions such as beta → gamma oscillations.
Returns a vector of NamedTuples `(K, RE, RI, stable, ω, h)`.
"""
function fast_slow_diagram(p; Ks = p.ecs === :thesis ? exp10.(range(-3, 1.5, length = 300)) :
                                                       range(0.5, 1 + max(3 * p.gammaK / p.deltaK, 1.0), length = 300))
    rows = NamedTuple[]
    for K in Ks
        pf = fast_params(p, K)
        for u in find_equilibria(pf)
            λ = leading_eigenvalue(u, pf)
            push!(rows, (K = K, RE = u[1], RI = u[3], stable = real(λ) < 0,
                         ω = abs(imag(λ)), h = k_nullcline(u, K, p)))
        end
    end
    return rows
end

"""
    run_potassium(cfg)

Fast–slow picture of the model with extracellular K⁺ (`make analyse MODE=potassium`):
prints the full steady states (with stability), and saves in
results/<name>/potassium/:
- `fast_slow.png`: fast-subsystem R_E against frozen K (black stable, grey
  unstable, red where the leading mode oscillates), with full steady states
  (where the K⁺ balance holds) marked, and a simulated trajectory (K(t), R_E(t)) on top
- `fast_slow.csv`
Requires a "-potassium" model variant.
"""
function run_potassium(cfg)
    p = model_params(cfg)
    p.potassium || error("Choose a \"-potassium\" model, e.g. MODEL=gap-ii-potassium")
    dir = results_dir(cfg, "potassium")
    full = find_equilibria(p)
    println("Full steady states (with K⁺): ", length(full))
    for u in full
        λ = leading_eigenvalue(u, p)
        eE, eI, kvE, kvI, kvEI = effective_drive(u, p)
        @printf("  K = %.4g  R_E = %.4g  R_I = %.4g  η_E = %.4g  η_I = %.4g  κv_I = %.4g  κv_EI = %.4g  %s (λ = %.3g%+.3gi)\n",
                u[13], u[1], u[3], eE, eI, kvI, kvEI, real(λ) < 0 ? "stable" : "unstable", real(λ), imag(λ))
    end
    rows = fast_slow_diagram(p)
    open(joinpath(dir, "fast_slow.csv"), "w") do io
        println(io, "K,RE,RI,stable,omega,h")
        for r in rows
            @printf(io, "%.8g,%.8g,%.8g,%s,%.6g,%.6g\n", r.K, r.RE, r.RI, r.stable, r.ω, r.h)
        end
    end
    pl = plot(xscale = p.ecs === :thesis ? :log10 : :identity, xlabel = "K (frozen)", ylabel = "R_E", legend = :outerright,
              title = "Fast subsystem vs K⁺")
    st = filter(r -> r.stable, rows)
    un = filter(r -> !r.stable, rows)
    osc = filter(r -> !r.stable && r.ω > 1e-6, rows)
    scatter!(pl, getfield.(st, :K), getfield.(st, :RE), ms = 2, msw = 0, color = :black, label = "stable")
    scatter!(pl, getfield.(un, :K), getfield.(un, :RE), ms = 2, msw = 0, color = :gray, label = "unstable")
    scatter!(pl, getfield.(osc, :K), getfield.(osc, :RE), ms = 2, msw = 0, color = :red, label = "unstable, oscillatory")
    scatter!(pl, [u[13] for u in full], [u[1] for u in full], ms = 7, color = :blue, marker = :star5,
             label = "full steady state")
    # overlay a simulated trajectory
    sc = get(cfg, "simulate", Dict{String,Any}())
    if !isempty(full)
        u0 = copy(full[1]); u0[1] *= 1.01
        tend = Float64(get(get(cfg, "potassium", Dict()), "t_end", get(sc, "t_end", 2000.0)))
        sol = ODE.solve(ODE.ODEProblem(point_rhs!, u0, (0.0, tend), p), ODE.Tsit5();
                        saveat = tend / 5000, abstol = 1e-9, reltol = 1e-7)
        K = max.(sol[13, :], 1e-3)
        plot!(pl, K, sol[1, :], color = :orange, alpha = 0.6, label = "simulation")
    end
    save_figure(pl, joinpath(dir, "fast_slow.png"))
    println("Saved results in ", dir)
    return full, rows
end
