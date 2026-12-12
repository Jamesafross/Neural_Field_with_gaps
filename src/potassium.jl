# potassium.jl
# Extracellular K⁺: steady states and fast–slow analysis for both K⁺ models
# (the analytical one, "-potassium" variants, is defined in models.jl), and
# the thesis Ch 6 model ("gap-ii-potassium-thesis"; equations and defaults from
# Thesis_Code/Neural_Field_with_potassium). The thesis model adds four slow
# variables to the 12-dimensional point model:
#
#   β_K    dK/dt    = -δ K + f_K(R_E + R_I)  [+ A4 ∇²K in the field]
#   β_ηE   dη_E/dt  = -η_E + F(K; B1, B2, B3)
#   β_ηI   dη_I/dt  = -η_I + F(K; C1, C2, C3)
#   β_κv   dκv_I/dt = -κv_I + F(K; D1, D2, D3)
#
# with F(x; a, b, c) = a / (1 + exp(-b (x - c))) and f_K(x) = x F(x; A1, A2, A3).
# B2, C2 > 0: K raises the drives. D2 < 0: K closes the I–I gap junctions.
# State (16 entries): [12 point-model states..., K, η_E, η_I, κv_I]. In this
# model [model] etaE, etaI and kappavI are ignored (they are state variables).
# Every command (check, bif, sim, field, sample…) works with either K⁺ model,
# and the K⁺ parameters can be continued or sampled like any other.

const POTASSIUM_KEYS = (:A1, :A2, :A3, :A4, :delta, :betaK,
                        :B1, :B2, :B3, :betaEtaE,
                        :C1, :C2, :C3, :betaEtaI,
                        :D1, :D2, :D3, :betaKappav)

# Thesis_Code ModelParams() (the thesis potassium simulations).
const POTASSIUM_DEFAULTS = Dict(
    "A1" => 2.0, "A2" => 2.0, "A3" => 0.0, "A4" => 0.3, "delta" => 0.2, "betaK" => 1.0,
    "B1" => 15.0, "B2" => 8.0, "B3" => 1.0, "betaEtaE" => 25.0,
    "C1" => 15.0, "C2" => 8.0, "C3" => 1.0, "betaEtaI" => 25.0,
    "D1" => 0.5, "D2" => -2.0, "D3" => 1.0, "betaKappav" => 4.0)

"Sigmoid F(x; a, b, c) = a / (1 + exp(-b (x - c)))."
ksigmoid(x, a, b, c) = a / (1 + exp(-b * (x - c)))

"K⁺ release f_K(x) = x F(x; A1, A2, A3), with x = R_E + R_I."
release(x, p) = x * ksigmoid(x, p.A1, p.A2, p.A3)

"""
    slow_targets(K, p)

Values that η_E, η_I and κv_I relax to at potassium level K:
`(F(K; B), F(K; C), F(K; D))`.
"""
slow_targets(K, p) = (ksigmoid(K, p.B1, p.B2, p.B3), ksigmoid(K, p.C1, p.C2, p.C3),
                      ksigmoid(K, p.D1, p.D2, p.D3))

"""
    potassium_rhs!(du, u, p)

Fill `du[13:16]` (K, η_E, η_I, κv_I) for the point model with potassium.
Called from [`point_rhs!`](@ref).
"""
function potassium_rhs!(du, u, p)
    RE, RI = u[1], u[3]
    K, eE, eI, kv = u[13], u[14], u[15], u[16]
    tE, tI, tk = slow_targets(K, p)
    du[13] = (-p.delta * K + release(RE + RI, p)) / p.betaK
    du[14] = (-eE + tE) / p.betaEtaE
    du[15] = (-eI + tI) / p.betaEtaI
    du[16] = (-kv + tk) / p.betaKappav
    return du
end

"""
    fast_params(p, K)

Parameters of the fast (12-dimensional) neural subsystem when K is frozen:
η_E, η_I and the gap strengths set to their values at K, K⁺ off.
"""
function fast_params(p, K)
    if p.ecs === :thesis
        eE, eI, kv = slow_targets(K, p)
        return merge(p, (etaE = eE, etaI = eI, kappavI = kv, ecs = :none, potassium = false))
    end
    lK, f = log(K), exp(p.sK * (K - 1))
    return merge(p, (etaE = p.etaE + p.gKE * lK, etaI = p.etaI + p.gKI * lK,
                     kappavE = p.kappavE * f, kappavI = p.kappavI * f, kappavEI = p.kappavEI * f,
                     ecs = :none, potassium = false))
end

"""
    k_nullcline(u, K, p)

K⁺ balance at fast state `u` and level K; zero at a full steady state.
Analytical model: γ_K (R_E + R_I) - δ_K (K - 1); thesis: f_K(R_E + R_I) - δ K.
"""
k_nullcline(u, K, p) = p.ecs === :thesis ? release(u[1] + u[3], p) - p.delta * K :
                                          p.gammaK * (u[1] + u[3]) - p.deltaK * (K - 1)

"Extra (slow) state entries at level K: [K] or [K, η_E, η_I, κv_I]."
slow_state(K, p) = p.ecs === :thesis ? [K, slow_targets(K, p)...] : [K]

# K values scanned for steady states. Analytical model: K = 1 + γ(R_E+R_I)/δ,
# so K - 1 has the sign of γ/δ; scan K - 1 on a log grid.
function _k_grid(p, nK)
    p.ecs === :thesis && return exp10.(range(-6, 3, length = nK))
    s = sign(p.gammaK / p.deltaK)
    s == 0 && return [1.0 - 1e-9, 1.0 + 1e-9]
    d = exp10.(range(-8, 3, length = nK))
    return s > 0 ? 1 .+ d : reverse(1 .- d[d .< 1])
end

"""
    potassium_equilibria(p; nK = 400)

All steady states of the point model with extracellular K⁺ (13 entries for
the analytical model, 16 for the thesis model).

Method: for frozen K the fast subsystem's steady states are found exactly
([`find_equilibria`](@ref)); a full steady state also needs the K balance
[`k_nullcline`](@ref) = 0. Fast states are tracked along a log grid in K by
nearest neighbour and every sign change is refined by bisection.
"""
function potassium_equilibria(p; nK = 400, steps = 60)
    Ks = _k_grid(p, nK)
    nK = length(Ks)
    h(u, K) = k_nullcline(u, K, p)
    data = [[(u, h(u, K)) for u in find_equilibria(fast_params(p, K))] for K in Ks]
    out = Vector{Vector{Float64}}()
    for i in 1:nK-1, (u, hu) in data[i]
        isempty(data[i+1]) && continue
        j = argmin([_state_distance(u, w) for (w, _) in data[i+1]])
        w, hw = data[i+1][j]
        _state_distance(u, w) > 0.2 * (1 + abs(u[1]) + abs(u[2]) + abs(u[3]) + abs(u[4])) && continue
        sign(hu) == sign(hw) && continue
        a, b, ref, sa = Ks[i], Ks[i+1], u, sign(hu)
        for _ in 1:steps
            m = (a + b) / 2
            eqs = find_equilibria(fast_params(p, m))
            isempty(eqs) && break
            um = eqs[argmin([_state_distance(ref, x) for x in eqs])]
            if sign(h(um, m)) == sa
                a, ref = m, um
            else
                b = m
            end
        end
        K = (a + b) / 2
        x = vcat(ref, slow_state(K, p))
        any(y -> maximum(abs, y .- x) < 1e-6 * (1 + maximum(abs, x)), out) || push!(out, x)
    end
    return out
end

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
    savefig(pl, joinpath(dir, "fast_slow.png"))
    println("Saved results in ", dir)
    return full, rows
end
