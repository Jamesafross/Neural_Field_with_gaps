# potassium.jl
# Extracellular K⁺: the equations of both K⁺ models and their steady states.
#
# Analytical K⁺ model (the "-potassium" variants); K is extracellular K⁺
# relative to rest:
#   τ_K dK/dt = -δ_K (K - 1) + γ_K (R_E + R_I)        [+ D_K ∇²K in the field]
#   η_A  → η_A + g_KA ln K           (Nernst: a shift of E_K enters as an η shift)
#   κv_X → κv_X exp(s_K (K - 1))     (every gap that is on; s_K signed:
#                                     < 0 K closes gaps, as Martinet 2017 / thesis;
#                                     > 0 K opens them, as acidified Cx36)
# η and κv follow K instantly, so K is the only extra state (index 13) and at
# a steady state K = 1 + γ_K (R_E + R_I) / δ_K explicitly.
#
# Thesis Ch 6 model ("gap-ii-potassium-thesis"; equations and defaults from
# Thesis_Code/Neural_Field_with_potassium) adds four slow variables:
#   β_K    dK/dt    = -δ K + f_K(R_E + R_I)  [+ A4 ∇²K in the field]
#   β_ηE   dη_E/dt  = -η_E + F(K; B1, B2, B3)
#   β_ηI   dη_I/dt  = -η_I + F(K; C1, C2, C3)
#   β_κv   dκv_I/dt = -κv_I + F(K; D1, D2, D3)
# with F(x; a, b, c) = a / (1 + exp(-b (x - c))) and f_K(x) = x F(x; A1, A2, A3).
# B2, C2 > 0: K raises the drives. D2 < 0: K closes the I–I gap junctions.
# State (16 entries): [12 point-model states..., K, η_E, η_I, κv_I]. In this
# model [model] etaE, etaI and kappavI are ignored (they are state variables).
#
# Every command (check, bif, sim, field, sample…) works with either K⁺ model,
# and the K⁺ parameters can be continued or sampled like any other.

# --------------------------------------------------------------------------
# Analytical K⁺ model (the "-potassium" variants)

"Parameters of the analytical K⁺ model (in the [potassium] section)."
const K_KEYS = (:tauK, :deltaK, :gammaK, :gKE, :gKI, :sK, :DK)

const K_DEFAULTS = Dict("tauK" => 1000.0, "deltaK" => 1.0, "gammaK" => 10.0,
                        "gKE" => 1.0, "gKI" => 1.0, "sK" => -1.0, "DK" => 1.0)

"""
    effective_drive(u, p)

`(η_E, η_I, κv_E, κv_I, κv_EI)` felt by the neurons at state `u`: the
[model] values, modified by extracellular K⁺ if the model has it.
"""
@inline function effective_drive(u, p)
    if p.ecs === :k
        K = u[13]
        lK, f = log(K), exp(p.sK * (K - 1))
        return (p.etaE + p.gKE * lK, p.etaI + p.gKI * lK,
                p.kappavE * f, p.kappavI * f, p.kappavEI * f)
    elseif p.ecs === :thesis
        return (u[14], u[15], p.kappavE, u[16], p.kappavEI)
    end
    return (p.etaE, p.etaI, p.kappavE, p.kappavI, p.kappavEI)
end

"""
    k_rhs!(du, u, p)

`du[13]` for the analytical K⁺ model: τ_K K̇ = -δ_K (K - 1) + γ_K (R_E + R_I).
"""
function k_rhs!(du, u, p)
    du[13] = (-p.deltaK * (u[13] - 1) + p.gammaK * (u[1] + u[3])) / p.tauK
    return du
end

"""
    k_diffusion(p)

Coefficient d with K̇ ∋ d ∇²K in the field model (0 without K⁺).
"""
k_diffusion(p) = p.ecs === :k ? p.DK / p.tauK : p.ecs === :thesis ? p.A4 / p.betaK : 0.0

# --------------------------------------------------------------------------
# Thesis K⁺ model ("gap-ii-potassium-thesis")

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
        j = track_state(u, first.(data[i+1]))
        isnothing(j) && continue
        w, hw = data[i+1][j]
        sign(hu) == sign(hw) && continue
        a, b, ref, sa = Ks[i], Ks[i+1], u, sign(hu)
        for _ in 1:steps
            m = (a + b) / 2
            eqs = find_equilibria(fast_params(p, m))
            isempty(eqs) && break
            um = eqs[argmin([state_distance(ref, x) for x in eqs])]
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

