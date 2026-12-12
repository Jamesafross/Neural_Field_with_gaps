# model.jl
# E–I next-generation neural mass model with gap junctions
# (Byrne, Ross, Nicks & Coombes 2022, Brain Topography 35:36–53, eqs 3–4,
#  two populations as in their Fig 6/7).
#
# For each population A ∈ {E, I}:
#   τ_A dR_A/dt = -κv_A R_A + 2 R_A V_A + Δ_A / (π τ_A)          [- R_A Σ_B g_AB]
#   τ_A dV_A/dt = η_A + V_A^2 - (π τ_A R_A)^2 + Σ_B κ_AB U_AB    [or Σ_B g_AB (Vsyn_AB - V_A)]
#   (1 + α_AB^{-1} d/dt)^2 U_AB = R_B,   g_AB = κ_AB U_AB
# (bracketed terms: conductance-based synapses)
# written as  dU/dt = P,  dP/dt = α^2 (R_B - U) - 2α P.
#
# Index convention: κ_AB, α_AB mean "onto population A FROM population B".
#
# State vector (12 entries):
#   u = [R_E, V_E, R_I, V_I, U_EE, P_EE, U_EI, P_EI, U_IE, P_IE, U_II, P_II]
#
# Synapses are current based (Byrne et al. 2022) or conductance based with
# voltage shunts (thesis Ch 4.4 / 6), chosen by `synapses` in the TOML file.
#
# Parameters are a NamedTuple of Float64 plus the Bool `conductance` (built
# from params/*.toml by config.jl). A NamedTuple is concretely typed, so it is as fast as a struct,
# and BifurcationKit can swap in dual numbers when it differentiates with
# respect to a parameter, which a struct with a fixed field type cannot.

const STATE_NAMES = (:RE, :VE, :RI, :VI, :UEE, :PEE, :UEI, :PEI, :UIE, :PIE, :UII, :PII)

"""
    point_rhs!(du, u, p, t = 0)

In-place right-hand side of the 12-dimensional point (neural mass) model.

Arguments
- `du`: output vector (overwritten), length 12
- `u`: state `[R_E, V_E, R_I, V_I, U_EE, P_EE, U_EI, P_EI, U_IE, P_IE, U_II, P_II]`
- `p`: parameter NamedTuple from [`model_params`](@ref)
- `t`: time (unused; present so OrdinaryDiffEq can call it)

Two synapse types, chosen by `p.conductance` (`synapses` in the TOML file):
- current based (Byrne et al. 2022):  `τ V̇ ∋ Σ_B κ_AB U_AB`
- conductance based, with voltage shunts (thesis Ch 4.4 / 6):
  `g_AB = κ_AB U_AB`, `τ Ṙ ∋ -R Σ_B g_AB`, `τ V̇ ∋ Σ_B g_AB (Vsyn_AB - V)`

Allocates nothing, so it is used directly by OrdinaryDiffEq and
BifurcationKit. Returns `du`.
"""
function point_rhs!(du, u, p, t = 0)
    RE, VE, RI, VI = u[1], u[2], u[3], u[4]
    UEE, PEE, UEI, PEI = u[5], u[6], u[7], u[8]
    UIE, PIE, UII, PII = u[9], u[10], u[11], u[12]
    gEE, gEI = p.kappaEE * UEE, p.kappaEI * UEI
    gIE, gII = p.kappaIE * UIE, p.kappaII * UII

    if p.conductance
        du[1] = (-RE * (gEE + gEI + p.kappavE) + 2RE * VE + p.DeltaE / (π * p.tauE)) / p.tauE
        du[2] = (gEE * (p.VsynEE - VE) + gEI * (p.VsynEI - VE) +
                 p.etaE + VE^2 - (π * p.tauE * RE)^2) / p.tauE
        du[3] = (-RI * (gIE + gII + p.kappavI) + 2RI * VI + p.DeltaI / (π * p.tauI)) / p.tauI
        du[4] = (gIE * (p.VsynIE - VI) + gII * (p.VsynII - VI) +
                 p.etaI + VI^2 - (π * p.tauI * RI)^2) / p.tauI
    else
        du[1] = (-p.kappavE * RE + 2RE * VE + p.DeltaE / (π * p.tauE)) / p.tauE
        du[2] = (p.etaE + VE^2 - (π * p.tauE * RE)^2 + gEE + gEI) / p.tauE
        du[3] = (-p.kappavI * RI + 2RI * VI + p.DeltaI / (π * p.tauI)) / p.tauI
        du[4] = (p.etaI + VI^2 - (π * p.tauI * RI)^2 + gIE + gII) / p.tauI
    end

    # second-order synapses (1 + ∂t/α)^2 U_AB = R_B, as two first-order ODEs
    du[5]  = PEE;  du[6]  = p.alphaEE^2 * (RE - UEE) - 2p.alphaEE * PEE
    du[7]  = PEI;  du[8]  = p.alphaEI^2 * (RI - UEI) - 2p.alphaEI * PEI
    du[9]  = PIE;  du[10] = p.alphaIE^2 * (RE - UIE) - 2p.alphaIE * PIE
    du[11] = PII;  du[12] = p.alphaII^2 * (RI - UII) - 2p.alphaII * PII
    return du
end

"""
    point_rhs(u, p)

Out-of-place version of [`point_rhs!`](@ref). Allocates a new vector, so
use it for quick checks only, not in inner loops.
"""
point_rhs(u, p) = point_rhs!(similar(u), u, p)

"""
    point_jacobian(u, p; h = 1e-7)

12×12 Jacobian of the point model at state `u` by central finite
differences. Used for stability checks and Hopf frequencies.
"""
function point_jacobian(u, p; h = 1e-7)
    n = length(u)
    J = zeros(n, n)
    up, um = copy(u), copy(u)
    fp, fm = similar(u), similar(u)
    for j in 1:n
        up[j] += h; um[j] -= h
        point_rhs!(fp, up, p); point_rhs!(fm, um, p)
        J[:, j] .= (fp .- fm) ./ 2h
        up[j] = u[j]; um[j] = u[j]
    end
    return J
end

"""
    steady_residuals(RE, RI, p)

At a steady state U_AB = R_B and P_AB = 0, and dR_A/dt = 0 gives V_A
explicitly in terms of (R_E, R_I). Returns `(V_E, V_I, res_E, res_I)` where
`res_A` is the right-hand side of the V_A equation (times τ_A). A steady
state is a pair (R_E, R_I) with res_E = res_I = 0.
"""
function steady_residuals(RE, RI, p)
    if p.conductance
        VE = (p.kappaEE * RE + p.kappaEI * RI + p.kappavE) / 2 - p.DeltaE / (2π * p.tauE * RE)
        VI = (p.kappaIE * RE + p.kappaII * RI + p.kappavI) / 2 - p.DeltaI / (2π * p.tauI * RI)
        rE = p.kappaEE * RE * (p.VsynEE - VE) + p.kappaEI * RI * (p.VsynEI - VE) +
             p.etaE + VE^2 - (π * p.tauE * RE)^2
        rI = p.kappaIE * RE * (p.VsynIE - VI) + p.kappaII * RI * (p.VsynII - VI) +
             p.etaI + VI^2 - (π * p.tauI * RI)^2
    else
        VE = p.kappavE / 2 - p.DeltaE / (2π * p.tauE * RE)
        VI = p.kappavI / 2 - p.DeltaI / (2π * p.tauI * RI)
        rE = p.etaE + VE^2 - (π * p.tauE * RE)^2 + p.kappaEE * RE + p.kappaEI * RI
        rI = p.etaI + VI^2 - (π * p.tauI * RI)^2 + p.kappaIE * RE + p.kappaII * RI
    end
    return VE, VI, rE, rI
end

# For fixed R_E, res_E is a polynomial of degree ≤ 2 in R_I (both synapse
# types). Recover it exactly from three samples and return its positive
# roots as a 2-tuple (smaller, larger), NaN where there is none.
function _RI_roots(RE, p)
    h1, h2, h3 = (steady_residuals(RE, x, p)[3] for x in (1.0, 2.0, 3.0))
    a = (h3 - 2h2 + h1) / 2
    b = h2 - h1 - 3a
    c = h1 - a - b
    pos(x) = x > 0 ? x : NaN
    if abs(a) <= 1e-14 * (abs(b) + abs(c) + 1)
        return b == 0 ? (NaN, NaN) : (pos(-c / b), NaN)
    end
    d = b^2 - 4a * c
    d < 0 && return (NaN, NaN)
    r1, r2 = minmax((-b - sqrt(d)) / (2a), (-b + sqrt(d)) / (2a))
    return (pos(r1), pos(r2))
end

"""
    find_equilibria(p; Rmin = 1e-6, Rmax = 1e3, n = 4000)

Find all steady states of the point model, without a starting guess.

Method: for each R_E on a log grid in [Rmin, Rmax], the E voltage equation
is solved exactly for R_I (it is at most quadratic in R_I), and the I voltage
residual G(R_E) is evaluated on each root branch. Every sign change of G is
refined by bisection. If κ_EI = 0 (E does not feel I, e.g. a balanced
wizard-hat kernel in the field model) the E equation is solved alone first.
A double root exactly at a fold can be missed, which is harmless because
continuation passes through folds anyway.

Returns a vector of 12-entry state vectors (empty if none found).
"""
function find_equilibria(p; Rmin = 1e-6, Rmax = 1e3, n = 4000, bisect_steps = 100)
    grid = exp10.(range(log10(Rmin), log10(Rmax), length = n))
    states = Vector{Vector{Float64}}()
    function add!(RE, RI)
        VE, VI, _, _ = steady_residuals(RE, RI, p)
        push!(states, [RE, VE, RI, VI, RE, 0.0, RI, 0.0, RE, 0.0, RI, 0.0])
    end
    if iszero(p.kappaEI)
        # E does not feel I: solve the E equation alone, then I for each R_E
        for RE in _scalar_roots(r -> steady_residuals(r, 1.0, p)[3], grid; bisect_steps),
            RI in _scalar_roots(x -> steady_residuals(RE, x, p)[4], grid; bisect_steps)
            add!(RE, RI)
        end
        return states
    end
    for br in 1:2
        G = r -> (ri = _RI_roots(r, p)[br]; isnan(ri) ? NaN : steady_residuals(r, ri, p)[4])
        for RE in _scalar_roots(G, grid; bisect_steps)
            RI = _RI_roots(RE, p)[br]
            isnan(RI) || add!(RE, RI)
        end
    end
    return states
end

"""
    _scalar_roots(f, grid; bisect_steps = 100)

All roots of the scalar function `f` (which may return NaN where it is
undefined) found as sign changes on `grid`, each refined by bisection.
"""
function _scalar_roots(f, grid; bisect_steps = 100)
    G = [f(x) for x in grid]
    roots = Float64[]
    for i in 1:length(grid)-1
        (isnan(G[i]) || isnan(G[i+1]) || sign(G[i]) == sign(G[i+1])) && continue
        a, b, ga = grid[i], grid[i+1], G[i]
        for _ in 1:bisect_steps
            m = (a + b) / 2
            gm = f(m)
            isnan(gm) && break
            if sign(gm) == sign(ga)
                a, ga = m, gm
            else
                b = m
            end
        end
        push!(roots, (a + b) / 2)
    end
    return roots
end

"""
    synchrony(R, V, τ)

Kuramoto order parameter |Z|, from Z = (1 - W̄)/(1 + W̄) with W = π τ R + i V
(Byrne et al. eq 5).
"""
function synchrony(R, V, τ)
    W = π * τ * R + im * V
    return abs((1 - conj(W)) / (1 + conj(W)))
end
