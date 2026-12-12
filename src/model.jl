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
# With E–I gap junctions (model "gap-all", κv_EI = κv_IE) the E equations also get
#   τ_E dR_E/dt ∋ -κv_EI R_E,   τ_E dV_E/dt ∋ κv_EI (V_I - V_E)   (and E ↔ I).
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

In-place right-hand side of the point (neural mass) model: 12 states, 13
with the analytical K⁺ model or 16 with the thesis K⁺ model (`p.ecs`, see
models.jl and potassium.jl). Gap strengths κv_E, κv_I and κv_EI (= κv_IE)
are those allowed by the model's gap layout (the others are 0).

Arguments
- `du`: output vector (overwritten), same length as `u`
- `u`: state `[R_E, V_E, R_I, V_I, U_EE, P_EE, U_EI, P_EI, U_IE, P_IE, U_II, P_II]`,
  followed by `[K]` (analytical K⁺) or `[K, η_E, η_I, κv_I]` (thesis K⁺)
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
    # drives and gap strengths, modified by extracellular K⁺ (models.jl)
    etaE, etaI, kvE, kvI, kvEI = effective_drive(u, p)
    # E–I gap junctions (κv_EI = κv_IE): -κv R in the rate, κv (V_other - V) in the voltage
    gapE, gapI = kvEI * (VI - VE), kvEI * (VE - VI)

    if p.conductance
        du[1] = (-RE * (gEE + gEI + kvE + kvEI) + 2RE * VE + p.DeltaE / (π * p.tauE)) / p.tauE
        du[2] = (gEE * (p.VsynEE - VE) + gEI * (p.VsynEI - VE) + gapE +
                 etaE + VE^2 - (π * p.tauE * RE)^2) / p.tauE
        du[3] = (-RI * (gIE + gII + kvI + kvEI) + 2RI * VI + p.DeltaI / (π * p.tauI)) / p.tauI
        du[4] = (gIE * (p.VsynIE - VI) + gII * (p.VsynII - VI) + gapI +
                 etaI + VI^2 - (π * p.tauI * RI)^2) / p.tauI
    else
        du[1] = (-(kvE + kvEI) * RE + 2RE * VE + p.DeltaE / (π * p.tauE)) / p.tauE
        du[2] = (etaE + VE^2 - (π * p.tauE * RE)^2 + gEE + gEI + gapE) / p.tauE
        du[3] = (-(kvI + kvEI) * RI + 2RI * VI + p.DeltaI / (π * p.tauI)) / p.tauI
        du[4] = (etaI + VI^2 - (π * p.tauI * RI)^2 + gIE + gII + gapI) / p.tauI
    end

    # second-order synapses (1 + ∂t/α)^2 U_AB = R_B, as two first-order ODEs
    du[5]  = PEE;  du[6]  = p.alphaEE^2 * (RE - UEE) - 2p.alphaEE * PEE
    du[7]  = PEI;  du[8]  = p.alphaEI^2 * (RI - UEI) - 2p.alphaEI * PEI
    du[9]  = PIE;  du[10] = p.alphaIE^2 * (RE - UIE) - 2p.alphaIE * PIE
    du[11] = PII;  du[12] = p.alphaII^2 * (RI - UII) - 2p.alphaII * PII
    p.ecs === :k && k_rhs!(du, u, p)
    p.ecs === :thesis && potassium_rhs!(du, u, p)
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
        VE = (p.kappaEE * RE + p.kappaEI * RI + p.kappavE + p.kappavEI) / 2 - p.DeltaE / (2π * p.tauE * RE)
        VI = (p.kappaIE * RE + p.kappaII * RI + p.kappavI + p.kappavEI) / 2 - p.DeltaI / (2π * p.tauI * RI)
        rE = p.kappaEE * RE * (p.VsynEE - VE) + p.kappaEI * RI * (p.VsynEI - VE) +
             p.etaE + VE^2 - (π * p.tauE * RE)^2 + p.kappavEI * (VI - VE)
        rI = p.kappaIE * RE * (p.VsynIE - VI) + p.kappaII * RI * (p.VsynII - VI) +
             p.etaI + VI^2 - (π * p.tauI * RI)^2 + p.kappavEI * (VE - VI)
    else
        VE = (p.kappavE + p.kappavEI) / 2 - p.DeltaE / (2π * p.tauE * RE)
        VI = (p.kappavI + p.kappavEI) / 2 - p.DeltaI / (2π * p.tauI * RI)
        rE = p.etaE + VE^2 - (π * p.tauE * RE)^2 + p.kappaEE * RE + p.kappaEI * RI + p.kappavEI * (VI - VE)
        rI = p.etaI + VI^2 - (π * p.tauI * RI)^2 + p.kappaIE * RE + p.kappaII * RI + p.kappavEI * (VE - VI)
    end
    return VE, VI, rE, rI
end

# For fixed R_E, res_E is a polynomial of degree ≤ 2 in R_I (both synapse
# types). Recover it exactly from three samples and return its positive
# roots as a 3-tuple (ascending), NaN where there is none.
# With E–I gap junctions res_E has a κv_EI Δ_I/R_I term, but R_I res_E is a
# polynomial of degree ≤ 3: recover that from four samples instead.
function _RI_roots(RE, p)
    iszero(p.kappavEI) || return _RI_roots_cubic(RE, p)
    h1, h2, h3 = (steady_residuals(RE, x, p)[3] for x in (1.0, 2.0, 3.0))
    a = (h3 - 2h2 + h1) / 2
    b = h2 - h1 - 3a
    c = h1 - a - b
    pos(x) = x > 0 ? x : NaN
    if abs(a) <= 1e-14 * (abs(b) + abs(c) + 1)
        return b == 0 ? (NaN, NaN, NaN) : (pos(-c / b), NaN, NaN)
    end
    d = b^2 - 4a * c
    d < 0 && return (NaN, NaN, NaN)
    r1, r2 = minmax((-b - sqrt(d)) / (2a), (-b + sqrt(d)) / (2a))
    return (pos(r1), pos(r2), NaN)
end

# inverse Vandermonde matrix for samples at x = 1, 2, 3, 4 (coefficients c0..c3)
const _VINV4 = inv([Float64(x)^j for x in 1:4, j in 0:3])

function _RI_roots_cubic(RE, p)
    q = [x * steady_residuals(RE, x, p)[3] for x in (1.0, 2.0, 3.0, 4.0)]
    c0, c1, c2, c3 = _VINV4 * q
    scale = abs(c0) + abs(c1) + abs(c2) + abs(c3) + 1
    pos(x) = x > 1e-10 ? x : NaN
    if abs(c3) > 1e-12 * scale
        C = [0.0 0.0 -c0 / c3; 1.0 0.0 -c1 / c3; 0.0 1.0 -c2 / c3]
        λ = eigvals(C)
        r = sort([real(z) for z in λ if abs(imag(z)) <= 1e-9 * (1 + abs(z))])
        r = vcat(r, fill(NaN, 3 - length(r)))
        return (pos(r[1]), pos(r[2]), pos(r[3]))
    elseif abs(c2) > 1e-12 * scale
        d = c1^2 - 4c2 * c0
        d < 0 && return (NaN, NaN, NaN)
        r1, r2 = minmax((-c1 - sqrt(d)) / (2c2), (-c1 + sqrt(d)) / (2c2))
        return (pos(r1), pos(r2), NaN)
    end
    return c1 == 0 ? (NaN, NaN, NaN) : (pos(-c0 / c1), NaN, NaN)
end

"""
    find_equilibria(p; Rmin = 1e-6, Rmax = 1e3, n = 4000)

Find all steady states of the point model, without a starting guess.

Method: for each R_E on a log grid in [Rmin, Rmax], the E voltage equation
is solved exactly for R_I (it is at most quadratic in R_I, or cubic after
multiplying by R_I with E–I gap junctions), and the I voltage residual G(R_E)
is evaluated on each root branch. Every sign change of G is refined by
bisection and kept only if both residuals vanish. If κ_EI = κv_EI = 0 (E does
not feel I, e.g. a balanced wizard-hat kernel in the field model) the E
equation is solved alone first.
Where a root branch ends (a fold in R_I) inside a grid interval, the sign at
the branch's end is checked too, so states close to such folds are found.
A double root exactly at a fold of the steady states can still be missed,
which is harmless because continuation passes through folds anyway.

Returns a vector of 12-entry state vectors (empty if none found); with
extracellular K⁺ it delegates to [`potassium_equilibria`](@ref) (13 entries
for the analytical K⁺ model, 16 for the thesis one).
"""
function find_equilibria(p; Rmin = 1e-6, Rmax = 1e3, n = 4000, bisect_steps = 100)
    p.ecs === :none || return potassium_equilibria(p)
    grid = exp10.(range(log10(Rmin), log10(Rmax), length = n))
    states = Vector{Vector{Float64}}()
    function add!(RE, RI)
        VE, VI, rE, rI = steady_residuals(RE, RI, p)
        # reject spurious sign changes (a root branch appearing or vanishing)
        tol = 1e-6 * (1 + abs(VE)^2 + abs(VI)^2 + (π * p.tauE * RE)^2 + (π * p.tauI * RI)^2)
        (abs(rE) < tol && abs(rI) < tol) || return
        x = [RE, VE, RI, VI, RE, 0.0, RI, 0.0, RE, 0.0, RI, 0.0]
        any(y -> maximum(abs, y .- x) < 1e-7 * (1 + maximum(abs, x)), states) || push!(states, x)
    end
    if iszero(p.kappaEI) && iszero(p.kappavEI)
        # E does not feel I: solve the E equation alone, then I for each R_E
        for RE in _scalar_roots(r -> steady_residuals(r, 1.0, p)[3], grid; bisect_steps),
            RI in _scalar_roots(x -> steady_residuals(RE, x, p)[4], grid; bisect_steps)
            add!(RE, RI)
        end
        return states
    end
    for br in 1:3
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
        a, b, ga, gb = grid[i], grid[i+1], G[i], G[i+1]
        isnan(ga) && isnan(gb) && continue
        if isnan(ga) || isnan(gb)
            # the branch ends (a fold) inside this interval: a root can sit
            # between the finite end and the edge, so compare signs there
            x0, g0, xn = isnan(ga) ? (b, gb, a) : (a, ga, b)
            e = _nan_edge(f, x0, xn)
            ge = f(e)
            (isnan(ge) || ge == 0 || sign(ge) == sign(g0)) && continue
            lo, hi, glo = x0 < e ? (x0, e, g0) : (e, x0, ge)
            push!(roots, _bisect(f, lo, hi, glo, bisect_steps))
            continue
        end
        sign(ga) == sign(gb) && continue
        push!(roots, _bisect(f, a, b, ga, bisect_steps))
    end
    return roots
end

# Bisection for a sign change of f in [a, b], with f(a) = ga.
function _bisect(f, a, b, ga, steps)
    for _ in 1:steps
        m = (a + b) / 2
        gm = f(m)
        isnan(gm) && break
        if sign(gm) == sign(ga)
            a, ga = m, gm
        else
            b = m
        end
    end
    return (a + b) / 2
end

# Last point where f is finite, between x0 (finite) and xn (NaN).
function _nan_edge(f, x0, xn; steps = 60)
    for _ in 1:steps
        m = (x0 + xn) / 2
        isnan(f(m)) ? (xn = m) : (x0 = m)
    end
    return x0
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
