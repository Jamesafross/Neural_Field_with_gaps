# field.jl
# Linear stability of homogeneous steady states of the E–I neural FIELD
# model, exactly, for every wavenumber k, including axonal delays.
#
# Field model: the synaptic drive onto A from B is
#   Ψ_AB(x,t) = ∫ w_AB(x - y) R_B(y, t - |x - y|/c) dy,
#   (1 + α_AB⁻¹ ∂t)² U_AB = Ψ_AB.
# A perturbation e^{λt + ikx} sees Ψ = Ŵ_AB(k, λ) R_B with
#   Ŵ_AB(k, λ) = ∫ w_AB(x) e^{-λ|x|/c} e^{-ikx} dx.
# For the kernels used in the thesis (exponential, wizard hat) Ŵ is a
# RATIONAL function of λ: this is the same fact that gives the brain-wave
# PDE form. We realise it as a small linear system ż = A z + b R_B,
# Ψ = c·z (controllable canonical form), so for each k the full spectrum is
# the eigenvalues of one finite matrix: no root finding, no missed roots,
# and no time derivatives of R.
#
# Kernels (scale σ, written in terms of B = 1 + σλ/c and q = σk):
#   exponential  w = e^{-|x|/σ}/(2σ)              Ŵ = B / (B² + q²)          ∫w = 1
#   wizard_hat   w = (|x|/σ - 1) e^{-|x|/σ}/σ     Ŵ = 2(B²-q²)/(B²+q²)² - 2B/(B²+q²)   ∫w = 0
# With c = inf (no delays) B = 1 and Ŵ is just a number for each k.
#
# Checked against an independent Python version: at k = 0 with no delays
# the spectrum equals the point model's; the realisation reproduces Ŵ(k, λ)
# at complex λ; and the 1-population wizard-hat model of Byrne et al. (2022)
# Fig 8 (c = 0.11) has its Turing–Hopf onset at κv ≈ 0.85 with k ≈ 1.75.

const CONNECTIONS = ((:EE, 5, 1), (:EI, 7, 3), (:IE, 9, 1), (:II, 11, 3))  # (name, U index, source R index)
const KERNELS = (:exponential, :wizard_hat)

# --------------------------------------------------------------------------
# Settings

"""
    field_params(cfg)

Field settings from the `[field]` section, as a NamedTuple:
- `kernels`: kernel of each connection (EE, EI, IE, II): `"exponential"` or
  `"wizard_hat"`; set all with `kernel = ...` or one with `kernelEI = ...`
- `sigmas`: spatial scales `sigmaEE … sigmaII`
- `c`: axonal conduction speed (`inf` = no delays)
- `ks`: wavenumbers to test, `0:k_max` with `n_k` points, or the modes
  2πn/L of a ring if `domain_length = L > 0`
"""
function field_params(cfg)
    f = get(cfg, "field", Dict{String,Any}())
    kdef = get(f, "kernel", "exponential")
    kernels = Tuple(Symbol(get(f, "kernel" * String(n), kdef)) for (n, _, _) in CONNECTIONS)
    for k in kernels
        k in KERNELS || error("Unknown kernel '$k'. Known: $(join(KERNELS, ", "))")
    end
    sigmas = Tuple(Float64(get(f, "sigma" * String(n), 1.0)) for (n, _, _) in CONNECTIONS)
    c = Float64(get(f, "c", Inf))
    kmax = Float64(get(f, "k_max", 5.0 / minimum(sigmas)))
    L = Float64(get(f, "domain_length", 0.0))
    ks = L > 0 ? [2π * m / L for m in 0:floor(Int, kmax * L / 2π)] :
                 collect(range(0.0, kmax, length = Int(get(f, "n_k", 200))))
    return (; kernels, sigmas, c, ks)
end

# --------------------------------------------------------------------------
# Kernels as transfer functions in λ

_pmul(a, b) = [sum(a[i] * b[n - i + 1] for i in max(1, n - length(b) + 1):min(n, length(a))) for n in 1:length(a)+length(b)-1]
function _padd(a, b)
    n = max(length(a), length(b))
    return [(i <= length(a) ? a[i] : 0.0) + (i <= length(b) ? b[i] : 0.0) for i in 1:n]
end

"Total weight ∫w dx = Ŵ(0, 0) of a kernel: 1 for exponential, 0 for the balanced wizard hat."
kernel_weight(kind::Symbol) = kind == :exponential ? 1.0 : 0.0

"""
    kernel_transfer(kind, σ, c, k)

Ŵ(k, λ) as a rational function of λ: returns `(N, D)`, coefficient vectors
in ascending powers of λ, or a plain number when there are no delays
(`c = Inf`).
"""
function kernel_transfer(kind::Symbol, σ, c, k)
    q = σ * k
    if isinf(c)
        B = 1.0
        return kind == :exponential ? B / (B^2 + q^2) :
               2(B^2 - q^2) / (B^2 + q^2)^2 - 2B / (B^2 + q^2)
    end
    B = [1.0, σ / c]                 # B = 1 + σλ/c
    Bq = _padd(_pmul(B, B), [q^2])   # B² + q²
    if kind == :exponential
        return (B, Bq)
    else
        N = _padd(2 .* _padd(_pmul(B, B), [-q^2]), -2 .* _pmul(B, Bq))
        return (N, _pmul(Bq, Bq))
    end
end

"""
    realize(N, D)

State-space form (A, b, c) of the strictly proper transfer function N(λ)/D(λ)
(controllable canonical form): ż = A z + b·input, output = c·z.
"""
function realize(N, D)
    D = copy(D)
    while abs(D[end]) == 0
        pop!(D)
    end
    n = length(D) - 1
    lead = D[end]
    d = D ./ lead
    num = N ./ lead
    count(!iszero, num[n+1:end]) == 0 || error("transfer function is not strictly proper")
    A = zeros(n, n)
    for i in 1:n-1
        A[i, i+1] = 1.0
    end
    A[n, :] .= -d[1:n]
    b = zeros(n); b[n] = 1.0
    cvec = zeros(n); cvec[1:min(n, length(num))] .= num[1:min(n, length(num))]
    return A, b, cvec
end

# --------------------------------------------------------------------------
# Steady states and spectrum

"""
    field_steady_states(p, f)

Spatially homogeneous steady states of the field model. They solve the
point model with each κ_AB scaled by the kernel's total weight
(1 exponential, 0 wizard hat); in the returned 12-entry states
U_AB = weight × R_B.
"""
function field_steady_states(p, f)
    w = map(kernel_weight, f.kernels)
    peff = merge(p, (kappaEE = p.kappaEE * w[1], kappaEI = p.kappaEI * w[2],
                     kappaIE = p.kappaIE * w[3], kappaII = p.kappaII * w[4]))
    states = find_equilibria(peff)
    for u in states, (j, (_, iU, iR)) in enumerate(CONNECTIONS)
        u[iU] = w[j] * u[iR]
    end
    return states
end

"""
    field_matrix(u, p, f, k)

Linearisation of the field model about the homogeneous steady state `u` for
perturbations with wavenumber k. Its eigenvalues are exactly the solutions λ
of the characteristic equation at that k, delays included. Size: 4 (R, V of
each population) + 4 with extracellular K⁺ (K diffuses with coefficient A4)
+ per connection (kernel states + U, P).
"""
function field_matrix(u, p, f, k)
    J = point_jacobian(u, p)            # R, V rows and their U dependence
    tfs = [kernel_transfer(f.kernels[j], f.sigmas[j], f.c, k) for j in 1:4]
    nz = [tf isa Number ? 0 : length(tf[2]) - 1 for tf in tfs]
    nk = length(u) - 12                 # extra K⁺ states: 1 (analytical), 4 (thesis), else 0
    N = 4 + nk + sum(nz) + 8
    M = zeros(N, N)
    M[1:4, 1:4] .= J[1:4, 1:4]
    if nk > 0
        # K (and η_E, η_I, κv_I for the thesis model) sit at 5:4+nk; K diffuses: K̇ ∋ d ∇²K → -d k²
        ks_ = 5:4+nk
        M[1:4, ks_] .= J[1:4, 13:12+nk]
        M[ks_, 1:4] .= J[13:12+nk, 1:4]
        M[ks_, ks_] .= J[13:12+nk, 13:12+nk]
        M[5, 5] -= k_diffusion(p) * k^2
    end
    off = 4 + nk
    for (j, (name, iU, iR)) in enumerate(CONNECTIONS)
        α = getproperty(p, Symbol("alpha", name))
        z = off+1:off+nz[j]
        U, P = off + nz[j] + 1, off + nz[j] + 2
        M[1:4, U] .= J[1:4, iU]
        M[U, P] = 1.0
        M[P, U] = -α^2
        M[P, P] = -2α
        if nz[j] == 0
            M[P, iR] += α^2 * tfs[j]
        else
            A, b, cvec = realize(tfs[j]...)
            M[z, z] .= A
            M[z, iR] .+= b
            M[P, z] .+= α^2 .* cvec
        end
        off = P
    end
    return M
end

"""
    dispersion(u, p, f; ks = f.ks)

Leading eigenvalue (largest real part) at each wavenumber in `ks`.
Returns a vector of complex numbers, the "dispersion curve" λ(k).
"""
dispersion(u, p, f; ks = f.ks) = [begin
        λ = eigvals(field_matrix(u, p, f, k))
        λ[argmax(real.(λ))]
    end for k in ks]

"""
    unstable_modes(ks, λs)

Every unstable band of a dispersion curve: the local maxima of Re λ(k) with
Re λ > 0, each as a [`Probe`](@ref) (type `:real`, `:hopf`, `:turing` or
`:turing_hopf`). Empty if the steady state is stable.
"""
function unstable_modes(ks, λs)
    g = real.(λs)
    out = Probe[]
    for i in eachindex(g)
        g[i] > 0 || continue
        left = i == 1 || g[i] >= g[i-1]
        right = i == length(g) || g[i] >= g[i+1]
        (left && right) || continue
        push!(out, Probe(g[i], _mode_type(ks, i, λs[i]), abs(imag(λs[i])), ks[i]))
    end
    return out
end

"""
    _mode_type(ks, i, λ)

Type of the mode at wavenumber `ks[i]` with eigenvalue `λ`: `:real` / `:hopf`
at k = 0, `:turing` / `:turing_hopf` at 0 < k < k_max, and `:short_wave`
when the growth is largest at the top of the k range. A short-wave
instability means the mode keeps growing as k → ∞, typically because the
local (gap-junction) dynamics are unstable on their own and the kernel no
longer couples neighbours at short wavelengths: there is no preferred
pattern size, and simulations will show grid-scale structure.
"""
function _mode_type(ks, i, λ)
    k, cplx = ks[i], _is_complex(λ)
    k == 0 && return cplx ? :hopf : :real
    (i == length(ks) && length(ks) > 1) && return :short_wave
    return cplx ? :turing_hopf : :turing
end

"Field-level probe: the fastest-growing mode over all wavenumbers."
function field_probe(u, p, f)
    λs = dispersion(u, p, f)
    i = argmax(real.(λs))
    return Probe(real(λs[i]), _mode_type(f.ks, i, λs[i]), abs(imag(λs[i])), f.ks[i])
end

"[`Level`](@ref) for the field model with settings `f`, for use with [`locate_events`](@ref)."
field_level(f) = Level(:field, p -> field_steady_states(p, f), (u, p) -> field_probe(u, p, f))

"""
    regime(p; f = nothing)

Classify a parameter set. Returns a NamedTuple with the number of
(homogeneous) steady states, how many are stable, and `label`, a short
string such as "stable", "bistable", "hopf", "turing", "turing_hopf",
"turing+hopf" (the unstable mode types of the least unstable state,
joined), or "none" if there is no steady state. With `f = nothing` the
point model is used (only "real"/"hopf" modes).
"""
function regime(p; f = nothing)
    states = isnothing(f) ? find_equilibria(p) : field_steady_states(p, f)
    isempty(states) && return (n_states = 0, n_stable = 0, label = "none", growth = NaN, ω = NaN, k = NaN)
    modes = map(states) do u
        if isnothing(f)
            pr = mass_probe(u, p)
            pr.growth > 0 ? [pr] : Probe[]
        else
            unstable_modes(f.ks, dispersion(u, p, f))
        end
    end
    n_stable = count(isempty, modes)
    if n_stable >= 2
        label = "bistable"
    elseif n_stable == 1
        label = length(states) == 1 ? "stable" : "stable+unstable"
    else
        # least unstable state decides the label
        j = argmin([maximum(m.growth for m in ms) for ms in modes])
        label = join(sort(unique(string.(getfield.(modes[j], :type)))), "+")
    end
    top = isempty(modes) || all(isempty, modes) ? nothing :
          argmax(m -> m.growth, reduce(vcat, modes))
    return (n_states = length(states), n_stable, label,
            growth = isnothing(top) ? 0.0 : top.growth,
            ω = isnothing(top) ? 0.0 : top.ω, k = isnothing(top) ? 0.0 : top.k)
end
