# field.jl
# The E–I neural FIELD model: settings, homogeneous steady states and the
# exact linearisation at each wavenumber k, delays included.
#
# The synaptic drive onto A from B is
#   Ψ_AB(x,t) = ∫ w_AB(x - y) R_B(y, t - |x - y|/c) dy,
#   (1 + α_AB⁻¹ ∂t)² U_AB = Ψ_AB.
# Each kernel is realised as a small linear system (core/kernels.jl), so for
# each k the full spectrum is the eigenvalues of one finite matrix: no root
# finding, no missed roots, and no time derivatives of R.
#
# Checked against an independent Python version: at k = 0 with no delays
# the spectrum equals the point model's; the realisation reproduces Ŵ(k, λ)
# at complex λ; and the 1-population wizard-hat model of Byrne et al. (2022)
# Fig 8 (c = 0.11) has its Turing–Hopf onset at κv ≈ 0.85 with k ≈ 1.75.

"Synaptic connections as (name, index of U_AB in the state, index of the source rate R_B)."
const CONNECTIONS = ((:EE, 5, 1), (:EI, 7, 3), (:IE, 9, 1), (:II, 11, 3))  # (name, U index, source R index)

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
    transfers = [kernel_transfer(f.kernels[j], f.sigmas[j], f.c, k) for j in 1:4]
    n_kernel_states = [tf isa Number ? 0 : length(tf[2]) - 1 for tf in transfers]
    n_potassium = length(u) - 12        # extra K⁺ states: 1 (analytical), 4 (thesis), else 0
    N = 4 + n_potassium + sum(n_kernel_states) + 8
    M = zeros(N, N)
    M[1:4, 1:4] .= J[1:4, 1:4]
    if n_potassium > 0
        # K (and η_E, η_I, κv_I for the thesis model) sit at 5:4+n_potassium;
        # K diffuses: K̇ ∋ d ∇²K → -d k²
        rows_K = 5:4+n_potassium
        point_K = 13:12+n_potassium
        M[1:4, rows_K] .= J[1:4, point_K]
        M[rows_K, 1:4] .= J[point_K, 1:4]
        M[rows_K, rows_K] .= J[point_K, point_K]
        M[5, 5] -= k_diffusion(p) * k^2
    end
    offset = 4 + n_potassium
    for (j, (name, iU, iR)) in enumerate(CONNECTIONS)
        α = getproperty(p, Symbol("alpha", name))
        nz = n_kernel_states[j]
        kernel_rows = offset+1:offset+nz
        U, P = offset + nz + 1, offset + nz + 2
        M[1:4, U] .= J[1:4, iU]
        M[U, P] = 1.0
        M[P, U] = -α^2
        M[P, P] = -2α
        if nz == 0
            M[P, iR] += α^2 * transfers[j]          # no delays: Ψ = Ŵ(k) R_B
        else
            A, b, c = realize(transfers[j]...)      # ż = A z + b R_B, Ψ = c·z
            M[kernel_rows, kernel_rows] .= A
            M[kernel_rows, iR] .+= b
            M[P, kernel_rows] .+= α^2 .* c
        end
        offset = P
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
