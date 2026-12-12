# kernels.jl
# Model-agnostic: spatial connectivity kernels with axonal delays, written
# as transfer functions in λ, and their state-space realisation.
#
# A neural field drive Ψ(x,t) = ∫ w(x - y) R(y, t - |x - y|/c) dy seen by a
# perturbation e^{λt + ikx} is Ŵ(k, λ) R, with
#   Ŵ(k, λ) = ∫ w(x) e^{-λ|x|/c} e^{-ikx} dx.
# For the kernels below Ŵ is a RATIONAL function of λ (the fact behind the
# brain-wave PDE form), so it can be realised as a small linear system
#   ż = A z + b R,   Ψ = c·z      (controllable canonical form).
# Any field model can then get its exact spectrum at each k as the
# eigenvalues of one finite matrix (see field_matrix in model/field.jl).
#
# Kernels (scale σ, written in terms of B = 1 + σλ/c and q = σk):
#   exponential  w = e^{-|x|/σ}/(2σ)              Ŵ = B / (B² + q²)                     ∫w = 1
#   wizard_hat   w = (|x|/σ - 1) e^{-|x|/σ}/σ     Ŵ = 2(B²-q²)/(B²+q²)² - 2B/(B²+q²)   ∫w = 0
# With c = inf (no delays) B = 1 and Ŵ is just a number for each k.

"Kernel shapes known to [`kernel_transfer`](@ref)."
const KERNELS = (:exponential, :wizard_hat)

# Polynomials are coefficient vectors in ascending powers of λ.
"Product of two polynomials (coefficient vectors, ascending powers)."
poly_mul(a, b) = [sum(a[i] * b[n - i + 1] for i in max(1, n - length(b) + 1):min(n, length(a)))
                  for n in 1:length(a)+length(b)-1]

"Sum of two polynomials (coefficient vectors, ascending powers)."
function poly_add(a, b)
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
    Bq = poly_add(poly_mul(B, B), [q^2])   # B² + q²
    if kind == :exponential
        return (B, Bq)
    else
        N = poly_add(2 .* poly_add(poly_mul(B, B), [-q^2]), -2 .* poly_mul(B, Bq))
        return (N, poly_mul(Bq, Bq))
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
