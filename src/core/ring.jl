# ring.jl
# Model-agnostic: a periodic 1D grid with a real Fourier basis, for
# pseudo-spectral field simulations.

"""
    RingGrid

Periodic grid of `N` points (N even) on a ring of length `L`: positions `x`,
synthesis matrix `S` (column j = basis function j on the grid: 1, then
cos/sin pairs, then the Nyquist cosine), its inverse `T` (grid → Fourier
coefficients) and the wavenumber `kcol[j]` of each column.
"""
struct RingGrid
    L::Float64
    N::Int
    x::Vector{Float64}
    S::Matrix{Float64}
    T::Matrix{Float64}
    kcol::Vector{Float64}
end

function RingGrid(L, N)
    iseven(N) || error("n_x must be even, got $N")
    x = collect(0:N-1) .* (L / N)
    S = zeros(N, N)
    kcol = zeros(N)
    S[:, 1] .= 1.0
    for m in 1:N÷2-1
        k = 2π * m / L
        S[:, 2m] .= cos.(k .* x)
        S[:, 2m+1] .= sin.(k .* x)
        kcol[2m] = kcol[2m+1] = k
    end
    S[:, N] .= cos.((π * N / L) .* x)
    kcol[N] = π * N / L
    return RingGrid(Float64(L), N, x, S, inv(S), kcol)
end

"Columns of mode m: `(cos column, sin column)`; the sin column is 0 for m = 0."
mode_columns(g::RingGrid, m) = m == 0 ? (1, 0) : (2m, 2m + 1)
