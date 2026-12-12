# simulate_field.jl
# Time simulation of the E–I neural FIELD model on a ring (periodic 1D
# domain), with the same kernels, delays and parameters as the stability
# analysis in field.jl (`make simfield`).
#
# Method (pseudo-spectral, exact in the linear part):
# - R and V of both populations live on a grid x_j = jL/N.
# - Each synaptic drive Ψ_AB = w_AB ⊗ R_B (with delays) is LINEAR in R_B, so
#   it is computed mode by mode in a real Fourier basis
#   {1, cos(k_m x), sin(k_m x)}, k_m = 2πm/L. For mode k, Ŵ(k, λ) is the
#   same rational function as in field.jl, realised as ż = A(k) z + b R̂_B,
#   Ψ̂ = c(k)·z (no delays: Ψ̂ = Ŵ(k) R̂_B). The cos and sin parts of a mode
#   obey the same equations, because Ŵ depends on k only through k².
# - U_AB, P_AB (the second-order synapse) are also kept per mode, and U is
#   brought back to the grid for the nonlinear R, V equations, which reuse
#   point_rhs! at every grid point (so current/conductance synapses and any
#   future local terms are shared with the mass model).
# Linearising this system about a homogeneous state gives exactly
# field_matrix(u, p, f, k_m) for every ring mode, so growth rates measured
# in a simulation can be compared directly with the dispersion relation.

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

# One synaptic connection, per Fourier column: either a plain transfer W
# (no delays, nz = 0) or a realisation (A, c) with input vector e_nz.
struct FieldConn
    src::Int                 # 1 = R_E, 2 = R_I
    α::Float64
    nz::Int
    W::Vector{Float64}       # nz = 0
    A::Array{Float64,3}      # nz × nz × N
    cv::Matrix{Float64}      # nz × N
    zoff::Int
    Uoff::Int
    Poff::Int
end

"""
    FieldRHS

Callable right-hand side `(du, u, _, t)` of the ring field model, with its
grid, connections and work buffers. Build it with [`field_rhs`](@ref).
State layout: `[R_E(x); V_E(x); R_I(x); V_I(x)]` (4N grid values), then per
connection EE, EI, IE, II: kernel states z (nz × N, mode-major), Û (N), P̂ (N)
as Fourier coefficients.
"""
struct FieldRHS{P}
    p::P
    g::RingGrid
    conns::Vector{FieldConn}
    len::Int
    Rhat::Matrix{Float64}
    Ureal::Matrix{Float64}
    psi::Vector{Float64}
    loc::Vector{Float64}
    dloc::Vector{Float64}
end

"""
    field_rhs(p, f, g::RingGrid)

Right-hand side of the field model on ring grid `g`, for model parameters
`p` and field settings `f` ([`field_params`](@ref)).
"""
function field_rhs(p, f, g::RingGrid)
    get(p, :potassium, false) && error("Field time simulation does not support the potassium module yet")
    N = g.N
    conns = FieldConn[]
    off = 4N
    for (j, (name, _, iR)) in enumerate(CONNECTIONS)
        α = getproperty(p, Symbol("alpha", name))
        tfs = [kernel_transfer(f.kernels[j], f.sigmas[j], f.c, k) for k in g.kcol]
        if tfs[1] isa Number
            nz = 0
            W, A, cv = Float64.(tfs), zeros(0, 0, N), zeros(0, N)
        else
            A1, _, _ = realize(tfs[1]...)
            nz = size(A1, 1)
            W, A, cv = zeros(N), zeros(nz, nz, N), zeros(nz, N)
            for m in 1:N
                Am, b, c = realize(tfs[m]...)
                b == [zeros(nz - 1); 1.0] || error("unexpected realisation")
                A[:, :, m] .= Am
                cv[:, m] .= c
            end
        end
        push!(conns, FieldConn(iR == 1 ? 1 : 2, α, nz, W, A, cv, off, off + nz * N, off + nz * N + N))
        off += nz * N + 2N
    end
    return FieldRHS(p, g, conns, off, zeros(N, 2), zeros(N, 4), zeros(N), zeros(12), zeros(12))
end

function (F::FieldRHS)(du, u, _, t)
    N = F.g.N
    mul!(view(F.Rhat, :, 1), F.g.T, view(u, 1:N))
    mul!(view(F.Rhat, :, 2), F.g.T, view(u, 2N+1:3N))
    @inbounds for (j, c) in enumerate(F.conns)
        nz = c.nz
        for m in 1:N
            s = F.Rhat[m, c.src]
            if nz == 0
                F.psi[m] = c.W[m] * s
            else
                base = c.zoff + (m - 1) * nz
                acc = 0.0
                for r in 1:nz
                    d = 0.0
                    for q in 1:nz
                        d += c.A[r, q, m] * u[base+q]
                    end
                    du[base+r] = d
                    acc += c.cv[r, m] * u[base+r]
                end
                du[base+nz] += s
                F.psi[m] = acc
            end
            U, P = u[c.Uoff+m], u[c.Poff+m]
            du[c.Uoff+m] = P
            du[c.Poff+m] = c.α^2 * (F.psi[m] - U) - 2c.α * P
        end
        mul!(view(F.Ureal, :, j), F.g.S, view(u, c.Uoff+1:c.Uoff+N))
    end
    loc, dl = F.loc, F.dloc
    @inbounds for i in 1:N
        loc[1], loc[2], loc[3], loc[4] = u[i], u[N+i], u[2N+i], u[3N+i]
        loc[5], loc[7], loc[9], loc[11] = F.Ureal[i, 1], F.Ureal[i, 2], F.Ureal[i, 3], F.Ureal[i, 4]
        point_rhs!(dl, loc, F.p)
        du[i], du[N+i], du[2N+i], du[3N+i] = dl[1], dl[2], dl[3], dl[4]
    end
    return du
end

"""
    equilibrate_synapses!(y, F)

Set the synaptic states (z, Û, P̂) of every connection to their equilibrium
for the current rate fields R_E(x), R_I(x) in `y`, so a simulation starts
without an artificial synaptic transient.
"""
function equilibrate_synapses!(y, F::FieldRHS)
    N = F.g.N
    Rh = hcat(F.g.T * y[1:N], F.g.T * y[2N+1:3N])
    for c in F.conns, m in 1:N
        s = Rh[m, c.src]
        if c.nz == 0
            ψ = c.W[m] * s
        else
            b = zeros(c.nz); b[end] = s
            z = -(c.A[:, :, m] \ b)
            y[c.zoff+(m-1)*c.nz+1:c.zoff+m*c.nz] .= z
            ψ = sum(c.cv[:, m] .* z)
        end
        y[c.Uoff+m] = ψ
        y[c.Poff+m] = 0.0
    end
    return y
end

"""
    homogeneous_field_state(F, u)

Full field state for the homogeneous steady state `u` (12 entries, from
[`field_steady_states`](@ref)).
"""
function homogeneous_field_state(F::FieldRHS, u)
    N = F.g.N
    y = zeros(F.len)
    for i in 1:4
        y[(i-1)*N+1:i*N] .= u[i]
    end
    return equilibrate_synapses!(y, F)
end

"""
    add_field_mode!(y, F, v, m, a)

Add `a·Re(v e^{i k_m x})` to the field state `y`, where `v` is an
eigenvector of [`field_matrix`](@ref) at k_m = 2πm/L (layout: R_E, V_E,
R_I, V_I, then per connection z, U, P). This is the initial condition that
excites exactly that linear mode.
"""
function add_field_mode!(y, F::FieldRHS, v, m, a)
    g, N = F.g, F.g.N
    cc, sc = mode_columns(g, m)
    shape_c = g.S[:, cc]
    shape_s = sc == 0 ? zeros(N) : g.S[:, sc]
    for i in 1:4
        y[(i-1)*N+1:i*N] .+= a .* (real(v[i]) .* shape_c .- imag(v[i]) .* shape_s)
    end
    off = 4
    for c in F.conns
        for r in 1:c.nz
            y[c.zoff+(cc-1)*c.nz+r] += a * real(v[off+r])
            sc == 0 || (y[c.zoff+(sc-1)*c.nz+r] -= a * imag(v[off+r]))
        end
        for (blk, idx) in ((c.Uoff, off + c.nz + 1), (c.Poff, off + c.nz + 2))
            y[blk+cc] += a * real(v[idx])
            sc == 0 || (y[blk+sc] -= a * imag(v[idx]))
        end
        off += c.nz + 2
    end
    return y
end

"""
    field_sim_settings(cfg)

Settings of `make simfield` from `[simulate_field]` (falling back to
`[simulate]` for `which_state`): see docs/parameters.md.
"""
field_sim_settings(cfg) = merge(Dict{String,Any}("which_state" => get(get(cfg, "simulate", Dict()), "which_state", 1)),
                                get(cfg, "simulate_field", Dict{String,Any}()))

"""
    choose_ring(u, p, f, sc)

Ring length L, grid size N and target mode number m for a field simulation
from the settings `sc`. `k = "critical"` targets the fastest-growing mode
(of the dispersion relation at this steady state); a number targets the
nearest ring mode. If `domain_length` is 0, L is chosen so that the target
wavenumber fits exactly `n_wavelengths` times (for k = 0: `n_wavelengths`
× 2π × the largest σ). `n_x = "auto"` gives a spacing ≤ smallest σ / 2. Returns `(L, N, m)`.
"""
function choose_ring(u, p, f, sc)
    nx = get(sc, "n_x", "auto")
    ktarget = get(sc, "k", "critical")
    nw = Float64(get(sc, "n_wavelengths", 6))
    L = Float64(get(sc, "domain_length", 0.0))
    if L <= 0
        kc = ktarget isa Number ? Float64(ktarget) : begin
            λs = dispersion(u, p, f)
            f.ks[argmax(real.(λs))]
        end
        L = kc > 0 ? nw * 2π / kc : nw * 2π * maximum(f.sigmas)
    end
    N = nx isa Number ? Int(nx) : max(64, 2 * ceil(Int, L / minimum(f.sigmas)))   # auto: dx ≤ σ_min / 2
    mmax = N ÷ 2 - 1
    if ktarget isa Number
        m = clamp(round(Int, ktarget * L / 2π), 0, mmax)
        abs(2π * m / L - ktarget) > 1e-9 * (1 + ktarget) &&
            println("k = $ktarget is not a mode of this ring; using the nearest, k = $(round(2π * m / L, sigdigits = 5))")
    else
        ks = [2π * j / L for j in 0:mmax]
        λs = dispersion(u, p, f; ks)
        m = argmax(real.(λs)) - 1
    end
    dx = L / N
    dx > 0.51 * minimum(f.sigmas) && @warn "Grid spacing $(round(dx, sigdigits = 3)) is coarse compared with the smallest σ = $(minimum(f.sigmas)); raise n_x"
    return L, N, m
end

"""
    simulate_field(p, f, sc; state = nothing)

Simulate the field model. Chooses the homogeneous steady state (`state` if
given, else `which_state`), the ring and the target mode ([`choose_ring`](@ref)),
perturbs according to `perturb`:

- `"eigenvector"` (default): `amplitude`·Re(v e^{ikx}) with v the leading
  eigenvector of the field linearisation at the target k (largest R/V entry
  = 1), i.e. exactly the mode the dispersion relation predicts
- `"cos"`: R_E, R_I → R (1 + a cos kx), synapses equilibrated
- `"random"`: R_E, R_I → R (1 + a ξ(x)), ξ ~ N(0,1) per grid point
- `"none"`

and integrates to `t_end`. Returns a NamedTuple with the solution `sol`
(R_E and R_I on the grid only), grid `g`, steady state `u`, target mode
`m`, `k`, predicted eigenvalue `λ` and the settings used.
"""
function simulate_field(p, f, sc; state = nothing)
    if isnothing(state)
        states = field_steady_states(p, f)
        isempty(states) && error("No homogeneous steady state for these parameters")
        probes = [field_probe(u, p, f) for u in states]
        describe_states(states, probes)
        i = pick_state(states, probes, get(sc, "which_state", 1))
        println("Using steady state $i")
        state = states[i]
    end
    u = state
    L, N, m = choose_ring(u, p, f, sc)
    g = RingGrid(L, N)
    F = field_rhs(p, f, g)
    k = 2π * m / L
    λ, v = leading_mode(field_matrix(u, p, f, k))
    kind, a, seed = perturb_settings(sc; default = "eigenvector")
    @printf("Ring L = %.4g, %d points; target mode m = %d, k = %.4g (wavelength %.4g)\n",
            L, N, m, k, k > 0 ? 2π / k : Inf)
    @printf("Predicted at this k: λ = %.5g %+.5gi\n", real(λ), imag(λ))
    println("Perturbation: $kind, amplitude $a")
    y0 = homogeneous_field_state(F, u)
    if kind == "eigenvector"
        add_field_mode!(y0, F, v, m, a)
    elseif kind in ("cos", "random")
        shape = kind == "cos" ? g.S[:, mode_columns(g, m)[1]] : randn(Random.MersenneTwister(seed), N)
        y0[1:N] .*= 1 .+ a .* shape
        y0[2N+1:3N] .*= 1 .+ a .* shape
        equilibrate_synapses!(y0, F)
    elseif kind != "none"
        error("simulate_field.perturb must be \"eigenvector\", \"cos\", \"random\" or \"none\", got \"$kind\"")
    end
    y0[1:N] .= max.(y0[1:N], 1e-12)
    y0[2N+1:3N] .= max.(y0[2N+1:3N], 1e-12)
    t_end = Float64(get(sc, "t_end", 500.0))
    prob = ODE.ODEProblem(F, y0, (0.0, t_end))
    sol = ODE.solve(prob, ODE.Tsit5(); saveat = Float64(get(sc, "save_every", 0.5)),
                    save_idxs = vcat(1:N, 2N+1:3N), abstol = 1e-9, reltol = 1e-7)
    return (; sol, g, u, m, k, λ, kind, amplitude = a, F)
end

"""
    measured_growth(res)

Growth rate of the target mode measured from a simulation (fit of log
amplitude of that mode in R_E over the linear phase: amplitude below 20×
its start and t ≤ t_end/2), for comparison with the predicted Re λ. For
the k = 0 mode the envelope (peaks) of the spatial mean's deviation is
fitted instead. NaN if there are too few points.
"""
function measured_growth(res)
    g, N = res.g, res.g.N
    t = res.sol.t
    if res.m == 0
        # bulk mode: envelope of the deviation of the spatial mean, from its peaks
        d = [abs(sum(view(y, 1:N)) / N - res.u[1]) for y in res.sol.u]
        pk = [i for i in 2:length(d)-1 if d[i] >= d[i-1] && d[i] >= d[i+1] && d[i] > 0]
        abs(imag(res.λ)) < 1e-9 && (pk = collect(eachindex(d))[d .> 0])
        amp, tt = d[pk], t[pk]
    else
        cc, sc = mode_columns(g, res.m)
        amp = [begin
            ch = g.T * view(y, 1:N)
            hypot(ch[cc], ch[sc])
        end for y in res.sol.u]
        tt = t
    end
    (isempty(amp) || amp[1] <= 0) && return NaN
    idx = findall(i -> 0 < amp[i] < 20amp[1] && tt[i] <= t[end] / 2, eachindex(tt))
    length(idx) < 5 && return NaN
    x, ly = tt[idx], log.(amp[idx])
    xm, lm = sum(x) / length(x), sum(ly) / length(ly)
    return sum((x .- xm) .* (ly .- lm)) / sum((x .- xm) .^ 2)
end

"""
    classify_field_run(res)

What the end of a field simulation looks like: returns `(label, k_dom)`
with label "homogeneous steady", "bulk oscillation", "static pattern" or
"waves" (spatial pattern changing in time), and the dominant wavenumber of
the final R_E profile.
"""
function classify_field_run(res)
    g, N = res.g, res.g.N
    ys = res.sol.u
    n = length(ys)
    w = max(1, n - max(2, n ÷ 5)):n
    REfin = ys[end][1:N]
    μ = sum(REfin) / N
    spread = maximum(REfin) - minimum(REfin)
    ch = g.T * REfin
    pw = [m == 0 ? 0.0 : hypot(ch[mode_columns(g, m)[1]], ch[mode_columns(g, m)[2]]) for m in 0:N÷2-1]
    kdom = 2π * (argmax(pw) - 1) / g.L
    means = [sum(view(y, 1:N)) / N for y in ys[w]]
    tvar = maximum(means) - minimum(means)
    R0 = ys[1][1:N]
    # size of the initial kick, in R_E (spatial spread, or deviation of the mean for k = 0)
    s0 = max(maximum(R0) - minimum(R0), abs(sum(R0) / N - res.u[1]), 1e-300)
    tol = 1e-8 * (1 + abs(μ))
    dev = max(spread, abs(μ - res.u[1]), tvar)
    dev < max(tol, 0.5s0) && return ("decayed to homogeneous steady state", 0.0)
    kdom = spread > 1e-3 * max(dev, tol) ? kdom : 0.0
    dev < 20s0 && return ("still near onset: raise t_end", kdom)
    if spread < 1e-3 * dev
        return (tvar < 1e-3 * dev ? "new homogeneous steady state" : "bulk oscillation", 0.0)
    end
    change = maximum(maximum(abs.(view(y, 1:N) .- REfin)) for y in ys[w])
    return (change < 1e-3 * spread ? "static pattern" : "waves", kdom)
end

"""
    save_field_run(res, dir; title = "")

Save a field simulation: spacetime.png (R_E and R_I over x and t, final
profiles, mean R_E), spacetime_RE.csv (first row x, then t followed by R_E
on the grid) and summary.txt. Returns the summary NamedTuple.
"""
function save_field_run(res, dir; title = "")
    g, N = res.g, res.g.N
    t = res.sol.t
    RE = reduce(hcat, [y[1:N] for y in res.sol.u])
    RI = reduce(hcat, [y[N+1:2N] for y in res.sol.u])
    growth = measured_growth(res)
    label, kdom = classify_field_run(res)
    @printf("Measured growth of the target mode: %s (predicted %.4g)\n",
            isnan(growth) ? "n/a" : @sprintf("%.4g", growth), real(res.λ))
    @printf("End state: %s%s\n", label, kdom > 0 ? @sprintf(", dominant k = %.4g", kdom) : "")
    h1 = heatmap(g.x, t, RE', xlabel = "x", ylabel = "t", title = "R_E(x, t)", c = :viridis)
    h2 = heatmap(g.x, t, RI', xlabel = "x", ylabel = "t", title = "R_I(x, t)", c = :viridis)
    p3 = plot(g.x, [RE[:, end] RI[:, end]], label = ["R_E" "R_I"], xlabel = "x", title = "final profile")
    p4 = plot(t, vec(sum(RE, dims = 1)) ./ N, xlabel = "t", ylabel = "mean R_E", label = "", title = "spatial mean")
    savefig(plot(h1, h2, p3, p4, layout = (2, 2), size = (1100, 800), plot_title = title), joinpath(dir, "spacetime.png"))
    open(joinpath(dir, "spacetime_RE.csv"), "w") do io
        println(io, "t\\x,", join((@sprintf("%.6g", x) for x in g.x), ","))
        for (i, ti) in enumerate(t)
            println(io, @sprintf("%.6g", ti), ",", join((@sprintf("%.8g", r) for r in RE[:, i]), ","))
        end
    end
    summary = (; label, k_dom = kdom, k_target = res.k, lambda_re = real(res.λ), lambda_im = imag(res.λ),
               growth_measured = growth, L = g.L, N, perturb = res.kind, amplitude = res.amplitude)
    open(joinpath(dir, "summary.txt"), "w") do io
        for (key, val) in pairs(summary)
            println(io, key, " = ", val)
        end
    end
    return summary
end

"""
    run_field_simulation(cfg)

`make simfield`: simulate the field model with [model], [field] and
[simulate_field] from `cfg`; saves results in results/<name>/sim_field/.
"""
function run_field_simulation(cfg)
    p = model_params(cfg)
    f = field_params(cfg)
    sc = field_sim_settings(cfg)
    fL = Float64(get(get(cfg, "field", Dict()), "domain_length", 0.0))
    fL > 0 && !haskey(sc, "domain_length") && (sc["domain_length"] = fL)
    res = simulate_field(p, f, sc)
    dir = results_dir(cfg, "sim_field")
    summary = save_field_run(res, dir)
    println("Saved results in ", dir)
    return res, summary
end
