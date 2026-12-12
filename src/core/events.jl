# events.jl
# Model-agnostic: fast, continuation-free location of bifurcations along one
# parameter, using steady states plus eigenvalues only. A model supplies a
# `Level` (how to find steady states and probe their stability, see
# model/levels.jl) and `track_state` (which state at the next parameter value
# continues a given one). Used by the sensitivity scan, parameter sampling,
# field onset curves and the pipeline, where running BifurcationKit
# thousands of times would be too slow.

"""
    Probe

What is measured at a steady state to decide its stability:
`growth` (largest real part, over all k for the field), the mode `type`,
its frequency `ω` and wavenumber `k`. Mode types:

- `:real`: k = 0, real eigenvalue (fold / branch point of the homogeneous state)
- `:hopf`: k = 0, complex pair (bulk oscillation)
- `:turing`: k > 0, real (static spatial pattern)
- `:turing_hopf`: k > 0, complex (travelling or standing waves)
- `:short_wave`: fastest growth at the top of the k range (see [`mode_type`](@ref))
"""
struct Probe
    growth::Float64
    type::Symbol
    ω::Float64
    k::Float64
end

"True if eigenvalue `λ` has a non-negligible imaginary part (an oscillatory mode)."
is_oscillatory(λ) = abs(imag(λ)) > 1e-7 * (1 + abs(λ))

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
        push!(out, Probe(g[i], mode_type(ks, i, λs[i]), abs(imag(λs[i])), ks[i]))
    end
    return out
end

"""
    mode_type(ks, i, λ)

Type of the mode at wavenumber `ks[i]` with eigenvalue `λ`: `:real` / `:hopf`
at k = 0, `:turing` / `:turing_hopf` at 0 < k < k_max, and `:short_wave`
when the growth is largest at the top of the k range. A short-wave
instability means the mode keeps growing as k → ∞, typically because the
local (gap-junction) dynamics are unstable on their own and the kernel no
longer couples neighbours at short wavelengths: there is no preferred
pattern size, and simulations will show grid-scale structure.
"""
function mode_type(ks, i, λ)
    k, cplx = ks[i], is_oscillatory(λ)
    k == 0 && return cplx ? :hopf : :real
    (i == length(ks) && length(ks) > 1) && return :short_wave
    return cplx ? :turing_hopf : :turing
end

"""
    Level

Bundles how steady states are found and probed: `name`, `states(p)` (all
steady states at parameters `p`) and `probe(u, p)` (a [`Probe`](@ref)).
This model's levels are [`MASS`](@ref) (point model) and
[`field_level`](@ref)`(f)` (field model with settings `f`).
"""
struct Level{S,P}
    name::Symbol
    states::S      # p -> vector of steady states
    probe::P       # (u, p) -> Probe
end
# Steady state at parameter value v closest to reference state u (or nothing).
function _nearest_state(level, p, lens, v, u)
    states = level.states(set(p, lens, v))
    isempty(states) && return nothing
    return states[argmin([state_distance(u, w) for w in states])]
end

"""
    Event

A bifurcation found along a parameter: `type` (a [`Probe`](@ref) mode type
for a loss of stability, or `:fold` when two steady states appear or
disappear), parameter value `param`, frequency `ω`, critical wavenumber `k`
(field level), and the firing rate `RE` of the steady state there.
"""
struct Event
    type::Symbol
    param::Float64
    ω::Float64
    k::Float64
    RE::Float64
end

# Bisect a stability change of the state tracked from u between a and b.
function _bisect_stability(level, p, lens, a, b, u; steps = 50)
    ua = _nearest_state(level, p, lens, a, u)
    isnothing(ua) && return nothing
    sa = sign(level.probe(ua, set(p, lens, a)).growth)
    ref, refb = ua, nothing
    for _ in 1:steps
        m = (a + b) / 2
        um = _nearest_state(level, p, lens, m, ref)
        isnothing(um) && return nothing
        if sign(level.probe(um, set(p, lens, m)).growth) == sa
            a, ref = m, um
        else
            b, refb = m, um
        end
    end
    # classify with the unstable side, where the critical mode is growing
    u_unst, v_unst = sa > 0 ? (ref, a) : (something(refb, ref), b)
    pr = level.probe(u_unst, set(p, lens, v_unst))
    return Event(pr.type, (a + b) / 2, pr.ω, pr.k, ref[1])
end

# Bisect a change in the number of steady states between a and b.
function _bisect_count(level, p, lens, a, b; steps = 50)
    na = length(level.states(set(p, lens, a)))
    for _ in 1:steps
        m = (a + b) / 2
        if length(level.states(set(p, lens, m))) == na
            a = m
        else
            b = m
        end
    end
    eqs = level.states(set(p, lens, a))
    return Event(:fold, (a + b) / 2, 0.0, 0.0, isempty(eqs) ? NaN : eqs[end][1])
end

"""
    locate_events(p, lens, prange; level = MASS, n = 300, steps = 50)

Find every loss or gain of stability and every fold of steady states as the
parameter picked by `lens` goes through `prange`. Steady states are computed
on an `n`-point grid and tracked between grid points by nearest neighbour;
every change of sign of the growth rate, or of the number of states, is
refined by bisection. With `level = field_level(f)` the growth rate is the
maximum over wavenumbers, so Turing and Turing–Hopf onsets are found too.
Two events closer than one grid spacing can be missed: raise `n`.
Returns a vector of [`Event`](@ref), sorted by parameter value.
"""
function locate_events(p, lens, prange; level = MASS, n = 300, steps = 50)
    vals = range(prange[1], prange[2], length = n)
    data = map(vals) do v
        pv = set(p, lens, v)
        [(u, level.probe(u, pv).growth) for u in level.states(pv)]
    end
    events = Event[]
    for i in 1:n-1
        if length(data[i]) != length(data[i+1])
            push!(events, _bisect_count(level, p, lens, vals[i], vals[i+1]; steps))
        end
        isempty(data[i+1]) && continue
        for (u, r) in data[i]
            j = track_state(u, first.(data[i+1]))
            isnothing(j) && continue
            w, s = data[i+1][j]
            sign(r) == sign(s) && continue
            ev = _bisect_stability(level, p, lens, vals[i], vals[i+1], u; steps)
            isnothing(ev) || push!(events, ev)
        end
    end
    sort!(events, by = e -> e.param)
    out = Event[]   # drop duplicates (same crossing seen from two tracked states)
    for e in events
        any(f -> f.type == e.type && abs(f.param - e.param) < 1e-8 * (1 + abs(e.param)), out) || push!(out, e)
    end
    return out
end

"""
    relocate_event(p, lens, e, width; level = MASS, n = 40)

Find the event of the same type as `e` nearest to `e.param` within
`e.param ± width` (for slightly changed parameters `p`). Returns its
parameter value, or NaN if it has gone.
"""
function relocate_event(p, lens, e::Event, width; level = MASS, n = 40)
    evs = locate_events(p, lens, (e.param - width, e.param + width); level, n)
    same = filter(f -> f.type == e.type, evs)
    isempty(same) && return NaN
    return same[argmin([abs(f.param - e.param) for f in same])].param
end
