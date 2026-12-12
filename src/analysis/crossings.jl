# crossings.jl
# Every bifurcation along a parameter, including those of a state that is
# already unstable (a second pair of eigenvalues crossing, or a second
# unstable band in the dispersion relation), which locate_events, tracking
# only the leading eigenvalue, does not report. Used by the thesis checks.

n_unstable_eigenvalues(u, p) = count(λ -> real(λ) > 0, eigvals(point_jacobian(u, p)))

"""
    mass_crossings(p, lens, prange; n = 400, steps = 50)

Every Hopf (complex pair) and real crossing of the imaginary axis by any
eigenvalue of any steady state, and every fold (change in the number of
steady states), as the parameter `lens` goes through `prange`. Returns
[`Event`](@ref)s sorted by parameter.
"""
function mass_crossings(p, lens, prange; n = 400, steps = 50)
    vals = range(prange[1], prange[2], length = n)
    data = [[(u, n_unstable_eigenvalues(u, set(p, lens, v))) for u in find_equilibria(set(p, lens, v))] for v in vals]
    events = Event[]
    for i in 1:n-1
        length(data[i]) != length(data[i+1]) &&
            push!(events, _bisect_count(MASS, p, lens, vals[i], vals[i+1]; steps))
        isempty(data[i+1]) && continue
        for (u, c) in data[i]
            j = track_state(u, first.(data[i+1]))
            isnothing(j) && continue
            w, c2 = data[i+1][j]
            c == c2 && continue
            a, b, ref = vals[i], vals[i+1], u
            for _ in 1:steps
                m = (a + b) / 2
                um = _nearest_state(MASS, p, lens, m, ref)
                isnothing(um) && break
                if n_unstable_eigenvalues(um, set(p, lens, m)) == c
                    a, ref = m, um
                else
                    b = m
                end
            end
            pm = set(p, lens, (a + b) / 2)
            λ = eigvals(point_jacobian(ref, pm))
            λc = λ[argmin(abs.(real.(λ)))]
            push!(events, Event(is_oscillatory(λc) ? :hopf : :real, (a + b) / 2, abs(imag(λc)), 0.0, ref[1]))
        end
    end
    sort!(events, by = e -> e.param)
    out = Event[]
    for e in events
        any(f -> f.type == e.type && abs(f.param - e.param) < 1e-6 * (1 + abs(e.param)), out) || push!(out, e)
    end
    return out
end

"""
    field_crossings(p, f, lens, prange; n = 120, steps = 40)

Field-level counterpart of [`mass_crossings`](@ref): every parameter value
where an unstable band of a given mode type (hopf, turing, turing_hopf, …)
appears or disappears in the dispersion relation of any homogeneous steady
state, even if the state is already unstable to another mode (e.g. a
Turing–Hopf band appearing beyond a bulk Hopf). Returns [`Event`](@ref)s.
"""
function field_crossings(p, f, lens, prange; n = 120, steps = 40)
    bands(u, q) = unstable_modes(f.ks, dispersion(u, q, f))
    has(u, q, t) = any(b -> b.type == t, bands(u, q))
    vals = range(prange[1], prange[2], length = n)
    data = map(vals) do v
        q = set(p, lens, v)
        [(u, Set(b.type for b in bands(u, q))) for u in field_steady_states(q, f)]
    end
    lvl = field_level(f)
    events = Event[]
    for i in 1:n-1
        length(data[i]) != length(data[i+1]) && push!(events, _bisect_count(lvl, p, lens, vals[i], vals[i+1]; steps))
        isempty(data[i+1]) && continue
        for (u, ts) in data[i]
            j = track_state(u, first.(data[i+1]))
            isnothing(j) && continue
            w, ts2 = data[i+1][j]
            for t in symdiff(ts, ts2)
                t == :short_wave && continue
                a, b, ref = vals[i], vals[i+1], u
                ina = t in ts
                for _ in 1:steps
                    m = (a + b) / 2
                    um = _nearest_state(lvl, p, lens, m, ref)
                    isnothing(um) && break
                    if has(um, set(p, lens, m), t) == ina
                        a, ref = m, um
                    else
                        b = m
                    end
                end
                # describe the band on its unstable side
                side = ina ? a : b
                q = set(p, lens, side)
                us = _nearest_state(lvl, p, lens, side, ref)
                bs = filter(x -> x.type == t, bands(us, q))
                bnd = isempty(bs) ? nothing : bs[argmin([x.growth for x in bs])]
                push!(events, Event(t, (a + b) / 2, isnothing(bnd) ? NaN : bnd.ω, isnothing(bnd) ? NaN : bnd.k, ref[1]))
            end
        end
    end
    sort!(events, by = e -> e.param)
    return events
end
