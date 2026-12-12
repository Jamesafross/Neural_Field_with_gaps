# levels.jl
# The two "levels" at which this model is analysed, in the form the
# model-agnostic event finder (core/events.jl) expects: how to find steady
# states and how to measure their stability.
#   MASS            point model: eigenvalues of the Jacobian
#   field_level(f)  field model: exact spectrum over wavenumbers k

"""
    leading_eigenvalue(u, p)

Eigenvalue with the largest real part of the point-model Jacobian at `u`.
"""
function leading_eigenvalue(u, p)
    λ = eigvals(point_jacobian(u, p))
    return λ[argmax(real.(λ))]
end

"Mass-level probe: leading eigenvalue of the point model."
function mass_probe(u, p)
    λ = leading_eigenvalue(u, p)
    return Probe(real(λ), is_oscillatory(λ) ? :hopf : :real, abs(imag(λ)), 0.0)
end

"[`Level`](@ref) for the point (mass) model."
const MASS = Level(:mass, find_equilibria, mass_probe)

"Field-level probe: the fastest-growing mode over all wavenumbers."
function field_probe(u, p, f)
    λs = dispersion(u, p, f)
    i = argmax(real.(λs))
    return Probe(real(λs[i]), mode_type(f.ks, i, λs[i]), abs(imag(λs[i])), f.ks[i])
end

"[`Level`](@ref) for the field model with settings `f`, for use with [`locate_events`](@ref)."
field_level(f) = Level(:field, p -> field_steady_states(p, f), (u, p) -> field_probe(u, p, f))


"""
    state_distance(u, w)

Distance between two steady states, used to track a state from one
parameter value to the next: |ΔR_E| + |ΔV_E| + |ΔR_I| + |ΔV_I|.
"""
state_distance(u, w) = abs(u[1] - w[1]) + abs(u[3] - w[3]) + abs(u[2] - w[2]) + abs(u[4] - w[4])

"""
    track_state(u, candidates)

Index of the steady state in `candidates` that continues `u` from one
parameter value to the next (nearest by [`state_distance`](@ref)), or
`nothing` if none is close enough to be the same state.
"""
function track_state(u, candidates)
    isempty(candidates) && return nothing
    distances = [state_distance(u, w) for w in candidates]
    j = argmin(distances)
    return distances[j] > 0.2 * (1 + state_distance(u, zero(u))) ? nothing : j
end
