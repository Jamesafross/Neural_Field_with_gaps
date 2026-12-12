# Quick sanity check, no plots or continuation: steady states and their
# leading eigenvalues for the given parameters.
#   julia --project=. scripts/check.jl [params.toml] [key=value ...]
include(joinpath(@__DIR__, "common.jl"))
using LinearAlgebra
p = model_params(config_from_args(ARGS))
eqs = find_equilibria(p)
println("Model \"", p.variant, "\" (", NextGenExplorer.model_spec(p.variant).doc, "), ",
        p.conductance ? "conductance" : "current", " synapses")
println(length(eqs), " steady state(s)")
for u in eqs
    λ = sort(eigvals(point_jacobian(u, p)), by = real, rev = true)
    println("  R_E = ", round(u[1], sigdigits = 5), "  R_I = ", round(u[3], sigdigits = 5),
            "  V_E = ", round(u[2], sigdigits = 5), "  V_I = ", round(u[4], sigdigits = 5),
            length(u) > 12 ? "  K = $(round(u[13], sigdigits = 5))" : "",
            "  leading λ = ", round(λ[1], sigdigits = 4), real(λ[1]) < 0 ? "  (stable)" : "  (unstable)")
end
