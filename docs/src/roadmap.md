# Roadmap

Guided by the thesis (Ross 2025), especially Ch 4.4 (two-population field
with shunts) and Ch 6 (coupling to extracellular K⁺).

1. **Done:** E–I mass model (current or conductance synapses, I–I gaps),
   automatic continuation (`make analyse MODE=bif`), simulation with the same parameters
   (`make sim`).
2. **Done, field instabilities (`make analyse MODE=field`), sensitivity, sampling, sweeps.** Originally planned as: characteristic equation D(λ, k) = 0 of the
   field model with exponential kernels and axonal delays (PDE form), built
   from a general matrix instead of hand-expanded formulas. Automatic
   detection and continuation of bulk Hopf (k = 0), Turing (λ = 0, k ≠ 0) and
   Turing–Hopf (λ = iω, k ≠ 0) curves. Replaces the XPP characteristic-equation
   files and the manual "vary κsEE until max Re λ = 0" search of Ch 6.
3. **Next, field simulations** with the same parameter file, reusing the PDE form
   from Neural_Field_with_gaps (without globals, in place).
4. **Done (first version), extracellular K⁺ (`make analyse MODE=potassium`, docs/potassium.md):** K, η_E, η_I and κv_II as slow variables. Mass level
   first (continuation in A1, δ; fast–slow analysis using the fast system's
   diagram in K), then the field (K diffusion adds −A₄k² to the K row of the
   characteristic matrix).
