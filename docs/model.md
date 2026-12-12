# The model

E–I next-generation neural mass model: the exact mean field of networks of
quadratic integrate-and-fire neurons with Lorentzian-distributed drives,
with gap junctions and second-order synapses.

## Equations

For each population A ∈ {E, I}, with B summed over {E, I}:

```
τ_A dR_A/dt = −κv_A R_A + 2 R_A V_A + Δ_A/(π τ_A)          [ − R_A Σ_B g_AB ]
τ_A dV_A/dt = η_A + V_A² − (π τ_A R_A)² + Σ_B κ_AB U_AB    [ or Σ_B g_AB (Vsyn_AB − V_A) ]
(1 + α_AB⁻¹ d/dt)² U_AB = R_B,        g_AB = κ_AB U_AB
```

- R_A: population firing rate; V_A: mean membrane potential.
- **Current-based** synapses (`synapses = "current"`): Byrne, Ross, Nicks &
  Coombes, *Brain Topography* 35 (2022), eqs 3–4.
- **Conductance-based** synapses (`synapses = "conductance"`): the bracketed
  terms, as in the thesis Ch 4.4 (eq 4.23) and Ch 6.
- Gap junctions inside one population only add −κv_A R_A to the rate
  equation (the voltage term κv(V_B − V_A) vanishes when B = A).
- Synchrony: Kuramoto order parameter |Z| with Z = (1 − W̄)/(1 + W̄),
  W = π τ R + i V (`synchrony(R, V, τ)`).

## State vector

The second-order synapse is written as U̇ = P, Ṗ = α²(R_B − U) − 2αP, so the
state has 12 entries (then K for the analytical K⁺ model, or K, η_E, η_I, κv_I for the thesis one):

```
u = [R_E, V_E, R_I, V_I, U_EE, P_EE, U_EI, P_EI, U_IE, P_IE, U_II, P_II]
```

## Steady states (`find_equilibria`)

At a steady state U_AB = R_B and P_AB = 0, and dR_A/dt = 0 gives V_A
explicitly in terms of (R_E, R_I). The E voltage equation is then at most
quadratic in R_I, so for each R_E it is solved exactly, leaving one scalar
equation in R_E. Scanning R_E on a log grid and bisecting every sign change
finds all steady states with no starting guess. This replaces the XPP Monte
Carlo search.

With E–I gap junctions (`gap-all`, see [models.md](models.md)) the E voltage
residual has a κv_EI Δ_I/R_I term, but R_I times it is a cubic in R_I, so it
is still solved exactly (up to three root branches). Where a root branch
ends inside a grid interval, the sign at its end is checked too, and every
candidate is kept only if both residuals vanish. With extracellular K⁺, K is
scanned on a grid and the K⁺ balance is bisected (see
[potassium.md](potassium.md)). In Python this finder matched a brute-force
multi-start solver on 100 random parameter sets, multistable ones included.

## Implementation notes

- `point_rhs!(du, u, p, t)` is in place and allocates nothing; the same
  function is used by OrdinaryDiffEq (simulation) and BifurcationKit
  (continuation).
- Parameters are a NamedTuple (concretely typed, so as fast as a struct, and
  BifurcationKit can put dual numbers into it when it differentiates with
  respect to a parameter).
- No global variables anywhere.
