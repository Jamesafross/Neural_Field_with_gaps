# Extracellular K⁺ (`make analyse MODE=potassium`)

There are two K⁺ models. The **analytical** one (all `-potassium` variants,
`params/potassium.toml`, 6 parameters) is described in [models.md](models.md).
This page covers the **thesis** model (`gap-ii-potassium-thesis`,
`params/potassium_thesis.toml`, 18 parameters) and the fast–slow tools,
which work for both.

## Thesis model

Thesis Ch 6: extracellular potassium K rises with activity, raises both mean
drives and closes the I–I gap junctions. Equations and default values follow
`Thesis_Code/Neural_Field_with_potassium`:

```
β_K    dK/dt    = −δK + (R_E + R_I) F(R_E + R_I; A1, A2, A3)   [+ A4 ∇²K in the field]
β_ηE   dη_E/dt  = −η_E + F(K; B1, B2, B3)
β_ηI   dη_I/dt  = −η_I + F(K; C1, C2, C3)
β_κv   dκv_I/dt = −κv_I + F(K; D1, D2, D3)          F(x; a, b, c) = a / (1 + e^{−b(x−c)})
```

Turn it on with `variant = "gap-ii-potassium-thesis"` in `[model]` (see
`params/potassium_thesis.toml`) or `MODEL=gap-ii-potassium-thesis`. The state then has
16 entries: the usual 12, then K, η_E, η_I, κv_I. The `[model]` values of
etaE, etaI and kappavI are ignored, because they become state variables.

## Everything else still works

- `make analyse`, `make sim`: full model with K.
- `make analyse MODE=bif PARAMS=params/potassium_thesis.toml`: continuation in any parameter,
  including the K⁺ ones (default: `A1`, then `delta` for codim-2 curves).
  With `params/potassium.toml` (analytical model): `gammaK`, then `sK`.
- `make analyse MODE=field`: the K row of the field matrix includes diffusion −A4 k²/β_K
  (analytical model: −D_K k²/τ_K),
  so K diffusion can create or suppress patterns.
- `make explore MODE=sensitivity`, `make explore MODE=sample`, `make explore MODE=sweep`: K⁺ parameters (`A1`,
  `delta`, `D1`, …) can be sampled, swept and ranked like any other.

## Fast–slow picture (`make analyse MODE=potassium PARAMS=params/potassium.toml`)

Works for both K⁺ models. Freezing K gives the 12-dimensional fast neural
system with η and κv set by K. `fast_slow.png` shows its steady states against K (black stable, grey
unstable, red oscillatory), the full steady states (stars, where
the K⁺ balance holds), and a simulated trajectory (K(t), R_E(t)). When the trajectory
drifts across a fast Hopf or fold, the fast dynamics change type. This is
the mechanism behind the beta → gamma transition in the thesis.

## Checks

Python cross-check with `params/potassium_thesis.toml`: one steady state for
A1 ≤ 1.7, three at A1 = 2 (K ≈ 0.171, 1.064, 1.318). This matches the thesis,
where two extra states appear for A1 ≳ 1.6 (Fig 6.3). It is encoded in
`test/runtests.jl`.

## Steady states with K (`potassium_equilibria`)

For each K on a log grid, the fast states are found exactly; a full state
also needs the K⁺ balance h = 0 (thesis: f_K(R_E + R_I) − δK; analytical:
γ_K(R_E + R_I) − δ_K(K − 1)). Fast states are tracked across the
grid, and every sign change of h is refined by bisection.
