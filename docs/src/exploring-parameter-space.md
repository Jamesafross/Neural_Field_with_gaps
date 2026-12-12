# Exploring parameter space

Three tools, from cheapest to most detailed. A good order is: sensitivity
to find the parameters that matter, sample to map regimes over those, then
sweep or `make analyse MODE=bif` / `make analyse MODE=field` on the interesting slices.

## 1. Sensitivity (`make explore MODE=sensitivity`)

Finds every bifurcation along `explore.param1`, nudges each other
parameter by ±`rel_step` (1 %), and reports how far each bifurcation moves:

```
Event 1: turing_hopf at etaE = 0.3126  (ω ≈ 0.1412, k ≈ 1.508)
  parameter      shift in etaE per +1%
  tauE          +0.0213
  kappaEE       -0.0154
  ...
```

`sensitivity.level = "field"` includes Turing / Turing–Hopf onsets;
`"mass"` uses the point model only. Output: `sensitivity.csv`, bar charts in
`sensitivity.png`.

## 2. Sampling (`make explore MODE=sample`)

Draws `sample.n` parameter sets (Latin hypercube by default) over
`[sample.ranges]` and labels each one with its regime:

| label | meaning |
|---|---|
| `stable` | one homogeneous steady state, stable |
| `bistable` | two or more stable steady states |
| `stable+unstable` | one stable plus unstable states |
| `hopf`, `turing`, `turing_hopf`, `short_wave`, `real` | no stable state; the unstable mode type(s) of the least unstable state, joined with `+` when several bands are unstable (e.g. `hopf+turing`) |
| `none` | no steady state found |

Ranges can include any `[model]` parameter and the field parameters `c` and
`sigmaXY`. Output: `samples.csv` (one row per sample: parameters, label,
number of states, growth rate, ω, k), `regime_counts.txt`, and
`regimes.png` (every pair of parameters, coloured by label). Use
`JULIA="julia --project=. -t auto"` (the Makefile default) to run on all cores.

## 3. Sweeps (`make explore MODE=sweep`)

Re-runs the full mass-model continuation (`make analyse MODE=bif`) for each value of
`sweep.param3`, then overlays the fold / Hopf curves coloured by param3
(`curves.png`) and tracks the codim-2 points (`codim2_points.png`). A
codim-2 point that appears or vanishes between two values of param3 points
to a codim-3 point in between.

## Ideas for later

- Sampling with short simulations per sample, to separate attractors (e.g.
  travelling vs standing waves past a Turing–Hopf point).
- Adaptive sampling that adds points near regime boundaries.
- Field-level continuation of onset curves (instead of the grid in
  `make analyse MODE=field`).
