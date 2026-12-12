# The automatic bifurcation pipeline (`make analyse MODE=bif`)

`explore_point_model` replaces the XPP/AUTO workflow (find a fixed point by
Monte Carlo, then click through AUTO) with five automatic steps:

1. **Seed.** At `n_seeds` values of `param1`, find every steady state
   (`find_equilibria`). Each one not already on a computed branch is continued
   in `param1` in both directions. This catches disconnected branches and
   isolas that a single continuation would miss.
2. **Codim 1.** BifurcationKit locates folds (saddle-nodes), Hopf points and
   branch points on every branch, using the eigenvalues of the Jacobian.
3. **Codim 2.** Every fold and Hopf is continued in `param2`, unless a curve
   that passes through it was already computed. Bogdanov–Takens (BT), cusp,
   Bautin / generalised Hopf (GH), zero-Hopf (ZH) and Hopf–Hopf (HH) points are
   located on those curves.
4. **Periodic orbits.** From every Hopf point, the branch of periodic orbits
   is continued by orthogonal collocation, and folds of cycles, period
   doublings and Neimark–Sacker (torus) points are detected. This tells you
   whether a Hopf is supercritical (stable small cycle) or subcritical.
5. **Branch switching at codim-2 points.** From BT, ZH and HH points, the
   explorer switches onto the curves that start there (e.g. the Hopf curve
   that emanates from a BT point).

One failed branch prints a warning and is skipped, so the rest still runs.

## Reading the output

`summary.txt` lists, for example:

```
== Equilibrium branches: 1
  branch 1: hopf at etaI = -14.0206  (ω ≈ 3.991)
== Codim-2 curves in (etaI, kappavI): 0 fold, 1 Hopf, 0 switched from codim-2 points
  gh on hopf curve at etaI = …, kappavI = …
== Periodic-orbit branches: 1
  from Hopf at etaI = -14.0206: fold of cycles at etaI = …
```

`atlas.png`: left panel is the one-parameter diagram (black: equilibria,
grey dots: unstable, red: Hopf, green: fold, blue: max/min of periodic
orbits); right panel is the two-parameter diagram (red: Hopf curves, green:
fold curves, labelled codim-2 points).

## Tips

- For a quick look set `explore.periodic_orbits=false`; orbits are the
  slowest part.
- If a curve stops early, raise `max_steps_codim2` or reduce `dsmax`.
- Fold and Hopf curves are bounded in `param2` by `range2`, but in `param1`
  only by the step limit, so they can run outside `range1` (the plot is
  clipped to the ranges).
- If you suspect a missed branch, raise `n_seeds`.
- `verbosity=2` (`SET="explore.verbosity=2"`) shows what BifurcationKit is doing.

## Checks done so far

Independent Python implementation of the same model:

- default parameters: one steady state, a Hopf at etaI ≈ −14.02 (ω ≈ 3.99);
  at etaI = −3 the attractor is a large slow oscillation (period ≈ 81), not
  the small Hopf cycle.
- `params/shunting.toml`: Hopf at etaE ≈ 0.287, ω ≈ 0.142 (≈ 22.6 Hz if time
  is in ms).

The Julia code was written against BifurcationKit v0.9 but has not yet been
run by its author; report errors and they will be fixed.
