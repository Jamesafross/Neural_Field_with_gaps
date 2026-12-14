# Code layout

The package is split by how general each piece is, so that the
model-agnostic machinery can later move into its own repository (an
XPP/AUTO-like tool) with the E–I model as its first user.

```
src/
  NextGenExplorer.jl   module: includes, exports
  core/                model-agnostic numerics (knows nothing about the E–I model)
    roots.jl           scalar roots on a grid with NaN gaps, bisection, finite-difference Jacobian
    kernels.jl         spatial kernels with delays as transfer functions Ŵ(k, λ), state-space realisation
    events.jl          Probe, Event, Level; locate_events (continuation-free bifurcation finder);
                       unstable_modes / mode_type (classify a dispersion curve)
    ring.jl            periodic grid with a real Fourier basis
    tied_lens.jl       a parameter lens that moves several parameters together
  model/               the E–I next-generation model
    parameters.jl      parameter names, defaults, the parameter NamedTuple
    variants.jl        named models (gap layout × K⁺ model)
    equations.jl       point_rhs!, point_jacobian, find_equilibria (all steady states)
    potassium.jl       both K⁺ models: equations and steady states
    field.jl           field settings, homogeneous states, field_matrix (exact linearisation at k)
    levels.jl          MASS and field_level(f): how the event finder sees this model
  analysis/            what the commands run (continuation, crossings, simulations,
                       fast–slow, sensitivity, sampling, sweeps, pipeline, thesis checks)
  cli/                 interactive functions (bif, sim, …), parameter files and overrides, presets, the make commands
```

Dependencies go one way: `core` uses nothing else in the package, `model`
uses `core`, `analysis` uses both, `cli` drives `analysis`.

## What a model has to provide

Everything in `core/` and most of `analysis/` reach the model only through
these functions:

| Function | Meaning |
|---|---|
| `point_rhs!(du, u, p, t)` | in-place vector field of the local (mass) model |
| `point_jacobian(u, p)` | its Jacobian (here by [`finite_difference_jacobian`](@ref NextGenExplorer.finite_difference_jacobian)) |
| `find_equilibria(p)` | every steady state, no starting guess |
| `state_distance(u, w)`, `track_state(u, candidates)` | follow a steady state from one parameter value to the next |
| `field_steady_states(p, f)`, `field_matrix(u, p, f, k)` | homogeneous states of the field and its linearisation at wavenumber k |
| `MASS`, `field_level(f)` | [`Level`](@ref NextGenExplorer.Level)s: how to find and probe steady states |
| `model_params(cfg)`, `param_lens(name)`, `free_params(p)` | parameters from a config, and which can be varied |

## Splitting into a separate package (planned, not done)

A generic "bifurcation explorer" package would take:

- **all of `core/`** as it is;
- **continuation** (`analysis/continuation.jl`): already written against
  `point_rhs!` / `find_equilibria`; the E–I specifics left are what is
  recorded along a branch (`record_eq`: R_E, V_E, R_I, V_I) and the
  de-duplication test `_on_branch` (uses V_E, V_I). Both would become
  arguments (a "record" function and a state projection);
- **crossings, sensitivity, sampling, sweeps and the pipeline**: they only use
  the functions in the table above, plus `Event.RE` (the first state entry,
  used to pick the right steady state past an event), which would be renamed
  to a generic marker;
- **the ring simulator** (`analysis/simulate_field.jl`): generic except that
  it assumes the state layout `[R_E, V_E, R_I, V_I, U, P per connection]`
  and the four E–I connections (`CONNECTIONS`). A model would instead declare
  its local variables and its connections (source, target, kernel, synapse);
- **config and commands** (`cli/`): generic except for the parameter names
  in `model/parameters.jl`.

The model would then be a small package (or a file the tool loads) that
defines a type, say `NextGenEI <: AbstractModel`, and the functions in the
table as methods on it, much like an XPP `.ode` file declares equations
and parameters. The E–I model, its K⁺ variants, the thesis presets and the
reproduction checks would stay in this repository.
