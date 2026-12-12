# Next-gen neural mass/field bifurcation explorer

Automatic bifurcation analysis of the E–I next-generation neural mass model
with I–I gap junctions (Byrne, Ross, Nicks & Coombes 2022), in Julia with
BifurcationKit. The field version (Hopf / Turing / Turing–Hopf curves) comes next.

## Layout

```
params/default.toml    one shared parameter file: model, continuation, simulation
src/model.jl           model equations (in-place RHS), steady-state finder
src/config.jl          reads params/*.toml and command-line overrides
src/explore_mass.jl    automatic continuation pipeline
src/simulate.jl        time simulation
scripts/               thin command-line entry points
results/               created by the commands, one folder per parameter set
```

## Commands

Run these from this folder. Needs Julia ≥ 1.10.

| What | make | without make |
|---|---|---|
| Install packages (first time) | `make setup` | `julia --project=. -e 'using Pkg; Pkg.instantiate()'` |
| Steady states + stability (instant) | `make check` | `julia --project=. scripts/check.jl` |
| Bifurcation diagram | `make bif` | `julia --project=. scripts/bif_mass.jl` |
| Time simulation | `make sim` | `julia --project=. scripts/sim_mass.jl` |

All of them read the same `[model]` section, so a simulation always uses
exactly the parameters of the bifurcation run it is checking.

**Change a parameter for one run** (overrides the file, nothing is edited):

```
make sim SET="etaI=-14.5"
make bif SET="kappavI=1.0 explore.param2=kappaIE explore.range2=[10.0,40.0]"
julia --project=. scripts/sim_mass.jl etaI=-14.5 kappavI=0.8
```

A bare `key=value` is a `[model]` parameter; `section.key=value` sets
anything else. Numbers, booleans and lists use TOML syntax; anything else is
read as text.

**Use another parameter file:** `make bif PARAMS=params/my_set.toml`, or pass
the `.toml` path as the first argument to a script.

## Outputs

Each run writes to `results/<parameter file>[__<overrides>]/<bif_mass|sim_mass>/`:

- `params_used.toml`: the exact parameters of that run. You can pass it
  straight back in, e.g. `make sim PARAMS=results/default__etaI=-14.5/bif_mass/params_used.toml`.
- bif: `summary.txt` (every fold, Hopf, codim-2 point and periodic-orbit
  bifurcation found) and `atlas.png` (1-parameter and 2-parameter diagrams).
- sim: `timeseries.png` and `timeseries.csv` (t, R_E, V_E, R_I, V_I).

## Performance notes

- The right-hand side is in place and allocates nothing per call; parameters
  are a NamedTuple of Float64 (concretely typed, no globals), which also lets
  BifurcationKit differentiate with respect to a parameter.
- The steady-state finder reduces the problem to one scalar equation and
  brackets every root, so no starting guesses are needed.
- The first run of each command is slow while Julia compiles. Later runs in a
  persistent session are fast: `julia --project=.`, then
  `using NextGenExplorer; run_simulation(load_config("params/default.toml"; overrides = ["etaI=-14.5"]))`.

## Status

Written against BifurcationKit v0.9 and checked against an independent Python
implementation (steady states, eigenvalues, Hopf location, simulations), but
the Julia code itself has not been run yet.
