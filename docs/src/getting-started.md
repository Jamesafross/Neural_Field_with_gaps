# Getting started

## 1. Install

You need Julia 1.10 or newer (`julia --version`). Then, from the
repository root:

```
make setup
```

or, without make:

```
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
```

This installs BifurcationKit, OrdinaryDiffEq and Plots into a project
environment (it does not touch your global Julia setup). The first time takes
a few minutes.

## 2. First runs

There are seven commands (`setup`, `test`, `analyse`, `sim`, `explore`,
`pipeline`, `reproduce`); each takes a mode (`MODE=…`, `FIELD=1` for `sim`, `STAGE=…` for
`pipeline`) and the usual `PARAMS=` (or `PRESET=`, see [reproducing.md](reproducing.md)), `MODEL=`, `SET=`. `make help` lists
everything.

| Command | What it does | Time |
|---|---|---|
| `make analyse` | Lists every steady state and whether it is stable | seconds |
| `make sim` | Simulates the model and plots the time series | ~1 min first time |
| `make analyse MODE=bif` | Computes the full automatic bifurcation diagram | minutes |
| `make analyse MODE=field` | Field instabilities (bulk Hopf, Turing, Turing–Hopf) and onset map | ~1 min |
| `make explore MODE=sensitivity` | Which parameters move each bifurcation most | ~1 min |
| `make explore MODE=sample` | Samples many parameters and labels the regimes | minutes |
| `make explore MODE=sweep` | Re-runs `make analyse MODE=bif` for several values of a third parameter | minutes per value |
| `make sim FIELD=1` | Field time simulation on a ring, kicked along the critical mode | ~1 min |
| `make pipeline STAGE=select` (or `events`, `simpast`) | The pipeline stages one at a time (see [pipeline.md](pipeline.md)) | seconds to minutes |
| `make pipeline` | All three stages chained, with a summary | minutes |
| `make test` | Fast tests of the model code | ~1 min first time |

Without make, the same commands are:

```
julia --project=. scripts/run.jl analyse
julia --project=. scripts/run.jl sim mass
julia --project=. scripts/run.jl analyse bif
```

Each reads `params/default.toml` unless told otherwise.

## 3. Changing parameters

There are three ways, from quickest to most permanent:

1. **One-off override** on the command line (the file is not changed):
   ```
   make sim SET="etaI=-14.5"
   make analyse MODE=bif SET="kappavI=1.0 explore.param2=kappaIE explore.range2=[10.0,40.0]"
   julia --project=. scripts/run.jl sim mass etaI=-14.5
   ```
   A bare `name=value` sets a `[model]` parameter. `section.name=value` sets
   anything else (`explore.…`, `simulate.…`).

2. **Another parameter file**: copy `params/default.toml` to
   `params/my_set.toml`, edit, and run `make analyse MODE=bif PARAMS=params/my_set.toml`.
   `params/shunting.toml` (conductance-based synapses, thesis Ch 4.4/6) is an
   example.

3. **Re-run an earlier result exactly**: every result folder contains
   `params_used.toml`; pass it back in:
   `make sim PARAMS=results/default__etaI=-14.5/bif_mass/params_used.toml`.

## 4. Typical workflow

1. `make analyse MODE=bif` and open `results/default/bif_mass/atlas.png` and `summary.txt`.
2. Pick a point of interest, e.g. just past a Hopf at `etaI = -14`.
3. `make sim SET="etaI=-13.5"` to see what the dynamics actually do there.
4. Adjust `[explore]` ranges or parameters and repeat.

## 5. Working interactively (faster)

Each `make` command starts a new Julia process and pays the start-up cost.
For many runs, stay in one session:

```julia
julia --project=.
julia> using NextGenExplorer
julia> cfg = load_config("params/default.toml"; overrides = ["etaI=-14.5"])
julia> run_simulation(cfg)
julia> res = run_bifurcation(cfg)
julia> ?find_equilibria          # every function has a docstring
```

## 6. Where results go

`results/<parameter file>[__<overrides>]/<bif_mass|sim_mass>/`, with:

- `params_used.toml`: exact parameters of that run
- bif: `summary.txt`, `atlas.png`
- sim: `timeseries.png`, `timeseries.csv` (t, R_E, V_E, R_I, V_I)

`make clean` deletes the whole `results/` folder.
