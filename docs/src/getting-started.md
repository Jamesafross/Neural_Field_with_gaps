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

## 2. Working in Julia (recommended)

Open Julia once and call plain functions. Each one loads the parameters,
runs, saves its files in `results/` (exactly as the make commands do), shows
the figures, and returns the results to look at or replot. Everything after
the first call is fast, because Julia stays compiled.

```julia
julia --project=. -t auto
julia> using NextGenExplorer
julia> p = load_params("thesis_fig4_5b")   # a thesis preset, or a file: "default", "shunting", "path/to/file.toml"
julia> check(p)                            # steady states and stability (instant)
julia> r = bif(p)                          # bifurcation diagram; the atlas is shown
julia> r.hopfs                             # Hopf points found
julia> sim(p; etaI = -10)                  # time simulation, with a parameter changed
julia> events, onset = field(p)            # field instabilities: Hopf / Turing / Turing–Hopf
julia> res, summary = simfield(p; kappavI = 1.0)   # field simulation on a ring
```

| Function | What it does | make equivalent |
|---|---|---|
| [`load_params`](@ref)`(source; kw...)` | Load a preset or parameter file, with changes | `PRESET=`, `PARAMS=`, `SET=` |
| [`check`](@ref)`(p)` | Steady states and their stability | `make analyse` |
| [`bif`](@ref)`(p)` | Automatic bifurcation diagram (continuation) | `make analyse MODE=bif` |
| [`field`](@ref)`(p)` | Field instabilities and onset map | `make analyse MODE=field` |
| [`potassium`](@ref)`(p)` | Fast–slow picture with extracellular K⁺ | `make analyse MODE=potassium` |
| [`sim`](@ref)`(p)` | Point-model time series | `make sim` |
| [`simfield`](@ref)`(p)` | Field on a ring, kicked along the critical mode | `make sim FIELD=1` |
| [`sample`](@ref)`(p)` | Sample parameter space, label regimes | `make explore` |
| [`sweep`](@ref)`(p)` | Bifurcation curves for several values of a third parameter | `make explore MODE=sweep` |
| [`sensitivity`](@ref)`(p)` | Which parameters move each bifurcation most | `make explore MODE=sensitivity` |
| [`autoexplore`](@ref)`(p; stage)` | Sample → bifurcations → simulate past each | `make pipeline [STAGE=…]` |
| [`reproduce`](@ref)`(name)` | Check a thesis preset and redraw its figure | `make reproduce PRESET=…` |

`list_presets()` lists the thesis presets, `list_models()` the named models,
and `?bif` (or any name) shows the help. Every function takes either a
loaded parameter set or a name directly: `bif("thesis_fig4_3")`.

What comes back is a [`Run`](@ref): it prints where its files went, and
holds the result (`r.result`, or its fields straight off the run, e.g.
`r.hopfs`), the parameters used (`r.params`, which can be passed to another
run) and the figures (`figure(r)`, `figure(r, "onset_map.png")`). Figures
are Plots.jl plots, so `plot!(figure(r), …)` and `savefig` work. In a
script, figures are saved but not shown; pass `show = true` to show them.

## 3. Changing parameters

Pass changes as keywords, to `load_params` or straight to any function:

```julia
sim(p; etaI = -14.5)                           # a [model] parameter
sim(p; variant = "gap-all", kappavE = 0.5)     # another named model
bif(p; param1 = "etaE", range1 = [0, 10])      # an [explore] setting, found by name
sim(p; t_end = 3000, which_state = "stable")   # [simulate] settings
simfield(p; t_end = 800, c = 0.5)              # [simulate_field] and [field]
sample(p; n = 200, ranges = (etaE = [0, 10], etaI = [-30, 10]))
simfield(p; simulate_field = (k = 1.1, perturb = "cos"))   # a whole section
```

A setting is found by its name; where several sections have it (`t_end` is
in [simulate] and [simulate_field]), the function you call decides, or give
the section as a named tuple. The original parameter set is never changed,
and each set of changes gets its own results folder
(`results/default__etaI=-14.5/…`).

For a permanent set, copy `params/default.toml` to `params/my_set.toml`,
edit it, and use `load_params("my_set")`. Every result folder contains
`params_used.toml`, so `load_params("results/…/params_used.toml")` re-runs
a result exactly.

## 4. Examples

`examples/` has short scripts that use these functions, including the thesis
figures (one file per chapter):

```
julia --project=. -t auto examples/thesis_ch4_mass.jl      # Figs 4.3–4.6
julia --project=. -t auto examples/thesis_ch4_field.jl     # Figs 4.10–4.12, 4.17–4.19
julia --project=. -t auto examples/thesis_ch6_potassium.jl # Table 6.1, Figs 6.1–6.7
```

or `include("examples/thesis_ch4_mass.jl")` in the REPL, or copy blocks in.
See `examples/README.md` for the list.

## 5. From the command line (make)

The same analyses run from the shell, which suits batch runs and
servers. There are seven commands (`setup`, `test`, `analyse`, `sim`, `explore`,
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

One-off changes use `SET`: a bare `name=value` sets a `[model]` parameter,
`section.name=value` anything else:

```
make sim SET="etaI=-14.5"
make analyse MODE=bif SET="kappavI=1.0 explore.param2=kappaIE explore.range2=[10.0,40.0]"
make sim PARAMS=params/shunting.toml
make sim PARAMS=results/default__etaI=-14.5/bif_mass/params_used.toml
```

Without make: `julia --project=. -t auto scripts/run.jl <command> [mode] [file.toml] [name=value ...]`,
e.g. `scripts/run.jl analyse bif params/shunting.toml etaE=0.3`. Each
command starts a fresh Julia, so it pays the start-up cost every time;
for many runs the REPL (section 2) is much faster.

## 6. Where results go

`results/<parameter file or preset>[__<changes>]/<kind>/` (`bif_mass`, `sim_mass`, `field`, `sim_field`, …), with:

- `params_used.toml`: exact parameters of that run
- bif: `summary.txt`, `atlas.png`
- sim: `timeseries.png`, `timeseries.csv` (t, R_E, V_E, R_I, V_I)
- field: `events.csv`, `dispersion.png`, `onset_map.csv`, `onset_map.png`
- sim_field: `spacetime.png`, `spacetime_RE.csv`, `summary.txt`

`make clean` deletes the whole `results/` folder.
