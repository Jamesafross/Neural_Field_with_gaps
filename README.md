# Next-gen neural mass/field bifurcation explorer

Automatic bifurcation analysis and simulation of the E–I next-generation
neural mass model with gap junctions (Byrne et al. 2022; Ross thesis Ch 4.4
and 6), in Julia with BifurcationKit.

## Quick start

Install once (`make setup`, or `julia --project=. -e 'using Pkg; Pkg.instantiate()'`),
then work in Julia:

```julia
julia --project=. -t auto
julia> using NextGenExplorer
julia> p = load_params("thesis_fig4_5b")   # a thesis preset, or "default", "shunting", a file path
julia> check(p)                            # steady states + stability (instant)
julia> r = bif(p)                          # automatic bifurcation diagram (figure shown)
julia> r.hopfs                             # the Hopf points
julia> sim(p; etaI = -10)                  # time simulation, any parameter as a keyword
julia> field(p)                            # field: bulk Hopf / Turing / Turing–Hopf onsets
julia> simfield(p; kappavI = 1.0)          # field simulation on a ring
julia> sample(p; n = 200)                  # sample parameter space, label regimes
julia> reproduce("thesis_fig4_10")         # check a thesis figure and redraw it
```

Also `potassium`, `sweep`, `sensitivity`, `autoexplore` (the pipeline); `list_presets()`,
`list_models()`, and `?bif` for help on any function. Every run saves its
files in `results/<name>/<kind>/` and returns the results and figures.
After the first call everything is fast, since Julia stays compiled.

**Examples** in [examples/](examples/) reproduce the thesis figures, one
file per chapter: `julia --project=. -t auto examples/thesis_ch4_mass.jl`
(or `include` it in the REPL).

**From the shell**, for batch runs, the same analyses are make commands:

```
make analyse [MODE=bif|field|potassium|models]   make sim [FIELD=1]
make explore [MODE=sweep|sensitivity]            make pipeline [STAGE=select|events|simpast]
make reproduce PRESET=thesis_fig4_10             make test     make docs     make help
```

with `PRESET=name` or `PARAMS=file.toml`, `MODEL=name` and
`SET="etaI=-14.5 simulate.t_end=500"`. See
[getting-started.md](docs/src/getting-started.md).

## Documentation

The documentation site, with every guide and the full API from the
docstrings: **https://jamesafross.github.io/Neural_Field_with_gaps/dev/**
(rebuilt on every push to master). Build it locally with `make docs`
(output in docs/build/).

The guides are also readable here, in docs/src/:

- [getting-started.md](docs/src/getting-started.md): install, working in Julia, changing parameters, examples, make commands
- [parameters.md](docs/src/parameters.md): every parameter and option
- [model.md](docs/src/model.md): equations, state vector, steady-state method
- [bifurcation-pipeline.md](docs/src/bifurcation-pipeline.md): what `make analyse MODE=bif` does and how to read its output
- [field.md](docs/src/field.md): field instabilities (`make analyse MODE=field`), kernels, mode types
- [simulation.md](docs/src/simulation.md): choosing parameter sets, steady states and perturbations for `make sim` / `make sim FIELD=1`
- [reproducing.md](docs/src/reproducing.md): thesis presets (`PRESET=…`) and `make reproduce`, with what matches and what does not
- [pipeline.md](docs/src/pipeline.md): the whole chain in one command (`make pipeline`)
- [exploring-parameter-space.md](docs/src/exploring-parameter-space.md): sensitivity, sampling, sweeps
- [models.md](docs/src/models.md): named models (gap layouts × K⁺), E–I gaps, the analytical K⁺ model
- [potassium.md](docs/src/potassium.md): thesis Ch 6 K⁺ model, fast–slow picture
- [architecture.md](docs/src/architecture.md): code layout, and how the model-agnostic parts would split into their own package
- [roadmap.md](docs/src/roadmap.md): what comes next

Every function has a docstring: in Julia, `using NextGenExplorer` then `?name`.

## Layout

```
Project.toml   Julia package (NextGenExplorer) and its dependencies
Makefile       the make commands above
params/        parameter files (default.toml, shunting.toml, potassium.toml, potassium_thesis.toml)
src/           the NextGenExplorer module:
  core/        model-agnostic numerics (kernels, root finding, event finder, ring grid)
  model/       the E–I model (parameters, variants, equations, K⁺, field linearisation)
  analysis/    continuation, simulations, sampling, sweeps, pipeline, thesis checks
  cli/         interactive functions (bif, sim, …), parameter files, presets, the make commands
examples/      scripts reproducing the thesis figures with the interactive functions
scripts/       run.jl, the single command-line entry point used by the Makefile
test/          test suite (make test)
docs/          documentation site: guides in docs/src/, `make docs` builds it
results/       created by the commands (not committed)
legacy/        the original paper code: XPP/AUTO files, PDE and mass-model
               simulations, movies (see legacy/README.md)
```
