# Next-gen neural mass/field bifurcation explorer

Automatic bifurcation analysis and simulation of the E–I next-generation
neural mass model with gap junctions (Byrne et al. 2022; Ross thesis Ch 4.4
and 6), in Julia with BifurcationKit.

## Quick start

Seven commands, each with a mode, plus `make docs`:

```
make setup                     # first time: install packages
make test                      # test suite
make docs                      # build this documentation site (docs/build/)

make analyse                   # steady states + stability (instant)
make analyse MODE=bif          # mass model: automatic bifurcation diagram (continuation)
make analyse MODE=field        # field: bulk Hopf / Turing / Turing–Hopf onsets + onset map
make analyse MODE=potassium    # extracellular K⁺: fast–slow picture (a -potassium model)
make analyse MODE=models       # list the named models

make sim                       # mass model time series
make sim FIELD=1               # field on a ring, kicked along the critical mode

make explore                   # sample parameter space, label regimes
make explore MODE=sweep        # 2-parameter diagrams over a third parameter
make explore MODE=sensitivity  # which parameters move each bifurcation most

make pipeline                  # sample -> bifurcations -> simulate past each one
make pipeline STAGE=select     # ... or one stage: select | events | simpast

make reproduce PRESET=thesis_fig4_10   # check a thesis figure and redraw it
make reproduce MODE=list       # all thesis presets

make help                      # all commands and modes
```

Options for every command: `PARAMS=params/shunting.toml` (parameter file) or
`PRESET=thesis_fig4_18` (a named set from params/presets.toml),
`MODEL=gap-all-potassium` (named model), `SET="etaI=-14.5 simulate.t_end=500"`
(one-off changes).

No make? `julia --project=. -t auto scripts/run.jl <command> [mode] [file.toml] [name=value ...]`,
e.g. `scripts/run.jl analyse bif params/shunting.toml etaE=0.3`; `scripts/run.jl help` lists them.

## Documentation

The documentation site, with every guide and the full API from the
docstrings: **https://jamesafross.github.io/Neural_Field_with_gaps/dev/**
(rebuilt on every push to master). Build it locally with `make docs`
(output in docs/build/).

The guides are also readable here, in docs/src/:

- [getting-started.md](docs/src/getting-started.md): install, commands, workflow, interactive use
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
  cli/         parameter files, presets, the make commands
scripts/       run.jl, the single command-line entry point used by the Makefile
test/          test suite (make test)
docs/          documentation site: guides in docs/src/, `make docs` builds it
results/       created by the commands (not committed)
legacy/        the original paper code: XPP/AUTO files, PDE and mass-model
               simulations, movies (see legacy/README.md)
```
