# Next-gen neural mass/field bifurcation explorer

Automatic bifurcation analysis and simulation of the E–I next-generation
neural mass model with gap junctions (Byrne et al. 2022; Ross thesis Ch 4.4
and 6), in Julia with BifurcationKit.

## Quick start

Seven commands, each with a mode:

```
make setup                     # first time: install packages
make test                      # test suite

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

- [docs/getting-started.md](docs/getting-started.md): install, commands, workflow, interactive use
- [docs/parameters.md](docs/parameters.md): every parameter and option
- [docs/model.md](docs/model.md): equations, state vector, steady-state method
- [docs/bifurcation-pipeline.md](docs/bifurcation-pipeline.md): what `make analyse MODE=bif` does and how to read its output
- [docs/field.md](docs/field.md): field instabilities (`make analyse MODE=field`), kernels, mode types
- [docs/simulation.md](docs/simulation.md): choosing parameter sets, steady states and perturbations for `make sim` / `make sim FIELD=1`
- [docs/reproducing.md](docs/reproducing.md): thesis presets (`PRESET=…`) and `make reproduce`, with what matches and what does not
- [docs/pipeline.md](docs/pipeline.md): the whole chain in one command (`make pipeline`)
- [docs/exploring-parameter-space.md](docs/exploring-parameter-space.md): sensitivity, sampling, sweeps
- [docs/models.md](docs/models.md): named models (gap layouts × K⁺), E–I gaps, the analytical K⁺ model
- [docs/potassium.md](docs/potassium.md): thesis Ch 6 K⁺ model, fast–slow picture
- [docs/roadmap.md](docs/roadmap.md): what comes next (field, extracellular K⁺)

Every function has a docstring: in Julia, `using NextGenExplorer` then `?name`.

## Layout

```
Project.toml   Julia package (NextGenExplorer) and its dependencies
Makefile       the make commands above
params/        parameter files (default.toml, shunting.toml, potassium.toml, potassium_thesis.toml)
src/           the NextGenExplorer module: model, config, continuation, simulation,
               field spectrum, events, sensitivity, sampling, sweeps
scripts/       run.jl, the single command-line entry point used by the Makefile
test/          test suite (make test)
docs/          guides
results/       created by the commands (not committed)
legacy/        the original paper code: XPP/AUTO files, PDE and mass-model
               simulations, movies (see legacy/README.md)
```
