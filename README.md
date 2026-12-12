# Next-gen neural mass/field bifurcation explorer

Automatic bifurcation analysis and simulation of the E–I next-generation
neural mass model with gap junctions (Byrne et al. 2022; Ross thesis Ch 4.4
and 6), in Julia with BifurcationKit.

## Quick start

```
make setup      # first time: install packages
make check      # steady states and their stability (seconds)
make bif        # mass model: automatic bifurcation diagram (continuation)
make sim        # mass model: time simulation, same params
make field      # field: bulk Hopf / Turing / Turing–Hopf onsets + onset map
make sensitivity  # which parameters move each bifurcation most
make sample     # sample many parameters, label regimes (patterns, waves, ...)
make sweep      # 2-parameter diagrams over a third parameter
make simfield   # field: time simulation on a ring, kicked along the critical mode
make pipeline   # sample -> bifurcations -> simulate just past each one, with summary
                #   (stages on their own: make select / make events / make simpast)
make potassium PARAMS=params/potassium.toml   # extracellular K+: fast–slow picture
make models     # list named models; use any with MODEL=..., e.g. make bif MODEL=gap-all
make test       # fast tests of the model code
make help       # list all commands
make sim SET="etaI=-14.5"                 # one-off parameter change
make bif PARAMS=params/shunting.toml      # another parameter file
```

No make? Use `julia --project=. scripts/<name>.jl [file.toml] [name=value ...]` with
name one of check, bif_mass, sim_mass, sim_field, select, events, simpast, pipeline, field, sensitivity, sample, sweep.

## Documentation

- [docs/getting-started.md](docs/getting-started.md): install, commands, workflow, interactive use
- [docs/parameters.md](docs/parameters.md): every parameter and option
- [docs/model.md](docs/model.md): equations, state vector, steady-state method
- [docs/bifurcation-pipeline.md](docs/bifurcation-pipeline.md): what `make bif` does and how to read its output
- [docs/field.md](docs/field.md): field instabilities (`make field`), kernels, mode types
- [docs/simulation.md](docs/simulation.md): choosing parameter sets, steady states and perturbations for `make sim` / `make simfield`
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
scripts/       command-line entry points used by the Makefile
test/          test suite (make test)
docs/          guides
results/       created by the commands (not committed)
legacy/        the original paper code: XPP/AUTO files, PDE and mass-model
               simulations, movies (see legacy/README.md)
```
