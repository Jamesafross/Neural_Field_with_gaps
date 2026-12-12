# Next-gen neural mass/field bifurcation explorer

Automatic bifurcation analysis and simulation of the E–I next-generation
neural mass model with gap junctions (Byrne et al. 2022; Ross thesis Ch 4.4
and 6), in Julia with BifurcationKit.

## Quick start

```
make setup      # first time: install packages
make check      # steady states and their stability (seconds)
make bif        # automatic bifurcation diagram  -> results/default/bif_mass/
make sim        # time simulation, same params   -> results/default/sim_mass/
make sim SET="etaI=-14.5"                 # one-off parameter change
make bif PARAMS=params/shunting.toml      # another parameter file
```

No make? Use `julia --project=. scripts/<check|bif_mass|sim_mass>.jl [file.toml] [name=value ...]`.

## Documentation

- [docs/getting-started.md](docs/getting-started.md): install, commands, workflow, interactive use
- [docs/parameters.md](docs/parameters.md): every parameter and option
- [docs/model.md](docs/model.md): equations, state vector, steady-state method
- [docs/bifurcation-pipeline.md](docs/bifurcation-pipeline.md): what `make bif` does and how to read its output
- [docs/roadmap.md](docs/roadmap.md): what comes next (field, extracellular K⁺)

Every function has a docstring: in Julia, `using NextGenExplorer` then `?name`.

## Layout

```
params/        parameter files (default.toml, shunting.toml)
src/           the NextGenExplorer module: model, config, explorer, simulation
scripts/       command-line entry points used by the Makefile
docs/          guides
results/       created by the commands
```
