# NextGenExplorer

Automatic bifurcation analysis and simulation of the E–I next-generation
neural mass and field model with gap junctions (Byrne et al. 2022; Ross
thesis Ch 4.4 and 6), in Julia with BifurcationKit.

The guides explain each command and what its output means; the API pages
list every function with its docstring. In Julia, `using NextGenExplorer`
then `?name` shows the same docstrings.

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

## Where to go next

- [Getting started](getting-started.md): install, commands, workflow, interactive use
- [Parameters](parameters.md): every parameter and option
- [The model](model.md) and [Named models](models.md): equations, gap layouts, K⁺
- [Bifurcation diagrams](bifurcation-pipeline.md) and [Field instabilities](field.md)
- [Simulations](simulation.md) and the [Pipeline](pipeline.md)
- [Reproducing the thesis](reproducing.md)
- [Code layout](architecture.md): how the source is organised, and how the
  model-agnostic parts would split into their own package
