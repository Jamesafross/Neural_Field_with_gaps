# The pipeline: from parameter space to simulations

The exploration has three stages. Each one runs on its own, reads ordinary
inputs (a parameter file, or the previous stage's saved output), and saves
what the next stage needs. `make pipeline` just chains them.

| Stage | Command | Reads | Writes |
|---|---|---|---|
| 1. select | `make pipeline STAGE=select` | `[sample]`, `[pipeline]` | `results/<name>/select/<name>_setNN_<label>.toml` (complete parameter files), `sets.csv` |
| 2. events | `make pipeline STAGE=events PARAMS=<file>` | any parameter file | `results/<file>/events/steady_states.txt`, `events.csv` |
| 3. simpast | `make pipeline STAGE=simpast PARAMS=<file>` | `results/<file>/events/events.csv` | `results/<file>/simpast/<NN_type_param=value>/` + `summary.csv` |
| all | `make pipeline` | `[pipeline]` | the above for every selected set, plus `results/<name>/pipeline/summary.csv`/`.txt` |

Because stage 1 writes **complete parameter files**, any other command
works on a selected set too: `make analyse MODE=bif`, `make analyse MODE=field`, `make sim FIELD=1`,
`make sim PARAMS=results/default/select/default_set01_turing.toml`.

## What each stage does

1. **select.** Parameter space is sampled as in `make explore MODE=sample` (`[sample]`
   ranges). For each regime in `pipeline.labels` (e.g. turing,
   turing_hopf, hopf), the `per_label` samples with the smallest positive
   growth rate are kept, because those are the ones nearest an onset.
2. **events.** Every homogeneous steady state is listed with its stability,
   and every instability (bulk Hopf, Turing, Turing–Hopf, real/fold) is
   located along `explore.param1` within ± `window` × the width of
   `explore.range1` around the file's value, at the field level, with
   critical k_c and ω_c. With `continuation = true` the full mass-model
   continuation (`make analyse MODE=bif`) runs too.
3. **simpast.** If the parameter set itself is already unstable with a
   wanted mode (true for most selected sets), it is simulated first, from
   that state and its critical mode. Then, for each bifurcation in events.csv whose type is in
   `types`, param1 is moved `offset` × range width onto the unstable side,
   the steady state that has just lost stability is taken, kicked along
   the critical eigenvector at k_c (`[simulate_field]` with
   `perturb = "eigenvector"`, `k = "critical"`) and simulated on a ring
   that fits k_c exactly. The summary lists the predicted and measured
   growth, the end state (static pattern, waves, bulk oscillation,
   homogeneous) and its dominant wavenumber. You can edit events.csv by
   hand (delete rows, change a value) before running simpast.

## Examples

```
make pipeline                                   # all stages, sampling first
make pipeline SET="pipeline.source=current"     # skip select: just this file
make pipeline PARAMS=params/shunting.toml SET="pipeline.per_label=1 sample.n=200"

make pipeline STAGE=select                                     # stage by stage
make pipeline STAGE=events  PARAMS=results/default/select/default_set01_turing.toml
make pipeline STAGE=simpast PARAMS=results/default/select/default_set01_turing.toml
make pipeline STAGE=simpast PARAMS=params/shunting.toml SET="simulate_field.t_end=4000"
```

Overrides change the results folder name (`results/<file>__<overrides>/`).
`make pipeline STAGE=simpast` first looks for events.csv under the same overrides, then
under the plain file name, so `make pipeline STAGE=events PARAMS=x.toml` followed by
`make pipeline STAGE=simpast PARAMS=x.toml SET="simulate_field.t_end=5000"` works. To use
any other events list: `SET='pipeline.events_file="path/to/events.csv"'`.

Tips: raise `simulate_field.t_end` if runs end before the pattern
saturates (growth just past an onset is slow; a larger `offset` makes it
faster); lower `sample.n` for a quick first look; `max_sims` caps the run
time.
