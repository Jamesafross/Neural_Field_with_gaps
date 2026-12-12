# Parameter files

One TOML file holds everything for a run. All commands read the same
`[model]` section, so simulations always match the bifurcation runs.

## [model]

Index convention: `XAB` means **onto population A from population B**
(e.g. `kappaEI` is the I → E connection).

| Name | Meaning | Default file | Notes |
|---|---|---|---|
| `synapses` | `"current"` or `"conductance"` | current | conductance = voltage shunts (thesis Ch 4.4/6) |
| `tauE`, `tauI` | membrane time constants | 1, 1 | |
| `DeltaE`, `DeltaI` | heterogeneity: half-width of the Lorentzian of drives (γ in Byrne et al.) | 0.5, 0.5 | |
| `etaE`, `etaI` | mean background drive (η₀) | 5, −3 | |
| `kappavE`, `kappavI` | gap-junction strength within each population | 0, 0.5 | I–I only by default |
| `kappaEE`, `kappaEI`, `kappaIE`, `kappaII` | synaptic strengths | 15, −15, 25, −15 | current model: sign gives E/I; conductance model: all ≥ 0, sign comes from `Vsyn` |
| `alphaEE` … `alphaII` | synaptic rate constants (1/time-to-peak of the α-function) | 0.2, 0.07, 0.1, 0.06 | |
| `VsynEE` … `VsynII` | synaptic reversal potentials | 0 (unused) | only used when `synapses = "conductance"` |

Default values: Byrne et al. (2022) Fig 6, with gap junctions moved to I–I.

## [explore] (used by `make bif`)

| Name | Meaning |
|---|---|
| `param1`, `range1` | main parameter and its range (equilibria, periodic orbits) |
| `param2`, `range2` | second parameter for fold / Hopf curves |
| `n_seeds` | how many values of `param1` to search for steady states |
| `periodic_orbits` | continue periodic orbits from Hopf points (slowest part; set false for a quick look) |
| `max_steps`, `max_steps_codim2`, `max_steps_po` | step limits per branch / curve / orbit branch |
| `ds`, `dsmax` (optional) | initial / maximum continuation step |
| `switch_at_codim2` (optional) | follow curves out of BT / ZH / HH points |
| `verbosity` (optional) | BifurcationKit output, 0–3 |

Any `[model]` name can be `param1` or `param2`.

## [simulate] (used by `make sim`)

| Name | Meaning |
|---|---|
| `t_end` | simulation length |
| `t_plot` | length of the final window used for the plot and the summary |
| `save_every` | output time step |
| `initial` | `"steady_state"` or a list of 12 numbers (state order in [model.md](model.md)) |
| `which_state` | if several steady states exist, which one to start near (1 = lowest R_E) |
| `perturbation` | relative kick to R_E (+) and R_I (−) away from the steady state |

Note that a slowly growing oscillation can need a long `t_end`: with the
default parameters the steady state is a weakly unstable focus and the large
oscillation only appears after ~1000 time units.

## [field], [field_scan], [sensitivity], [sample], [sweep]

See the comments in `params/default.toml`, and [field.md](field.md) and
[exploring-parameter-space.md](exploring-parameter-space.md) for what each
does. Field parameters: `kernel` (or `kernelEE` … per connection),
`sigmaEE` … `sigmaII`, `c` (`inf` = no delays), `k_max`, `n_k`,
`domain_length`.

## Command-line overrides

`name=value` or `section.name=value`, several separated by spaces. Numbers,
booleans and lists are parsed as TOML; anything else as text:

```
make bif SET="synapses=conductance explore.param1=etaE explore.range1=[-2.0,6.0]"
```
