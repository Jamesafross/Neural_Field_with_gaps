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

## [explore] (used by `make analyse MODE=bif`)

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

## Model variant and K⁺ (see [models.md](models.md))

| Name | Section | Meaning |
|---|---|---|
| `variant` | [model] | named model: `nogap`, `gap-ii` (default), `gap-all`, `nogap-potassium`, `gap-ii-potassium`, `gap-all-potassium`, `gap-ii-potassium-thesis`; or `make … MODEL=<name>` |
| `kappavEI` | [model] | E–I gap-junction strength (κv_IE), used by the `gap-all` variants |
| `tauK` | [potassium] | K⁺ time constant (slow) |
| `deltaK` | [potassium] | clearance back to rest (pumps, glia) |
| `gammaK` | [potassium] | K⁺ release per unit firing rate |
| `gKE`, `gKI` | [potassium] | η shift per unit ln K, E and I |
| `sK` | [potassium] | gap sensitivity to K (signed) |
| `DK` | [potassium] | K⁺ diffusion (field only) |

The thesis K⁺ model (`gap-ii-potassium-thesis`) uses the sigmoid parameters
in `params/potassium_thesis.toml`; see [potassium.md](potassium.md).

## [simulate] (used by `make sim`)

| Name | Meaning |
|---|---|
| `t_end` | simulation length |
| `t_plot` | length of the final window used for the plot and the summary |
| `save_every` | output time step |
| `initial` | `"steady_state"` or a list of numbers, one per state (12; 13 with the analytical K⁺ model; 16 with the thesis one; order in [model.md](model.md)) |
| `which_state` | which steady state to start from: a number (as listed by `make analyse` / `make sim`, 1 = lowest R_E), `"stable"`, `"unstable"`, `"lowest"` or `"highest"` |
| `perturb` | `"relative"` (R_E × (1+a), R_I × (1−a)), `"eigenvector"` (along the leading eigenvector of the Jacobian: the mode that grows, or decays slowest), `"random"` or `"none"` |
| `amplitude` | size a of the kick (the old key `perturbation` still works and means `perturb = "relative"`) |
| `seed` | random seed for `perturb = "random"` |

Note that a slowly growing oscillation can need a long `t_end`: with the
default parameters the steady state is a weakly unstable focus and the large
oscillation only appears after ~1000 time units.

## [simulate_field] (used by `make sim FIELD=1` and `make pipeline`)

See [simulation.md](simulation.md) for how the field simulation works.

| Name | Meaning |
|---|---|
| `t_end`, `save_every` | simulation length and output step |
| `n_x` | grid points on the ring (even), or `"auto"` (spacing ≤ smallest σ / 2) |
| `domain_length` | ring length L; 0 = choose L so the target k fits exactly `n_wavelengths` times |
| `n_wavelengths` | see above (default 6; for k = 0 the ring is n_wavelengths × 2π × the largest σ) |
| `which_state` | homogeneous steady state to start from, as in [simulate] |
| `k` | target wavenumber: `"critical"` (fastest-growing ring mode at this state) or a number (nearest ring mode is used) |
| `perturb` | `"eigenvector"` (exactly the linear mode at k, from the dispersion relation), `"cos"` (R × (1 + a cos kx)), `"random"` (R × (1 + a ξ(x))) or `"none"` |
| `amplitude`, `seed` | size of the kick; random seed |

## [pipeline] (used by `make pipeline`)

See [pipeline.md](pipeline.md).

| Name | Meaning |
|---|---|
| `source` | `"sample"`: pick parameter sets from a [sample] run; `"current"`: use the file as it is |
| `labels`, `per_label` | regimes to keep from the sample, and how many sets per regime (nearest onset first) |
| `window` | bifurcations are searched along `explore.param1` within ± window × width of `explore.range1` |
| `n_events` | grid used to locate them (then refined by bisection) |
| `types` | bifurcation types to simulate past (`hopf`, `turing`, `turing_hopf`, `real`, `short_wave`) |
| `offset` | how far past each bifurcation, × width of `explore.range1` |
| `max_sims` | cap on the number of simulations |
| `events_file` | for `make pipeline STAGE=simpast`: an events.csv to use instead of this file's own |
| `simulate_set` | also simulate the parameter set itself when it is already unstable with a wanted mode |
| `continuation` | also run the full mass-model continuation (`make analyse MODE=bif`) for each set |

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
make analyse MODE=bif SET="synapses=conductance explore.param1=etaE explore.range1=[-2.0,6.0]"
```
