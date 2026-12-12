# Reproducing the thesis (presets)

`params/presets.toml` holds named parameter sets, one per thesis figure or
result (Ross 2025, Ch 4 and Ch 6), with and without extracellular K⁺. Any
command takes `PRESET=name` instead of `PARAMS=file`:

```
make reproduce MODE=list                    # every preset, its figure and command
make reproduce PRESET=thesis_fig4_10        # check the numbers, then redraw the figure
make reproduce MODE=check PRESET=thesis_fig6_1   # numbers only
make reproduce                              # check every preset (no plots); summary in results/reproduce_summary.txt
make analyse MODE=bif PRESET=thesis_fig4_5b # any other command on a preset
make sim FIELD=1 PRESET=thesis_fig4_19 SET="kappavE=0.6"
```

Results go to `results/<preset>/…`; the checks to
`results/<preset>/reproduce/check.txt`.

## Presets

| Preset | Thesis | Model |
|---|---|---|
| `thesis_fig4_3`, `thesis_fig4_4` | Fig 4.3–4.4: single population, Hopf in κv, beta oscillation | current synapses, 1 population (E only, I switched off) |
| `thesis_fig4_5a` … `d` | Fig 4.5: E–I mass model, Hopfs in η_I for four gap layouts | current synapses |
| `thesis_fig4_6` | Fig 4.6: bursting simulation | as 4.5d |
| `thesis_fig4_10`, `thesis_fig4_11` | Fig 4.10–4.11: 1-pop field, inverted wizard hat, Hopf / Turing–Hopf vs c and κv | current, wizard hat |
| `thesis_fig4_12` | Fig 4.12: standard wizard hat, Turing bumps | current, wizard hat |
| `thesis_fig4_18`, `thesis_fig4_19` | Fig 4.17–4.19: E–I shunting field, all gap types | conductance, exponential |
| `thesis_table6_1_noK` | Table 6.1 values without K⁺ | conductance (= shunting.toml) |
| `thesis_fig6_1` … `thesis_fig6_7` | Ch 6 with the thesis K⁺ model | `gap-ii-potassium-thesis` |
| `table6_1_k_analytical` | Table 6.1 with our analytical K⁺ model | `gap-ii-potassium` |

2D results (Figs 4.13–4.16, 4.20–4.24, 6.8–6.14) are not included: the
field tools are 1D.

## What the checks say (current state)

17 of 22 numeric checks match the thesis; one more is a known error in the
thesis (marked `KNOWN`, counted as passing, the model's value taken as
correct). The rest:

| Preset | Thesis | This model | Likely reason |
|---|---|---|---|
| `thesis_fig4_5a` | Hopf at η_I ≈ −6 | −4.89 | read off the diagram; the other Hopf (≈ 7 → 6.84) and those of 4.5b/d match |
| `thesis_fig4_18` (Fig 4.17) | k = 0 Hopf at all κv = 0.19 with VsynEE = 15 | Turing–Hopf first at 0.234, bulk Hopf only at ≈ 0.41 | the Fig 4.18 Turing–Hopf matches (0.208, k = 1.46 vs 0.19, 1.36); caption signs of VsynEI/IE are ambiguous |
| `thesis_fig6_2` | Turing–Hopf with k ≈ 1.1 near κEE = 2.9 | leading mode k ≈ 0.45 | Ch 6 captions cite the wrong table (C.1 is the Ch 5 GA table) |
| `thesis_fig6_3` | extra states appear at A1 ≈ 1.6 | A1 ≈ 1.93 | probably different Thesis_Code values (τ's) |

**Known thesis issue, Fig 4.12** (`known_thesis_issue = true`): the
thesis's Turing curve is known to be slightly wrong. The model puts the
Turing onset at η0 ≈ 0.23 for κv = 0.3, not ≈ 0, and that value is taken as
correct. Likely cause: the delays play no part (same result with c = ∞),
but setting Δ = 0.25 instead of the caption's γ = 0.5 moves the onset to
η0 ≈ −0.02, matching the thesis figure. So the figure was most likely
computed with a different Δ (or a factor-2 difference in the Lorentzian
width or kernel normalisation) from the caption. Fig 4.10, with the same
γ = 0.5, matches the thesis, so the difference is specific to that run.

Several values come from Thesis_Code rather than the thesis text (the β
time constants of the K⁺ model) and some are marked `unconfirmed` in the
preset; `make reproduce` prints these notes.

## Writing a preset

```toml
[my_result]
description = "…"
figure = "Fig X (p. N)"
variant = "gap-all"               # named model
command = "field"                 # check | bif | field | sim | simfield: how to redraw it
same_as = "thesis_fig4_18"        # optional: inherit another preset, then override
base = "default.toml"             # optional: starting parameter file
runs = [0.86, 1.0]                # optional: several redraws (number = param1, or {key = value})
[my_result.model]                 # any section of a params file: [model], [field], [potassium], …
kappavE = 0.6
[my_result.vary]                  # becomes [explore]: param1, range1, param2, range2
param1 = "kappavE"
range1 = [0.0, 0.4]
[my_result.tie]                   # optional: move these with param1 by fixed ratios (checks only)
kappavI = 1.0
[my_result.expect]                # notes printed by make reproduce
thesis = "what the thesis reports"
[[my_result.check]]               # numeric checks
kind = "event"                    # event | state | n_states
type = "turing_hopf"              # hopf, fold, real, turing, turing_hopf
at = 0.19
tol = 0.02
k = 1.36                          # optional, with k_tol; omega / omega_tol
set = ["VsynEE=15.0"]             # optional changes for this check only
known_thesis_issue = false        # true: a known error in the thesis; reported as KNOWN, not FAIL
```

Event checks find *every* crossing, including a second instability of a
state that is already unstable (e.g. the Hopf at η_I ≈ 3 in Fig 4.5b, or a
Turing–Hopf band beyond a bulk Hopf), not only the first loss of stability.
`[tie]` is used by the checks only; `make analyse MODE=bif` still varies
param1 alone.
