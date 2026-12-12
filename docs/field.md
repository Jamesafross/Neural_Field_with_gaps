# Field instabilities (`make analyse MODE=field`)

## What is computed

The field model replaces the point-model synaptic input R_B by

```
Ψ_AB(x,t) = ∫ w_AB(x − y) R_B(y, t − |x − y|/c) dy
```

For a perturbation e^{λt + ikx} of a homogeneous steady state, this becomes
Ŵ_AB(k, λ) R_B. For the kernels in the thesis, Ŵ is a **rational function of
λ** (the same fact that gives the brain-wave PDE form), so it is written as a
small linear system driven by R_B. For each k, the whole spectrum is then
the eigenvalues of one finite matrix (`field_matrix`): delays are exact, no
roots can be missed, and no time derivatives of R are needed.

| kernel | w(x) | ∫w | Ŵ (B = 1 + σλ/c, q = σk) |
|---|---|---|---|
| `exponential` | e^{−\|x\|/σ}/(2σ) | 1 | B/(B² + q²) |
| `wizard_hat` | (\|x\|/σ − 1) e^{−\|x\|/σ}/σ | 0 | 2(B² − q²)/(B² + q²)² − 2B/(B² + q²) |

`c = inf` removes delays. Homogeneous steady states solve the point model
with each κ_AB multiplied by ∫w_AB (so a balanced wizard hat removes the
synaptic term at steady state, as in Byrne et al. 2022).

## Instability types

The leading eigenvalue λ(k) over k ∈ [0, k_max] decides the type:

| type | k | λ | meaning |
|---|---|---|---|
| `hopf` | 0 | complex | bulk oscillation (synchronous across space) |
| `real` | 0 | real | fold / branch point of the homogeneous state |
| `turing` | > 0 | real | static spatial pattern with wavelength 2π/k |
| `turing_hopf` | > 0 | complex | travelling or standing waves |
| `short_wave` | = k_max | any | growth keeps increasing with k: no preferred pattern size |
| `fold` | – | – | two homogeneous states appear or disappear |

Linear analysis cannot tell travelling from standing waves past a
Turing–Hopf point; that needs a simulation (or amplitude equations).

`short_wave` usually means the local dynamics (for example gap-junction-
driven oscillations) are unstable on their own: at short wavelengths the
kernel no longer couples neighbours, so nothing selects a pattern size.
Raise `k_max` to confirm that the growth really saturates rather than
peaking just past the range.

## Output

`results/<name>/field/`:
- `events.csv`: every instability along `param1` (type, location, k_c, ω_c)
- `dispersion.png`: Re λ(k) just before (dotted) and after (solid) each one
- `onset_map.csv/.png`: onsets of each type in the (param1, param2) plane

The onset map is computed on a grid of `param2` values (`field_scan.n2`),
each refined by bisection along `param1`: robust, and each point is exact to
bisection precision, but curves are sampled rather than continued.

## Checks

Against an independent Python implementation:
- k = 0, no delays: the spectrum equals the point model's eigenvalues;
- the realisation reproduces Ŵ(k, λ) at complex λ;
- 1-population wizard-hat model of Byrne et al. (2022) Fig 8 (c = 0.11):
  Turing–Hopf onset at κv ≈ 0.85 with k ≈ 1.75 (paper: TH point at κv = 0.855);
- `params/shunting.toml`: Turing–Hopf at etaE ≈ 0.313, k ≈ 1.5, ω ≈ 0.141
  (thesis Fig 6.2 reports a Turing–Hopf with |k| ≈ 1.1 for its parameters);
- `params/default.toml` along etaI: slow bulk Hopf (ω ≈ 0.05), a static Turing
  band near k ≈ 0.2 around etaI ≈ 5, and fast (ω ≈ 4) gap-junction-driven
  short-wave growth.
