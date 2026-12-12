# Simulations: parameter set, starting state, perturbation

Both simulations read the **same parameter file** as the bifurcation tools,
so a point you pick on a diagram is the point you simulate.

| Command | Model | Settings |
|---|---|---|
| `make sim` | mass (point) model | `[simulate]` |
| `make sim FIELD=1` | field on a ring (1D, periodic) | `[simulate_field]` and `[field]` |

## 1. Choosing the parameter set

```
make sim FIELD=1 PARAMS=params/shunting.toml                    # another file
make sim FIELD=1 SET="etaI=-13.9"                               # one-off change
make sim FIELD=1 SET="etaI=-13.9 simulate_field.k=1.2"          # any section.key
make sim FIELD=1 PARAMS=results/default__etaI=-13.9/field/params_used.toml   # rerun a result
```

Every result folder holds `params_used.toml`, the exact parameters it used.

## 2. Choosing the steady state

Both commands first print every (homogeneous) steady state, numbered by
R_E, with its leading growth rate and mode type, for example:

```
3 steady state(s):
  1:  R_E = 0.0213  R_I = 0.511 ...  growth = -0.0412  stable
  2:  R_E = 0.874   R_I = 1.92  ...  growth = +0.137   UNSTABLE (real)
  3:  R_E = 3.71    R_I = 4.05  ...  growth = +0.0061  UNSTABLE (turing_hopf, k = 1.31, ω = 0.42)
```

`which_state` picks one: a number from that list, or `"stable"`,
`"unstable"` (the first of each), `"lowest"`, `"highest"`.
`make analyse` prints the same list for the mass model.

## 3. Choosing the perturbation

The kick should excite what you are testing:

| `perturb` | What is added to the steady state | Use it for |
|---|---|---|
| `"eigenvector"` | a·Re(v e^{ikx}), v the leading eigenvector of the linearisation at wavenumber k (field) or of the Jacobian (mass) | testing one specific instability; the run starts *exactly* on the linear mode, so early growth matches the dispersion relation |
| `"cos"` (field) | R_E, R_I × (1 + a cos kx) | a simple spatial kick at wavenumber k |
| `"relative"` (mass) | R_E × (1 + a), R_I × (1 − a) | the old default |
| `"random"` | independent noise of size a (per grid point for the field) | seeing which mode wins on its own |
| `"none"` | nothing | checking a steady state really is one |

`amplitude` sets a. For the field, `k` chooses the wavenumber:

- `k = "critical"` (default): the fastest-growing mode of the ring at this
  steady state, e.g. k_c just past a Turing or Turing–Hopf onset, k = 0 for
  a bulk Hopf
- `k = 1.2`: that wavenumber (the nearest mode of the ring is used, and
  reported if it differs)

With `domain_length = 0` the ring length is chosen so that the target k
fits exactly `n_wavelengths` times (default 6), so the mode you ask for is
a true mode of the ring rather than an approximation.

## 4. What the field simulation reports

```
Ring L = 38.4, 128 points; target mode m = 8, k = 1.309 (wavelength 4.8)
Predicted at this k: λ = 0.00612 +0.4183i
Measured growth of the target mode: 0.00609 (predicted 0.00612)
End state: waves, dominant k = 1.309
```

The predicted λ comes from the same linearisation as `make analyse MODE=field`; the
measured growth is fitted from the amplitude of that mode during the linear
phase (for k = 0, from the peaks of the spatial mean's oscillation). Close agreement confirms that the simulation and the stability
analysis describe the same model. The end state is classified as decayed to the homogeneous state, still
near onset (the kick has not yet grown 20×: raise `t_end`), a new
homogeneous steady state, bulk oscillation, static pattern or waves.

Results in `results/<name>/sim_field/`: `spacetime.png` (R_E and R_I over
x and t, final profiles, spatial mean), `spacetime_RE.csv` and
`summary.txt`.

## How the field is simulated

The synaptic drive Ψ_AB = w_AB ⊗ R_B, delays included, is linear in R_B,
so it is integrated per Fourier mode of the ring, using the same rational
kernel transfer functions as the stability analysis (`kernel_transfer` and
`realize` in src/field.jl): for each mode, ż = A(k) z + b R̂_B and
Ψ̂ = c(k)·z. No time derivatives of R are needed. The nonlinear R and V
equations are evaluated on the grid with the mass model's own
`point_rhs!`, so current- and conductance-based synapses behave
identically in both models. Linearising the scheme about a homogeneous
state gives exactly `field_matrix` at each ring mode, which is why the
predicted and measured growth rates can be compared directly.

The potassium module is not yet supported in the field simulation.
