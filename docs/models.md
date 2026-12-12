# Named models (`MODEL=...`)

Every model is a **gap-junction layout** combined with an optional
**extracellular K⁺ model**. Pick one by name, either in the params file

```toml
[model]
variant = "gap-ii-potassium"
```

or for a single run, with any command:

```
make analyse MODE=bif MODEL=gap-all
make explore MODE=sample MODEL=nogap-potassium PARAMS=params/potassium.toml
make analyse MODE=models          # list them
```

| Name | Gap junctions | K⁺ | Extra states |
|---|---|---|---|
| `nogap` | none | – | 0 |
| `gap-ii` (default) | I–I (`kappavI`) | – | 0 |
| `gap-all` | E–E (`kappavE`), I–I (`kappavI`), E–I (`kappavEI` = κv_IE) | – | 0 |
| `nogap-potassium` | none | analytical | 1 (K) |
| `gap-ii-potassium` | I–I | analytical | 1 |
| `gap-all-potassium` | all three | analytical | 1 |
| `gap-ii-potassium-thesis` | I–I | thesis Ch 6 sigmoids | 4 (K, η_E, η_I, κv_I) |

Synapse type (`synapses = "current"` or `"conductance"`) is a separate
setting, so every name works with both.

**One params file for all models.** Gap strengths a model does not have are
set to 0, whatever the file says. If `[explore]` or `[sweep]` asks for a
parameter the model lacks (e.g. `kappavI` with `nogap`), it is replaced by
another parameter with a note, and `[sample.ranges]` entries the model lacks
are skipped. Results go to `results/<params>__variant=<name>/…`, so models
never overwrite each other.

Files without `variant` behave as before: `gap-ii`, or
`gap-ii-potassium-thesis` if they still have `[potassium] enabled = true`.

## E–I gap junctions (`gap-all`)

A gap junction between neuron i in population A and the neurons of B adds
κ(V_B − v_i) to its voltage equation. Under the Lorentzian ansatz that gives,
with one symmetric strength κv_EI = κv_IE,

```
τ_E dR_E/dt ∋ −κv_EI R_E        τ_E dV_E/dt ∋ κv_EI (V_I − V_E)
τ_I dR_I/dt ∋ −κv_EI R_I        τ_I dV_I/dt ∋ κv_EI (V_E − V_I)
```

The same-population gaps (κv_E, κv_I) only appear in the rate equations,
because their voltage term κv(V_A − V_A) vanishes. All gaps are local (inside
the mean field), so the field spectrum includes them through the local
Jacobian. The exact steady-state finder still works: with E–I gaps, R_I times
the E voltage residual is a cubic in R_I (see [model.md](model.md)).

## Analytical K⁺ model (`-potassium`)

One slow variable, K = extracellular K⁺ relative to rest:

```
τ_K dK/dt = −δ_K (K − 1) + γ_K (R_E + R_I)      [+ D_K ∇²K in the field]
η_A  = etaA + g_KA ln K                        (A = E, I)
κv_X = kappavX · exp(s_K (K − 1))              (every gap the layout has)
```

`etaE`, `etaI` and the `kappav*` values in `[model]` are the values at rest
(K = 1). Parameters live in `[potassium]`:

| Key | Meaning | Default |
|---|---|---|
| `tauK` | K⁺ time constant (slow) | 1000 |
| `deltaK` | clearance back to rest (pumps, glia) | 1 |
| `gammaK` | K⁺ release per unit firing rate | 10 |
| `gKE`, `gKI` | η shift per unit ln K | 1, 1 |
| `sK` | gap sensitivity to K, signed | −1 |
| `DK` | K⁺ diffusion (field only) | 1 |

That is 6 parameters (7 with diffusion), against 18 for the thesis model.

**Why these forms.**

- *Drive.* A K⁺ leak g_K(v − E_K) in the QIF neuron only shifts the constant
  drive, so a change in E_K = (RT/F) ln(K_o/K_i) enters exactly as a change in
  η, proportional to ln K. Nothing is fitted.
- *Gaps.* Cx36, the interneuron gap-junction protein, has no known direct
  dependence on K⁺. It is gated by intracellular pH: alkalosis closes it
  (midpoint pH ≈ 7.86, about 28 % conductance at pH 8.2), and acidosis
  opens it slightly, to about 110–128 %
  ([González-Nieto et al. 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2579396),
  [Rimkutė et al. 2018](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5906587/)).
  [Martinet et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5382286),
  which the thesis follows, assumes instead that K⁺-linked acidification
  closes I–I gaps, and says this could not be tested. Resting pH lies well
  below the gate's midpoint, where conductance changes smoothly, so a
  smooth exponential factor is used, with a **signed** s_K: s_K < 0 means K
  closes gaps (Martinet/thesis), s_K > 0 means K opens them (acidified Cx36).
  The direction becomes a parameter to continue in, not an assumption.
- *Instant response.* η and κv follow K directly, so K is the only slow
  timescale, and steady states are analytical: K = 1 + γ_K(R_E + R_I)/δ_K.
  The dispersion relation gains one row.

**Checks (Python, `params/potassium.toml`, s_K = −1).** One steady state for
γ_K in [0, 40]. It loses stability in a Hopf near γ_K ≈ 1 (ω ≈ 0.08/ms,
≈ 13 Hz) and regains it near γ_K ≈ 19 (ω ≈ 0.18/ms, ≈ 29 Hz). At the default
γ_K = 10, K ≈ 1.51 and ω ≈ 0.140/ms (≈ 22 Hz). With s_K = +1 a second steady
state appears for γ_K ≳ 5. These values are in `test/runtests.jl`.

The thesis model (`gap-ii-potassium-thesis`, `params/potassium_thesis.toml`)
is documented in [potassium.md](potassium.md).
