# Examples

Short scripts that use the interactive functions. Run one from the
repository root:

```
julia --project=. -t auto examples/thesis_ch4_mass.jl
```

or, faster for several runs, open Julia once and copy blocks in (figures
are shown as they are made):

```julia
julia --project=. -t auto
julia> using NextGenExplorer
julia> bif("thesis_fig4_5b")
julia> sim("thesis_fig4_6"; t_end = 3000.0)
```

| File | What it does |
|---|---|
| `01_getting_started.jl` | load parameters, steady states, bifurcation diagram, simulations, field onsets |
| `thesis_ch4_mass.jl` | Figs 4.3–4.6: mass models with gap junctions |
| `thesis_ch4_field.jl` | Figs 4.10–4.12 and 4.17–4.19: fields on a ring, waves and patterns |
| `thesis_ch6_potassium.jl` | Table 6.1 and Figs 6.1–6.7: extracellular K⁺ |
| `explore_parameter_space.jl` | sensitivity, sampling, sweeps, the full pipeline |
| `reproduce_thesis.jl` | check every thesis preset against the thesis numbers |

Results are saved in `results/<preset or file>[__<changes>]/<kind>/`.
