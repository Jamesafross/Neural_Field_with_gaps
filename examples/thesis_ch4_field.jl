# Thesis Chapters 4.3–4.4: next-generation neural fields with gap junctions
# on a 1D ring. Figs 4.10–4.12 (one population, wizard-hat kernel) and
# Figs 4.17–4.19 (E–I with voltage shunts, exponential kernel).
#
#   julia --project=. -t auto examples/thesis_ch4_field.jl
# Field simulations take a minute or two each.

using NextGenExplorer

# Close to onset the patterns grow slowly (growth rate ~0.01), so these runs
# use a longer simulation and a bigger kick than the defaults.
long = (t_end = 1500.0, amplitude = 0.01)

# Fig 4.10: one population, inverted wizard hat. Bulk Hopf vs Turing–Hopf as
# the conduction speed c and kappav change: instabilities along kappavE and
# the onset map over c.
events, onset = field("thesis_fig4_10")

# The three simulations marked in Fig 4.10.
simfield("thesis_fig4_10"; c = 0.1,  kappavE = 0.85,  simulate_field = long)    # (I)   bulk oscillation
simfield("thesis_fig4_10"; c = 0.11, kappavE = 0.855, simulate_field = long)   # (II)  standing wave
simfield("thesis_fig4_10"; c = 1.0,  kappavE = 0.88,  simulate_field = long)    # (III) travelling wave

# Fig 4.11: at c = 0.11, standing waves → bulk oscillations → mixed as kappav grows.
for kv in (0.86, 1.0, 1.2)
    simfield("thesis_fig4_11"; kappavE = kv, simulate_field = long)
end

# Fig 4.12: standard wizard hat; Turing at low kappav, then Hopf and
# Turing–Hopf. (Known thesis issue with this figure: see docs, "Reproducing".)
field("thesis_fig4_12")
simfield("thesis_fig4_12")                     # at (etaE, kappavE) = (0.02, 0.3)

# Figs 4.17–4.18: E–I shunting field, all gap strengths raised together
# (the preset ties kappavI to kappavE): Turing–Hopf → standing waves.
field("thesis_fig4_18")                        # Fig 4.18 (VsynEE = 16)
field("thesis_fig4_18"; VsynEE = 15.0)         # Fig 4.17
simfield("thesis_fig4_18"; kappavE = 0.2, kappavI = 0.2, kappavEI = 0.2, simulate_field = long)

# Fig 4.19: gap configurations beyond the Turing–Hopf → travelling waves.
for (label, kE, kI, kEI) in [("a", 0.6, 0.2, 0.2), ("b", 0.2, 0.6, 0.2), ("c", 0.2, 0.2, 0.6),
                             ("d", 0.6, 0.2, 0.6), ("e", 0.6, 0.6, 0.2), ("f", 0.2, 0.6, 0.6),
                             ("g", 0.6, 0.6, 0.6)]
    println("\nFig 4.19 ($label)")
    simfield("thesis_fig4_19"; kappavE = kE, kappavI = kI, kappavEI = kEI)
end
