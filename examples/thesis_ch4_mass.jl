# Thesis Chapter 4.2: next-generation neural mass models with gap junctions
# (current-based synapses). Figs 4.3–4.6.
#
#   julia --project=. -t auto examples/thesis_ch4_mass.jl
# or copy any block into the REPL after `using NextGenExplorer`.
# Results go to results/thesis_fig4_*/; reproduce("thesis_fig4_3") also
# checks the numbers against the thesis.

using NextGenExplorer

# Fig 4.3: a single population; gap junctions create oscillations through a
# Hopf as kappav grows (Hopf at kappavE ≈ 0.97, beta band). Periodic-orbit
# continuation is very slow for this set (slow time constants, tau = 15), so
# it is switched off here; Fig 4.4 shows the oscillation by simulation.
bif("thesis_fig4_3"; periodic_orbits = false)

# Fig 4.4: just past that Hopf (kappavE = 1.2): beta oscillations of R, V and |Z|.
sim("thesis_fig4_4")

# Fig 4.5: E–I mass model, Hopfs in etaI for four gap-junction layouts.
bif("thesis_fig4_5a")    # (a) no gap junctions
bif("thesis_fig4_5b")    # (b) I–I gaps only (this is params/default.toml)
bif("thesis_fig4_5c")    # (c) E–E gaps only
bif("thesis_fig4_5d")    # (d) E–E and I–I gaps

# Fig 4.6: bursting, beta bursts with gamma oscillations inside each burst
# (long transient: t_end ≥ 2000).
sim("thesis_fig4_6"; t_end = 3000.0, t_plot = 400.0)
