# Thesis Chapter 6: E–I shunting field with I–I gap junctions and
# extracellular potassium (the thesis K⁺ model, variant
# "gap-ii-potassium-thesis"). Table 6.1, Figs 6.1–6.7.
#
#   julia --project=. -t auto examples/thesis_ch6_potassium.jl

using NextGenExplorer

# Table 6.1 values without K⁺ (= params/shunting.toml): mass and field onsets in etaE.
bif("thesis_table6_1_noK")
field("thesis_table6_1_noK")

# Fig 6.1: with K⁺, a bulk Hopf (k = 0) as kappaEE grows (the other
# couplings scale with it, as in Table 6.1).
field("thesis_fig6_1")

# Fig 6.2: Turing–Hopf → standing waves.
field("thesis_fig6_2")
simfield("thesis_fig6_2"; perturb = "cos", k = 1.1, amplitude = 0.01)

# Fig 6.3: extra homogeneous steady states as the K⁺ release A1 grows
# (1 state for A1 ≲ 1.6, 3 above).
check("thesis_fig6_3"; A1 = 1.0)
check("thesis_fig6_3"; A1 = 2.0)

# Fig 6.4: simulations at high K⁺ release (~100 Hz) and low (beta, ~25 Hz).
simfield("thesis_fig6_3"; A1 = 2.0)
simfield("thesis_fig6_3"; A1 = 0.1)

# Fig 6.5: low clearance delta → three states, fast high-K waves; high delta → beta waves.
simfield("thesis_fig6_5"; delta = 0.09)
simfield("thesis_fig6_5"; delta = 0.8)

# Fig 6.6: K⁺ diffusion barely matters.
simfield("thesis_fig6_6"; A4 = 0.01)
simfield("thesis_fig6_6"; A4 = 0.8)

# Fig 6.7: front from the intermediate-K to the high-K state. The thesis
# starts from a central Gaussian bump; that initial condition is not built
# in yet, so this starts from the second steady state with a random kick.
simfield("thesis_fig6_7"; which_state = 2, perturb = "random", amplitude = 0.05)

# Our analytical K⁺ model with the same neural values (not in the thesis).
bif("table6_1_k_analytical")
potassium("table6_1_k_analytical")
