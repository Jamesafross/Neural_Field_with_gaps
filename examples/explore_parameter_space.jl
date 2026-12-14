# Exploring parameter space automatically: sampling, sweeps, sensitivity,
# and the full pipeline (sample → bifurcations → simulate just past each).
#
#   julia --project=. -t auto examples/explore_parameter_space.jl

using NextGenExplorer

p = load_params("default")

# Which parameters move each bifurcation along etaI the most?
events, table = sensitivity(p)

# Sample 300 points of (etaE, etaI, kappavI, c) and label each regime
# (stable, hopf, turing, turing_hopf, …).
names, X, results = sample(p; n = 300, ranges = (etaE = [0.0, 10.0], etaI = [-30.0, 10.0],
                                                 kappavI = [0.0, 1.5], c = [0.1, 10.0]))

# Fold / Hopf curves in (etaI, kappavI) for several values of etaE.
sweep(p; param3 = "etaE", values = [3.0, 5.0, 7.0])

# The whole chain, keeping 2 sets per regime; or one stage at a time.
autoexplore(p; per_label = 1, max_sims = 6)
# autoexplore(p; stage = "select")
# autoexplore(p; stage = "events")
# autoexplore(p; stage = "simpast")
