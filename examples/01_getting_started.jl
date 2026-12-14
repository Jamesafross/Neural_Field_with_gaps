# Getting started: the interactive (REPL) workflow.
#
# Run the whole file:      julia --project=. -t auto examples/01_getting_started.jl
# or, better, step through it in the REPL (figures pop up, and every run
# after the first is fast because Julia stays compiled):
#
#   julia --project=. -t auto
#   julia> using NextGenExplorer
#   julia> include("examples/01_getting_started.jl")
#
# Every function saves its files in results/<name>/<kind>/, as the make
# commands do, and returns a `Run` holding the results and the figures.

using NextGenExplorer

# 1. Load a parameter set: a file in params/ or a thesis preset.
p = load_params("default")              # params/default.toml (I–I gap junctions)
# p = load_params("shunting")           # params/shunting.toml
# p = load_params("thesis_fig4_5b")     # a thesis preset (list_presets() shows them all)

# 2. Steady states and their stability (instant).
check(p)

# 3. Bifurcation diagram along etaI, with fold / Hopf curves in kappavI.
r = bif(p)
r.hopfs                                 # the Hopf points found
figure(r)                               # the atlas plot (also in results/default/bif_mass/)

# Change any parameter with a keyword; the run is saved under its own name.
bif(p; kappavI = 1.0, range1 = [-20.0, 0.0])

# 4. Time simulation from a perturbed steady state ([simulate] settings).
s = sim(p; etaI = -10.0, t_end = 1000.0)
s.t, s.u                                # the ODE solution

# 5. Field: where the homogeneous state loses stability (Hopf / Turing / Turing–Hopf) ...
events, onset = field(p)

# ... and a simulation on a ring, kicked along the critical mode.
res, summary = simfield(p; etaI = -10.0)
summary.label                           # e.g. "waves", "static pattern", "bulk oscillation"

# Settings that live in several sections are matched to the analysis you
# run (t_end above is [simulate] for sim and [simulate_field] for simfield);
# a whole section can also be given as a named tuple:
simfield(p; etaI = -10.0, simulate_field = (t_end = 300.0, n_wavelengths = 4))
