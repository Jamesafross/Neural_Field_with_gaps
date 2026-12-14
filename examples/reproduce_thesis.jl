# Check every thesis preset against the numbers in the thesis (no plots),
# then redraw one figure with its check.
#
#   julia --project=. -t auto examples/reproduce_thesis.jl
# Summary in results/reproduce_summary.txt; what matches and what doesn't is
# explained in the docs ("Reproducing the thesis").

using NextGenExplorer

list_presets()                  # every preset, its figure and what it runs
reproduce()                     # numeric checks for all presets
reproduce("thesis_fig4_10")     # one preset: check, then redraw its figure
