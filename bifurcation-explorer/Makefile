PARAMS ?= params/default.toml
SET ?=
JULIA ?= julia --project=.

.PHONY: setup check bif sim clean

setup:   ## install packages (first time only)
	$(JULIA) -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

check:   ## steady states + stability, instant
	$(JULIA) scripts/check.jl $(PARAMS) $(SET)

bif:     ## automatic bifurcation diagram of the mass model
	$(JULIA) scripts/bif_mass.jl $(PARAMS) $(SET)

sim:     ## time simulation with the same parameters
	$(JULIA) scripts/sim_mass.jl $(PARAMS) $(SET)

clean:   ## delete all results
	rm -rf results
