PARAMS ?= params/default.toml
SET ?=
JULIA ?= julia --project=. -t auto

.PHONY: help setup check bif sim field sensitivity sample sweep simfield select events simpast pipeline test clean

help:         ## list commands
	@grep -E '^[a-z]+:.*##' Makefile | sed 's/:.*##/  -/'

setup:        ## install packages (first time only)
	$(JULIA) -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

check:        ## steady states + stability, instant
	$(JULIA) scripts/check.jl $(PARAMS) $(SET)

bif:          ## mass model: automatic bifurcation diagram (continuation)
	$(JULIA) scripts/bif_mass.jl $(PARAMS) $(SET)

sim:          ## mass model: time simulation with the same parameters
	$(JULIA) scripts/sim_mass.jl $(PARAMS) $(SET)

field:        ## field: bulk Hopf / Turing / Turing-Hopf onsets and onset map
	$(JULIA) scripts/field.jl $(PARAMS) $(SET)

sensitivity:  ## how far each parameter moves each bifurcation
	$(JULIA) scripts/sensitivity.jl $(PARAMS) $(SET)

sample:       ## sample many parameters, label regimes (patterns, waves, ...)
	$(JULIA) scripts/sample.jl $(PARAMS) $(SET)

sweep:        ## 2-parameter diagrams over a third parameter
	$(JULIA) scripts/sweep.jl $(PARAMS) $(SET)

simfield:     ## field: time simulation on a ring, kicked along the critical mode
	$(JULIA) scripts/sim_field.jl $(PARAMS) $(SET)

select:       ## pipeline 1: sample, save interesting sets as parameter files
	$(JULIA) scripts/select.jl $(PARAMS) $(SET)

events:       ## pipeline 2: steady states + bifurcations near PARAMS -> events.csv
	$(JULIA) scripts/events.jl $(PARAMS) $(SET)

simpast:      ## pipeline 3: simulate just past each bifurcation in events.csv
	$(JULIA) scripts/simpast.jl $(PARAMS) $(SET)

pipeline:     ## select -> events -> simpast for every set, with summary
	$(JULIA) scripts/pipeline.jl $(PARAMS) $(SET)

test:         ## run the test suite (fast checks of the model)
	$(JULIA) -e 'using Pkg; Pkg.test()'

clean:        ## delete all results
	rm -rf results
