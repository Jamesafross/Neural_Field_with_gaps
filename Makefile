PARAMS ?= params/default.toml
SET ?=
MODEL ?=
ARGS = $(if $(MODEL),variant=$(MODEL)) $(SET)
JULIA ?= julia --project=. -t auto

.PHONY: help models setup check bif sim field sensitivity sample sweep potassium test clean

help:         ## list commands
	@grep -E '^[a-z]+:.*##' Makefile | sed 's/:.*##/  -/'

models:       ## list the named model variants (use with MODEL=name)
	$(JULIA) -e 'using NextGenExplorer; for (k, v) in sort(collect(NextGenExplorer.MODELS)); println(rpad(k, 26), v.doc); end'

setup:        ## install packages (first time only)
	$(JULIA) -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

check:        ## steady states + stability, instant
	$(JULIA) scripts/check.jl $(PARAMS) $(ARGS)

bif:          ## mass model: automatic bifurcation diagram (continuation)
	$(JULIA) scripts/bif_mass.jl $(PARAMS) $(ARGS)

sim:          ## mass model: time simulation with the same parameters
	$(JULIA) scripts/sim_mass.jl $(PARAMS) $(ARGS)

field:        ## field: bulk Hopf / Turing / Turing-Hopf onsets and onset map
	$(JULIA) scripts/field.jl $(PARAMS) $(ARGS)

sensitivity:  ## how far each parameter moves each bifurcation
	$(JULIA) scripts/sensitivity.jl $(PARAMS) $(ARGS)

sample:       ## sample many parameters, label regimes (patterns, waves, ...)
	$(JULIA) scripts/sample.jl $(PARAMS) $(ARGS)

sweep:        ## 2-parameter diagrams over a third parameter
	$(JULIA) scripts/sweep.jl $(PARAMS) $(ARGS)

test:         ## run the test suite (fast checks of the model)
	$(JULIA) -e 'using Pkg; Pkg.test()'

potassium:    ## extracellular K+: steady states + fast-slow diagram (PARAMS=params/potassium.toml or a -potassium MODEL)
	$(JULIA) scripts/potassium.jl $(PARAMS) $(ARGS)

clean:        ## delete all results
	rm -rf results
