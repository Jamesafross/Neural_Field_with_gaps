# Every command runs scripts/run.jl; `make help` lists commands and modes.
PARAMS ?= params/default.toml
SET ?=
MODEL ?=
MODE ?=
STAGE ?=
FIELD ?=
PRESET ?=
ARGS = $(if $(PRESET),preset=$(PRESET),$(PARAMS)) $(if $(MODEL),variant=$(MODEL)) $(SET)
JULIA ?= julia --project=. -t auto
RUN = $(JULIA) scripts/run.jl

.PHONY: help setup test analyse sim explore pipeline reproduce docs clean

help:       ## list commands and modes
	@$(RUN) help

setup:      ## install packages (first time only)
	$(JULIA) -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

test:       ## run the test suite
	$(JULIA) -e 'using Pkg; Pkg.test()'

analyse:    ## MODE=check (default) | bif | field | potassium | models
	$(RUN) analyse $(MODE) $(ARGS)

sim:        ## mass model, or FIELD=1 for the field on a ring
	$(RUN) sim $(if $(FIELD),field,$(MODE)) $(ARGS)

explore:    ## MODE=sample (default) | sweep | sensitivity
	$(RUN) explore $(MODE) $(ARGS)

pipeline:   ## all stages, or STAGE=select | events | simpast
	$(RUN) pipeline $(STAGE) $(ARGS)

reproduce:  ## PRESET=name: check against the thesis + redraw; no PRESET: check all; MODE=check|list
	$(RUN) reproduce $(MODE) $(ARGS)

docs:       ## build the documentation site into docs/build/ (open docs/build/index.html)
	julia --project=docs -e 'using Pkg; Pkg.instantiate()'
	julia --project=docs docs/make.jl

clean:      ## delete all results
	rm -rf results
