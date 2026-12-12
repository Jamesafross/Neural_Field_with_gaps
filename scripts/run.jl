# Single entry point for every command; the Makefile calls this.
#   julia --project=. -t auto scripts/run.jl <command> [mode] [params.toml] [key=value ...]
#   julia --project=. scripts/run.jl help
using NextGenExplorer
NextGenExplorer.main(ARGS)
