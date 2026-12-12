# Core (model-agnostic)

Numerics that know nothing about the E–I model: kernels as transfer
functions and their state-space realisation, scalar root finding, the
continuation-free event finder, the ring grid and tied parameter lenses.
These are the pieces that would move into a separate package (see
[Code layout](../architecture.md)).

```@autodocs
Modules = [NextGenExplorer]
Pages = ["core/roots.jl", "core/kernels.jl", "core/events.jl", "core/ring.jl", "core/tied_lens.jl"]
```
