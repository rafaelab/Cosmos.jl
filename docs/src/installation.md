## Quick start

Cosmos.jl requires Julia 1.11 or newer.
Neither Cosmos.jl nor its dependencies [Cosmonstants.jl](https://github.com/rafaelab/Cosmonstants.jl) and [UnitToggler.jl](https://github.com/rafaelab/UnitToggler.jl) are in the General registry, so they are installed from their repositories.
The dependencies are fetched automatically, through the `[sources]` section of `Project.toml`:
```julia
] add https://github.com/rafaelab/Cosmos.jl
```

Then:
```julia
using Cosmos
```
