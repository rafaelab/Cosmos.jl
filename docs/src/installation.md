## Quick start

Cosmos.jl requires Julia 1.10 or newer.
Neither Cosmos.jl nor its dependency [Cosmonstants.jl](https://github.com/rafaelab/Cosmonstants.jl) is in the General registry, so both are installed from their repositories.

On Julia 1.11 and newer, Cosmonstants.jl is fetched automatically (through the `[sources]` section of `Project.toml`):
```julia
] add https://github.com/rafaelab/Cosmos.jl
```

On Julia 1.10, `[sources]` is not supported, so Cosmonstants.jl must be added first:
```julia
] add https://github.com/rafaelab/Cosmonstants.jl
] add https://github.com/rafaelab/Cosmos.jl
```

Then:
```julia
using Cosmos
```
