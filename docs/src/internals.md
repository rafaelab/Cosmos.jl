# Internals

These names are not part of the public API and may change without notice.
Nothing in `helpers.jl` is exported or public: it holds the tables used by a model built with `tabulateData = true` (see [`CosmologicalModel`](@ref)) and the conversions between redshifts and measures, which integrate without tables and interpolate with them, selected by dispatch on the field `tables` of the model.

## Common utilities, interpolation, tables, and integrals

```@autodocs
Modules = [Cosmos]
Pages = ["common.jl", "interpolation.jl", "io.jl", "helpers.jl", "integrals.jl"]
Filter = t -> t !== Cosmos.ɄnitSys && t !== Cosmos.UnitSys
```

## Non-public names of the other files

```@autodocs
Modules = [Cosmos]
Pages = ["backgrounds.jl", "darkEnergy.jl", "darkMatter.jl", "geometry.jl", "cosmologicalModel.jl", "redshift.jl", "expansion.jl"]
Public = false
```

## Generation of the measure types

```@autodocs
Modules = [Cosmos]
Pages = ["distanceTime.jl"]
Filter = t -> t === Cosmos._measureFamilies || t === Cosmos._checkObserver || t === getfield(Cosmos, Symbol("@measureType")) || t === getfield(Cosmos, Symbol("@measureConversions"))
```
