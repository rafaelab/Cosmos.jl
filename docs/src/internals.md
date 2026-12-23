# Internals

These names are not part of the public API and may change without notice.

```@autodocs
Modules = [Cosmos]
Pages = ["common.jl", "interpolation.jl", "io.jl"]
Filter = t -> t !== Cosmos.ɄnitSys && t !== Cosmos.UnitSys
```

```@autodocs
Modules = [Cosmos]
Pages = ["base.jl", "integrals.jl", "redshiftConversions.jl"]
Public = false
```

```@autodocs
Modules = [Cosmos]
Pages = ["distanceTime.jl"]
Filter = t -> t === Cosmos._measureFamilies || t === Cosmos._toStorage || t === Cosmos._forwardConversion
```

```@autodocs
Modules = [Cosmos]
Pages = ["densities.jl"]
Filter = t -> t === Cosmos._toPreferredUnits
```
