# API

```@meta
DocTestSetup = quote
    using Cosmos
end
```

## Unit systems

```@docs
Cosmos.ɄnitSys
Cosmos.UnitSys
```

## Background cosmologies

```@autodocs
Modules = [Cosmos]
Pages = ["base.jl"]
Private = false
```

## Cosmological models

```@autodocs
Modules = [Cosmos]
Pages = ["cosmologicalModel.jl", "defaultCosmology.jl"]
```

## Redshift and scale factor

```@autodocs
Modules = [Cosmos]
Pages = ["redshift.jl"]
```

## Distance and time measures

```@autodocs
Modules = [Cosmos]
Pages = ["distanceTime.jl"]
Filter = t -> t !== Cosmos._measureFamilies && t !== Cosmos._toStorage && t !== Cosmos._forwardConversion
```

## Conversion methods

```@autodocs
Modules = [Cosmos]
Pages = ["redshiftConversions.jl"]
Private = false
```

## Background quantities

```@autodocs
Modules = [Cosmos]
Pages = ["background.jl"]
```

## Densities

```@autodocs
Modules = [Cosmos]
Pages = ["densities.jl"]
Filter = t -> t !== Cosmos._toPreferredUnits
```
