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

## Background, dark energy, dark matter, and geometry

```@autodocs
Modules = [Cosmos]
Pages = ["backgrounds.jl", "darkEnergy.jl", "darkMatter.jl", "geometry.jl"]
Private = false
```

## Cosmological models

```@autodocs
Modules = [Cosmos]
Pages = ["cosmologicalModel.jl"]
Private = false
```

```@autodocs
Modules = [Cosmos]
Pages = ["defaultCosmology.jl"]
```

## Redshift and scale factor

```@autodocs
Modules = [Cosmos]
Pages = ["redshift.jl"]
Private = false
```

## Distance and time measures

```@autodocs
Modules = [Cosmos]
Pages = ["distanceTime.jl"]
Filter = t -> t !== Cosmos._measureFamilies && t !== Cosmos._checkObserver && t !== getfield(Cosmos, Symbol("@measureType")) && t !== getfield(Cosmos, Symbol("@measureConversions"))
```

## Expansion rate and ages

```@autodocs
Modules = [Cosmos]
Pages = ["expansion.jl"]
Private = false
```

## Densities

```@autodocs
Modules = [Cosmos]
Pages = ["densities.jl"]
```
