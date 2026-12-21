# API

```@meta
DocTestSetup = quote
    using Cosmos
end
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
Filter = t -> t !== Cosmos._measureFamilies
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
```

## Extensions of Cosmology.jl types

```@autodocs
Modules = [Cosmos]
Pages = ["cosmologyExtensions.jl"]
```
