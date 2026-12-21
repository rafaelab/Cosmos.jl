# Cosmos.jl

[![Build Status](https://github.com/rafaelab/Cosmos.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/rafaelab/Cosmos.jl/actions)
[![Documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://rafaelab.github.io/Cosmos.jl/index.html)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

Pragmatic helpers for cosmology that wrap [Cosmology.jl](https://github.com/JuliaAstro/Cosmology.jl) and expose default conversions, rich distance/time value types, and typed helpers for common Planck-like models.

## Features

- `CosmologicalModel` keeps planck-compatible defaults, cached interpolation tables (redshift ↔ distance/time), and guards for optional parameters (e.g., baryons).
- Distance/time wrappers such as `DistanceComoving`, `DistanceLightTravel`, `TimeLookback`, and `TimeConformal` work with `Redshift`/`ScaleFactor` conversions out of the box.
- Concretely typed conversion tables keep lookups fast, type-stable and allocation-free.
- `CosmologyPlanck()` seeds the default cosmology, so you can build conversions without wiring up parameters manually.
- Every measure and background function returns Unitful quantities by default, or plain numbers in S.I. units when it is given the unit system `Cosmos.ɄnitSys` as first argument (see [Units](#units)).

## Installation

Requires Julia 1.11 or newer.

```julia
] add https://github.com/rafaelab/Cosmos.jl
```

The unregistered dependencies [Cosmonstants.jl](https://github.com/rafaelab/Cosmonstants.jl) and [UnitToggler.jl](https://github.com/rafaelab/UnitToggler.jl) are fetched automatically, through the `[sources]` section of `Project.toml`.

## Getting started

```julia
using Cosmos

cosmo = CosmologyPlanck()
d = DistanceComoving(cosmo, 600u"Mpc")

redshift = d |> Redshift
scale = redshift |> ScaleFactor
luminosity = convert(DistanceLuminosity, d)
```

All distance/time conversions honour the cosmology stored in the value, so chained conversions stay consistent without re-specifying the model.

## Distance & time helpers

Along with the conversion wrappers shown above, you can create a distance from two redshifts or scale factors, in the order (source, observer):

```julia
z = Redshift(2.0)
z0 = Redshift(0.1)
dt = DistanceLightTravel(cosmo, z, z0)
```

`DistanceXXX(cosmo, z)` is the distance of a source at redshift `z` from a present-day observer (`z0 = 0`).
All measures are positive for a source farther than the observer (`z > z0`), negative for a nearer one, and zero for `z = z0`.

Conversions from redshifts to measures evaluate the integrals of Cosmology.jl directly.
Conversions from measures to redshifts (`Redshift(d)`, and conversions between measures) use monotonic cubic interpolation tables that each `CosmologicalModel` builds once, so they cost a table lookup.
A conversion method as last argument swaps the two strategies: `ConversionInterpolation()` interpolates the tables for a measure as well, which is a few times faster, and `ConversionQuadrature()` refines an interpolated redshift with Newton's method, to the accuracy of the integrals:

```julia
d = DistanceComoving(cosmo, Redshift(1.), ConversionInterpolation()) # relative error ≲ 10⁻⁷
z = Redshift(d, ConversionQuadrature()) # relative error ≲ 10⁻¹²
```

With the default tables, redshifts interpolated from distances and times have relative errors of a few 10⁻⁶ at most, except for the angular-diameter distance close to its maximum (z ≈ 1.6), where the inverse is ill-conditioned; the docstrings of `ConversionInterpolation` and `ConversionQuadrature` list the measured errors.

## Units

By default, distances are `Unitful` quantities in Mpc and times in yr; background functions return customary units (`hubbleParameter` in km s⁻¹ Mpc⁻¹, `ageOfUniverse` in Gyr, `comovingVolume` in Gpc³).
With the unit system `Cosmos.ɄnitSys` as first argument, the same functions return plain numbers in S.I. units:

```julia
d = DistanceComoving(Cosmos.ɄnitSys, cosmo, Redshift(1.)) # d.value ≈ 1.04e26, in metres
t = TimeLookback(Cosmos.ɄnitSys, cosmo, Redshift(1.)) # t.value ≈ 2.48e17, in seconds
H = hubbleParameter(Cosmos.ɄnitSys, cosmo, 1.) # in s⁻¹
```

A plain number given as a distance or time is an S.I. value: `DistanceComoving(cosmo, 1e26)` is 10²⁶ m.
Conversions keep the unit system of the measure (`getUnitSystem(d)`).

## Tests & docs

- Run the bundled test suite with `julia --project -e 'using Pkg; Pkg.test()'`.
- Documentation is built with Documenter and lives at https://rafaelab.github.io/Cosmos.jl (see `docs/src` for the source).
- Example scripts live in `examples/`; each script is runnable via `julia examples/name.jl` to demonstrate common conversions.

## Contributing

Fixes and extensions are welcome. Please keep tests green, prefer descriptive doc strings, and run `Pkg.test()` before opening a PR.

## License

MIT © Rafael Alves Batista
