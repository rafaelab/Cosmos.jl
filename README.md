# Cosmos.jl

[![Build Status](https://github.com/rafaelab/Cosmos.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/rafaelab/Cosmos.jl/actions)
[![Documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://rafaelab.github.io/Cosmos.jl/index.html)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

Pragmatic helpers for cosmology with native background models, default conversions, rich distance/time value types, and typed helpers for common Planck-like models.

## Features

- `CosmologicalModel` keeps Planck-compatible defaults and guards for optional parameters (e.g., baryons).
- By default, a model integrates directly: measures from redshifts and redshifts from measures are computed with the integrals of the expansion rate, at any `z > -1`.
- With `tabulateData = true`, the model builds interpolation tables (redshift ↔ distance/time) over `tabulationRange = (zMin, zMax)` (default `(0, 10_000)`), and every conversion interpolates them: faster and allocation-free, but only within the tables.
- Distance/time wrappers such as `DistanceComoving`, `DistanceLightTravel`, `TimeLookback`, and `TimeConformal` work with `Redshift`/`ScaleFactor` conversions out of the box.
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

## Integration and tables

By default, a model has no tables: measures from redshifts, and redshifts from measures (`Redshift(d)`, and conversions between measures), are computed by integrating the expansion rate with Integrals.jl.
This works for any `z > -1`, but each conversion evaluates integrals, so `Redshift(d)` is slower and allocates.

The keyword `tabulateData = true` builds, once, monotonic cubic interpolation tables of the comoving distance and the lookback time over the redshifts `tabulationRange = (zMin, zMax)`, with `-1 < zMin ≤ 0 < zMax < ∞` (default `(0, 10_000)`).
The model then interpolates them in both directions, which is faster but limited to the tables:

```julia
cosmo = CosmologyPlanck(tabulateData = true)
cosmoWide = CosmologicalModel(0.7, 0.3; tabulateData = true, tabulationRange = (-0.5, 1e5))
d = DistanceComoving(cosmo, Redshift(1.))
z = Redshift(d)
```

Redshifts outside the tables throw a `DomainError`.
The docstring of `CosmologicalModel` describes the keywords, and the internals page of the documentation the tables.

## Units

By default, distances are `Unitful` quantities in Mpc and times in yr; background functions return customary units (`computeHubbleParameter` in km s⁻¹ Mpc⁻¹, `computeAgeOfUniverse` in Gyr, `computeComovingVolume` in Gpc³).
With the unit system `Cosmos.ɄnitSys` as first argument, the same functions return plain numbers in S.I. units:

```julia
d = DistanceComoving(Cosmos.ɄnitSys, cosmo, Redshift(1.)) # d.value ≈ 1.04e26, in metres
t = TimeLookback(Cosmos.ɄnitSys, cosmo, Redshift(1.)) # t.value ≈ 2.48e17, in seconds
H = computeHubbleParameter(Cosmos.ɄnitSys, cosmo, 1.) # in s⁻¹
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
