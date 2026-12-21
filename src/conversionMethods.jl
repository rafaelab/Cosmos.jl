export
	ConversionQuadrature,
	ConversionInterpolation

public
	AbstractConversionMethod


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	AbstractConversionMethod

Abstract supertype of the methods that convert redshifts into distance and time measures, and back.
A method is passed as the last positional argument of the constructors of the measures and of the conversions to redshift, e.g. `DistanceComoving(cosmo, z, ConversionInterpolation())` or `Redshift(d, ConversionQuadrature())`.
The two methods trade accuracy for speed:
- [`ConversionQuadrature`](@ref): accurate to the tolerance of the numerical integrals of `Cosmology.jl`
- [`ConversionInterpolation`](@ref): cubic interpolation of the tables of the model, a few times faster (see its documentation for the accuracy)

Without a method, the measures are computed from redshifts with `ConversionQuadrature`, and redshifts from measures with `ConversionInterpolation`.
"""
abstract type AbstractConversionMethod end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	ConversionQuadrature()

Conversion between redshifts and distance or time measures accurate to the tolerance of the numerical integrals of `Cosmology.jl`.
The integrals are computed by `QuadGK` with its default relative tolerance, `√eps` of the integration limits, which are promoted to at least `Float64` (see `Cosmos._doublePrecision`); the results are then rounded to the element type `T` of the model.

From redshifts, the measure is integrated at each call; this is the default.
To redshifts, the redshift interpolated in the tables of the model is refined with Newton's method, using the integral and its analytic derivative with respect to the redshift (e.g. `d d_C / dz = d_H / E(z)`).
Each Newton step computes one integral; the iteration stops after the first step smaller than `√eps(T) (1 + |z|)`, or after three steps, or if a step would leave the redshift range of the table by more than this tolerance.
With the default redshift samples, the interpolated redshift is accurate enough that two steps usually suffice.

In round trips redshift → measure → redshift with the default samples, for `10⁻⁴ ≤ z < 10⁴` in flat ΛCDM (`CosmologyPlanck()`), open and closed ΛCDM (`Ωk = ±0.06`) and a w₀wₐCDM cosmology, the largest relative errors of the redshift were `1.4 × 10⁻¹²` for the comoving, transverse comoving and luminosity distances and the conformal time, and `4.5 × 10⁻¹⁰` for the lookback time and the light-travel distance (at `z ≈ 9000`, where the lookback time approaches the age of the Universe).
For the angular-diameter distance, they grow close to its maximum (`z ≈ 1.6`), where `dz / d d_A` diverges: up to `10⁻⁸` for Planck and `10⁻⁵` for the w₀wₐCDM model, whose last sample before the maximum lies closer to it.
These are observations, not guaranteed bounds.

# Example
```julia
cosmo = CosmologyPlanck()
d = DistanceComoving(cosmo, Redshift(1.))
Redshift(d, ConversionQuadrature()) # z = 1, to the accuracy of the integral
```
"""
struct ConversionQuadrature <: AbstractConversionMethod end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	ConversionInterpolation()

Conversion between redshifts and distance or time measures by piecewise cubic Hermite interpolation of the tables of the model, with the exact derivatives of the measures at the samples.
It costs a binary search in the table and the evaluation of a cubic, independently of the redshift; for `Float64`, it was measured to be 2.6 times faster than the quadrature at `z = 1`, and 7.6 times faster on average for `0.01 ≤ z ≤ 5`.

From redshifts, the comoving distance and the lookback time are interpolated in `ln(1 + z)`, and the other measures follow from them; the observer can be at any redshift of the table.
To redshifts, `ln(1 + z)` is interpolated as a function of the measure, with slopes limited to keep the interpolation monotonic; this is the default.

The accuracy depends on the redshift samples of the model (keyword `z` of [`CosmologicalModel`](@ref)).
With the default samples, for `10⁻⁴ ≤ z < 10⁴` in flat ΛCDM (`CosmologyPlanck()`), open and closed ΛCDM (`Ωk = ±0.06`) and a w₀wₐCDM cosmology, the largest relative errors measured, with respect to the integrals, were:
- measures from redshifts, for a present-day observer: `4.1 × 10⁻⁸`, largest at `z ≈ 0.03`
- redshifts from the comoving and transverse comoving distances and the conformal time: `5.7 × 10⁻⁸`
- redshifts from the luminosity distance: `2.1 × 10⁻⁶`, except close to its minimum at negative redshifts
- redshifts from the lookback time and the light-travel distance: `1.7 × 10⁻⁶`, largest at `z ≈ 5000`, where the lookback time approaches the age of the Universe
- redshifts from the angular-diameter distance: `1.0 × 10⁻⁵` at `z = 1.4` (Planck), growing to `10⁻²` close to its maximum (`z ≈ 1.6`), where `dz / d d_A` diverges and [`ConversionQuadrature`](@ref) is preferable
These are observations, not guaranteed bounds.
For a source and an observer at close redshifts, the measures are differences of two interpolated values, so their relative error grows as the separation decreases (up to `1.6 × 10⁻⁷` for `z₀ = 0.9 z`).
In `Float32` models, rounding dominates the errors of the measures (about `3 × 10⁻⁷`), and the redshifts from lookback times lose accuracy as the lookback time approaches the age of the Universe (about `10⁻³` at `z = 1000`).

# Exceptions
- `DomainError` if a redshift or a measure lies outside the range of the tables of the model

# Example
```julia
cosmo = CosmologyPlanck()
DistanceComoving(cosmo, Redshift(1.), ConversionInterpolation()) # d ≈ 3371.5 Mpc
```
"""
struct ConversionInterpolation <: AbstractConversionMethod 
end


# ----------------------------------------------------------------------------------------------- #
