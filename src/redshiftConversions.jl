export
	ConversionQuadrature,
	ConversionInterpolation

public
	AbstractConversionMethod


###################################################################################################
#                                        conversion methods                                       #
###################################################################################################


@doc """
	AbstractConversionMethod

Abstract supertype of the methods that convert redshifts into distance and time measures, and back.
A method is passed as the last positional argument of the constructors of the measures and of the conversions to redshift, e.g. `DistanceComoving(cosmo, z, ConversionInterpolation())` or `Redshift(d, ConversionQuadrature())`.
The two methods trade accuracy for speed:
- [`ConversionQuadrature`](@ref): accurate to the tolerance of the numerical integrals, computed with Integrals.jl
- [`ConversionInterpolation`](@ref): cubic interpolation of the tables of the model, a few times faster (see its documentation for the accuracy)

Without a method, the measures are computed from redshifts with `ConversionQuadrature`, and redshifts from measures with `ConversionInterpolation`.
"""
abstract type AbstractConversionMethod end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	ConversionQuadrature()

Conversion between redshifts and distance or time measures accurate to the tolerance of the numerical integrals, computed with Integrals.jl.
The integrals are computed by the algorithm given by the keyword `integrator` of the constructors and conversions of the measures (default `QuadGKJL()`, the adaptive Gauss-Kronrod rule of QuadGK.jl), with the relative tolerance `√eps` of the integration limits, which are promoted to at least `Float64` (see `Cosmos._doublePrecision` and `Cosmos._integrateScaleFactor`); the results are then rounded to the element type `T` of the model.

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


###################################################################################################
#                                        conversion tables                                        #
###################################################################################################


@doc """
	ConversionsFromRedshift{I}

Concrete container for the redshift-to-observable interpolations of a `CosmologicalModel`, used by [`ConversionInterpolation`](@ref).
Each table interpolates a measure, in S.I. units, as a function of `ln(1 + z)`, for a present-day observer.
The other measures follow from these two: the transverse comoving, luminosity and angular-diameter distances and the conformal time from the comoving distance, and the light-travel distance from the lookback time.

# Fields
- `comoving` [`I`]: the comoving distance, in metres
- `lookback` [`I`]: the lookback time, in seconds
"""
struct ConversionsFromRedshift{I}
	comoving::I
	lookback::I
end


@doc """
	ConversionsToRedshift{I, T}

Concrete container for the observable-to-redshift interpolations of a `CosmologicalModel`.
Each table interpolates `ln(1 + z)` as a function of a measure, in S.I. units (distances in metres and times in seconds), for a present-day observer.
The light-travel distance and the conformal time use the tables of the lookback time and of the comoving distance, after division or multiplication by the speed of light.

# Fields
- `comoving`, `luminosity`, `transverseComoving`, `angularDiameter` [`UnitInterpolation`]: distance-to-redshift interpolations
- `lookback` [`UnitInterpolation`]: time-to-redshift interpolation
- `redshiftSamples` [`Vector{T}`]: the redshift samples of the tables, sorted, distinct and greater than -1 (they allow a model to be rebuilt with another element type)
"""
struct ConversionsToRedshift{I, T <: Real}
	comoving::UnitInterpolation{I, typeof(u"m"), T}
	luminosity::UnitInterpolation{I, typeof(u"m"), T}
	transverseComoving::UnitInterpolation{I, typeof(u"m"), T}
	angularDiameter::UnitInterpolation{I, typeof(u"m"), T}
	lookback::UnitInterpolation{I, typeof(u"s"), T}
	redshiftSamples::Vector{T}
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	prepareRedshiftSamples(T)

Default redshift samples used to tabulate the conversions between redshifts and measures.
The bulk of the samples is uniform in `log(1 + z)`, with step ≈ 0.02, covering `-0.9 ≤ z ≤ 10⁴` and including `z = 0` exactly.
Around `z = 0` the samples are refined logarithmically (`10⁻⁶ ≤ |z| ≤ 0.02`), keeping the relative error of the inverse conversions small at low redshifts.

# Input
- `T` [`Type{<: Real}`]: element type of the samples

# Output
- `Vector{T}`: sorted redshift samples
"""
function prepareRedshiftSamples(::Type{T}) where {T <: Real}
	xNegative = range(log1p(T(-0.9)), zero(T); length = 116)
	xPositive = range(zero(T), log1p(T(1e4)); length = 461)
	zNearZero = exp10.(range(T(-6), log10(T(0.02)); length = 30))
	z = vcat(expm1.(xNegative), expm1.(xPositive), zNearZero, -zNearZero)
	return sort!(unique!(z))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	transverseFromComoving(cosmo, dC, dH)
	transverseFromComovingDerivative(cosmo, dC, dH)

Transverse comoving distance from the line-of-sight comoving distance:
```math
d_M = \begin{cases}
	d_C & \Omega_k = 0 \\
	d_H \sinh(\sqrt{\Omega_k} d_C / d_H) / \sqrt{\Omega_k} & \Omega_k > 0 \\
	d_H \sin(\sqrt{|\Omega_k|} d_C / d_H) / \sqrt{|\Omega_k|} & \Omega_k < 0
\end{cases}
```
where ``d_H`` is the present-day Hubble distance, and its derivative ``\text{d} d_M / \text{d} d_C``: ``1``, ``\cosh(\sqrt{\Omega_k} d_C / d_H)`` or ``\cos(\sqrt{|\Omega_k|} d_C / d_H)``.
The case is chosen by the geometry trait of the cosmology, [`Cosmos.getGeometry`](@ref), not by the sign of its field `Ωk`.

# Input
- `cosmo` [`AbstractCosmology`]: the background cosmology
- `dC` [`Real` or `Length`]: the comoving distance
- `dH` [`Real` or `Length`]: the present-day Hubble distance, in the same units as `dC`

# Output
- the transverse comoving distance, in the units of `dC`, or its derivative (dimensionless)
"""
@inline transverseFromComoving(cosmo::AbstractCosmology, dC, dH) = transverseFromComoving(getGeometry(cosmo), cosmo, dC, dH)
@inline transverseFromComoving(::GeometryFlat, cosmo, dC, dH) = dC

@inline transverseFromComoving(::GeometryOpen, cosmo, dC, dH) = begin
	sqrtΩk = sqrt(cosmo.Ωk)
	return dH * sinh(sqrtΩk * dC / dH) / sqrtΩk
end

@inline transverseFromComoving(::GeometryClosed, cosmo, dC, dH) = begin
	sqrtΩk = sqrt(abs(cosmo.Ωk))
	return dH * sin(sqrtΩk * dC / dH) / sqrtΩk
end

@inline transverseFromComovingDerivative(cosmo::AbstractCosmology, dC, dH) = transverseFromComovingDerivative(getGeometry(cosmo), cosmo, dC, dH)
@inline transverseFromComovingDerivative(::GeometryFlat, cosmo, dC, dH) = one(dC / dH)
@inline transverseFromComovingDerivative(::GeometryOpen, cosmo, dC, dH) = cosh(sqrt(cosmo.Ωk) * dC / dH)
@inline transverseFromComovingDerivative(::GeometryClosed, cosmo, dC, dH) = cos(sqrt(abs(cosmo.Ωk)) * dC / dH)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	buildConversionTables(cosmo, z, T, integrator = QuadGKJL())

Tabulate the conversions between redshifts and measures of a cosmology, in both directions.
Two integrals are computed per sample with the algorithm `integrator` of Integrals.jl (see [`Cosmos._integrateScaleFactor`](@ref)), the comoving distance and the lookback time, each between consecutive samples and accumulated outwards from the sample closest to `z = 0`, so that no tabulated value is a difference of two large numbers.
The other measures and the derivatives of all measures with respect to the redshift follow analytically from these integrals and from `E(z)` (see [`Cosmos._measureFromComoving`](@ref)).

The tables from redshifts (`ConversionsFromRedshift`) interpolate the comoving distance and the lookback time in `ln(1 + z)`, with their exact derivatives.
The tables to redshifts (`ConversionsToRedshift`) interpolate `ln(1 + z)` as a function of each measure, with the exact derivatives limited to keep the interpolation monotonic (see [`Cosmos._monotoneSlopes`](@ref)).
Each covers the largest range of samples around `z = 0` on which the measure increases: the angular-diameter distance has a maximum (z ≈ 1.6 for Planck-like cosmologies) and the luminosity distance a minimum at negative redshifts, beyond which the inverse would not be single-valued.
Samples whose measures coincide in the precision `T` (e.g. lookback times near the age of the Universe in `Float32`) are merged, keeping the lowest redshift.

# Input
- `cosmo` [`AbstractCosmology`]: the background cosmology
- `z` [`AbstractVector`]: redshift samples, in any order (values ≤ -1 and repeated values are discarded; `z` is not mutated)
- `T` [`Type{<: Real}`]: element type of the tables
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl (default `QuadGKJL()`)

# Output
- `Tuple{ConversionsFromRedshift, ConversionsToRedshift}`

# Exceptions
- `ArgumentError` if fewer than two distinct samples are greater than -1
"""
function buildConversionTables(cosmo::AbstractCosmology, z::AbstractVector, ::Type{T}, integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T <: Real}
	zSamples = sort!(unique!(filter(>(T(-1)), convert(Vector{T}, z))))
	n = length(zSamples)
	n ≥ 2 || throw(ArgumentError("At least two distinct redshift samples greater than -1 are needed, but $(n) were given."))

	# integrals in double precision (see `_doublePrecision`), rounded to `T` in the tables
	zDouble = _doublePrecision.(zSamples)
	i₀ = argmin(abs.(zDouble))
	dC = fill(ustrip(u"m", _comovingDistance(cosmo, zDouble[i₀], zero(eltype(zDouble)), integrator)), n)
	tL = fill(ustrip(u"s", _lookbackTimeBetween(cosmo, zDouble[i₀], zero(eltype(zDouble)), integrator)), n)
	for i ∈ i₀ + 1 : n
		dC[i] = dC[i - 1] + ustrip(u"m", _comovingDistance(cosmo, zDouble[i], zDouble[i - 1], integrator))
		tL[i] = tL[i - 1] + ustrip(u"s", _lookbackTimeBetween(cosmo, zDouble[i], zDouble[i - 1], integrator))
	end
	for i ∈ i₀ - 1 : -1 : 1
		dC[i] = dC[i + 1] - ustrip(u"m", _comovingDistance(cosmo, zDouble[i + 1], zDouble[i], integrator))
		tL[i] = tL[i + 1] - ustrip(u"s", _lookbackTimeBetween(cosmo, zDouble[i + 1], zDouble[i], integrator))
	end

	dH = ustrip(u"m", _hubbleDistanceToday(cosmo))
	tH = ustrip(u"s", _hubbleTimeToday(cosmo))
	x = log1p.(zDouble)
	dC′ = [dH / _scalingFunctionAt(cosmo, zi) for zi ∈ zDouble]
	tL′ = [tH / ((1 + zi) * _scalingFunctionAt(cosmo, zi)) for zi ∈ zDouble]
	transverse = [_measureFromComoving(Val(:transverseComoving), cosmo, zDouble[i], dC[i], dC′[i], dH) for i ∈ 1 : n]
	luminosity = [_measureFromComoving(Val(:luminosity), cosmo, zDouble[i], dC[i], dC′[i], dH) for i ∈ 1 : n]
	angular = [_measureFromComoving(Val(:angularDiameter), cosmo, zDouble[i], dC[i], dC′[i], dH) for i ∈ 1 : n]

	fromRedshift = ConversionsFromRedshift(
		_tableFromRedshift(T, x, zDouble, dC, dC′),
		_tableFromRedshift(T, x, zDouble, tL, tL′),
	)
	toRedshift = ConversionsToRedshift(
		_tableToRedshift(T, x, zDouble, dC, dC′, i₀, u"m"),
		_tableToRedshift(T, x, zDouble, first.(luminosity), last.(luminosity), i₀, u"m"),
		_tableToRedshift(T, x, zDouble, first.(transverse), last.(transverse), i₀, u"m"),
		_tableToRedshift(T, x, zDouble, first.(angular), last.(angular), i₀, u"m"),
		_tableToRedshift(T, x, zDouble, tL, tL′, i₀, u"s"),
		zSamples,
	)
	return fromRedshift, toRedshift
end


@doc """
	_tableFromRedshift(T, x, z, q, q′)

Interpolation of the measure `q` as a function of `x = ln(1 + z)`, with slopes `dq/dx = (1 + z) dq/dz` from the derivatives `q′ = dq/dz`.
It serves [`Cosmos.buildConversionTables`](@ref).
"""
function _tableFromRedshift(::Type{T}, x::AbstractVector, z::AbstractVector, q::AbstractVector, q′::AbstractVector) where {T}
	knots, values, slopes = _strictlyIncreasing(T.(x), T.(q), T.((1 .+ z) .* q′))
	return InterpolationHermite(knots, values, slopes)
end


@doc """
	_tableToRedshift(T, x, z, q, q′, i₀, unit)

Monotonic interpolation of `x = ln(1 + z)` as a function of the measure `q`, with slopes `dx/dq = 1 / ((1 + z) dq/dz)` from the derivatives `q′ = dq/dz`, limited by [`Cosmos._monotoneSlopes`](@ref).
It covers the largest range of samples around the index `i₀` (the sample closest to `z = 0`) on which `q` increases and its derivative `q′` is positive.
The condition on `q′` excludes a sample just beyond a turning point whose measure still exceeds that of the previous sample, so that no interval contains the turning point (each measure has at most one).
It serves [`Cosmos.buildConversionTables`](@ref).
"""
function _tableToRedshift(::Type{T}, x::AbstractVector, z::AbstractVector, q::AbstractVector, q′::AbstractVector, i₀::Integer, unit) where {T}
	iFirst = i₀
	while iFirst > firstindex(q) && q[iFirst - 1] < q[iFirst] && q′[iFirst - 1] > 0
		iFirst -= 1
	end
	iLast = i₀
	while iLast < lastindex(q) && q[iLast + 1] > q[iLast] && q′[iLast + 1] > 0
		iLast += 1
	end
	indices = iFirst : iLast
	knots, values, slopes = _strictlyIncreasing(T.(q[indices]), T.(x[indices]), T.(1 ./ ((1 .+ z[indices]) .* q′[indices])))
	return UnitInterpolation(InterpolationHermite(knots, values, _monotoneSlopes(knots, values, slopes)), unit)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	convertTables(T, tables)

Copy of the conversion tables of a model with element type `T`, used to reduce the precision of a model without recomputing its integrals.
The knots, values and slopes are rounded to `T`; samples whose knots coincide after rounding are merged, and the slopes of the tables to redshifts are limited again to keep them monotonic.

# Input
- `T` [`Type{<: Real}`]: the new element type
- `tables` [`ConversionsFromRedshift` or `ConversionsToRedshift`]: the tables

# Output
- `ConversionsFromRedshift` or `ConversionsToRedshift`: the tables with element type `T`
"""
function convertTables(::Type{T}, tables::ConversionsFromRedshift) where {T}
	return ConversionsFromRedshift(_convertTable(T, tables.comoving), _convertTable(T, tables.lookback))
end

function convertTables(::Type{T}, tables::ConversionsToRedshift) where {T}
	return ConversionsToRedshift(
		_convertTable(T, tables.comoving),
		_convertTable(T, tables.luminosity),
		_convertTable(T, tables.transverseComoving),
		_convertTable(T, tables.angularDiameter),
		_convertTable(T, tables.lookback),
		convert(Vector{T}, tables.redshiftSamples),
	)
end


@doc """
	_convertTable(T, table)

One table of [`Cosmos.convertTables`](@ref) with element type `T`: an `InterpolationHermite` (tables from redshifts), or a `UnitInterpolation` with monotonic slopes (tables to redshifts).
"""
function _convertTable(::Type{T}, f::InterpolationHermite) where {T}
	return InterpolationHermite(_strictlyIncreasing(T.(f.knots), T.(f.values), T.(f.slopes))...)
end

function _convertTable(::Type{T}, w::UnitInterpolation) where {T}
	knots, values, slopes = _strictlyIncreasing(T.(w.interp.knots), T.(w.interp.values), T.(w.interp.slopes))
	return UnitInterpolation(InterpolationHermite(knots, values, _monotoneSlopes(knots, values, slopes)), w.unit)
end


###################################################################################################
#                     forward conversions: from redshift to distance and time                     #
###################################################################################################


const _inputForwardConversion = """
	The method `(U, cosmo, z, z0, integrator)` integrates with Integrals.jl at each call ([`ConversionQuadrature`](@ref)), with the algorithm `integrator` (see [`Cosmos._integrateScaleFactor`](@ref)), and `(U, cosmo, tables, z, z0)` interpolates the tables of the model ([`ConversionInterpolation`](@ref)).
	They are called by the constructors of the measure types (see [`Cosmos.AbstractDistanceMeasure`](@ref) and [`Cosmos.AbstractTimeMeasure`](@ref)), which convert the result to the element type of the model.
	The source is at redshift `z` and the observer at `z0`, and the result is positive for `z > z0`.

	# Input
	- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys`
	- `cosmo` [`AbstractCosmology`]: the background cosmology of the model
	- `tables` [`ConversionsFromRedshift`]: the tables of the model
	- `z` [`Real`]: the redshift of the source
	- `z0` [`Real`]: the redshift of the observer
	- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl
	"""


@doc """
	_redshiftToComovingDistance(U, cosmo, z, z0, integrator)
	_redshiftToComovingDistance(U, cosmo, tables, z, z0)

Line-of-sight comoving distance (see [`Cosmos._comovingDistance`](@ref)).
$(_inputForwardConversion)
# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
@inline _redshiftToComovingDistance(U::AbstractUnitSystem, cosmo, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin
	return toUnitSystem(U, _comovingDistance(cosmo, z, z0, integrator), u"m", u"Mpc")
end

@inline _redshiftToComovingDistance(U::AbstractUnitSystem, cosmo, tables::ConversionsFromRedshift, z::Real, z0::Real) = begin
	return toUnitSystem(U, _tabulatedComovingDistance(tables, z, z0) * u"m", u"m", u"Mpc")
end


@doc """
	_redshiftToLightTravelDistance(U, cosmo, z, z0, integrator)
	_redshiftToLightTravelDistance(U, cosmo, tables, z, z0)

Light-travel distance, the speed of light times the time light takes from the source to the observer (see [`Cosmos._lookbackTimeBetween`](@ref)).
$(_inputForwardConversion)
# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
@inline _redshiftToLightTravelDistance(U::AbstractUnitSystem, cosmo, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin
	return toUnitSystem(U, _lookbackTimeBetween(cosmo, z, z0, integrator) * UnitSys.c_0, u"m", u"Mpc")
end

@inline _redshiftToLightTravelDistance(U::AbstractUnitSystem, cosmo, tables::ConversionsFromRedshift, z::Real, z0::Real) = begin
	return toUnitSystem(U, _tabulatedLookbackTime(tables, z, z0) * ɄnitSys.c_0 * u"m", u"m", u"Mpc")
end


@doc """
	_redshiftToLuminosityDistance(U, cosmo, z, z0, integrator)
	_redshiftToLuminosityDistance(U, cosmo, tables, z, z0)

Luminosity distance of a source at `z` for an observer at `z0`:

	d_L = (1 + z) d_M / (1 + z0)²

where `d_M` is the transverse comoving distance between `z0` and `z` (see [`Cosmos._comovingDistance`](@ref)).
It follows from the reciprocity relation `d_L = (1 + z_rel)² d_A`, with the redshift of the source relative to the observer, `1 + z_rel = (1 + z) / (1 + z0)`, and the angular-diameter distance `d_A = d_M / (1 + z)` (see [`Cosmos._redshiftToAngularDiameterDistance`](@ref)).
For `z0 = 0` it is `(1 + z) d_M`.
$(_inputForwardConversion)
# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
@inline _redshiftToLuminosityDistance(U::AbstractUnitSystem, cosmo, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin
	return toUnitSystem(U, _transverseComovingDistance(cosmo, z, z0, integrator) * (1 + z) / (1 + z0) ^ 2, u"m", u"Mpc")
end

@inline _redshiftToLuminosityDistance(U::AbstractUnitSystem, cosmo, tables::ConversionsFromRedshift, z::Real, z0::Real) = begin
	return toUnitSystem(U, _tabulatedTransverseComovingDistance(cosmo, tables, z, z0) * (1 + z) / (1 + z0) ^ 2 * u"m", u"m", u"Mpc")
end


@doc """
	_redshiftToTransverseComovingDistance(U, cosmo, z, z0, integrator)
	_redshiftToTransverseComovingDistance(U, cosmo, tables, z, z0)

Transverse comoving distance (see [`Cosmos._comovingDistance`](@ref)).
$(_inputForwardConversion)
# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
@inline _redshiftToTransverseComovingDistance(U::AbstractUnitSystem, cosmo, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin
	return toUnitSystem(U, _transverseComovingDistance(cosmo, z, z0, integrator), u"m", u"Mpc")
end

@inline _redshiftToTransverseComovingDistance(U::AbstractUnitSystem, cosmo, tables::ConversionsFromRedshift, z::Real, z0::Real) = begin
	return toUnitSystem(U, _tabulatedTransverseComovingDistance(cosmo, tables, z, z0) * u"m", u"m", u"Mpc")
end


@doc """
	_redshiftToAngularDiameterDistance(U, cosmo, z, z0, integrator)
	_redshiftToAngularDiameterDistance(U, cosmo, tables, z, z0)

Angular-diameter distance, the transverse comoving distance divided by `1 + z` (see [`Cosmos._comovingDistance`](@ref)).
$(_inputForwardConversion)
# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
@inline _redshiftToAngularDiameterDistance(U::AbstractUnitSystem, cosmo, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin
	return toUnitSystem(U, _angularDiameterDistance(cosmo, z, z0, integrator), u"m", u"Mpc")
end

@inline _redshiftToAngularDiameterDistance(U::AbstractUnitSystem, cosmo, tables::ConversionsFromRedshift, z::Real, z0::Real) = begin
	return toUnitSystem(U, _tabulatedTransverseComovingDistance(cosmo, tables, z, z0) / (1 + z) * u"m", u"m", u"Mpc")
end


@doc """
	_redshiftToLookbackTime(U, cosmo, z, z0, integrator)
	_redshiftToLookbackTime(U, cosmo, tables, z, z0)

Time light takes from the source to the observer (see [`Cosmos._lookbackTimeBetween`](@ref)).
$(_inputForwardConversion)
# Output
- `Real`: the time in s, for `ɄnitSys`
- `Time`: the time in Gyr, for `UnitSys`
"""
@inline _redshiftToLookbackTime(U::AbstractUnitSystem, cosmo, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin 
	return toUnitSystem(U, _lookbackTimeBetween(cosmo, z, z0, integrator), u"s", u"Gyr")
end

@inline _redshiftToLookbackTime(U::AbstractUnitSystem, cosmo, tables::ConversionsFromRedshift, z::Real, z0::Real) = begin
	return toUnitSystem(U, _tabulatedLookbackTime(tables, z, z0) * u"s", u"s", u"Gyr")
end


@doc """
	_redshiftToConformalTime(U, cosmo, z, z0, integrator)
	_redshiftToConformalTime(U, cosmo, tables, z, z0)

Conformal time, the comoving distance (see [`Cosmos._comovingDistance`](@ref)) divided by the speed of light.
$(_inputForwardConversion)
# Output
- `Real`: the time in s, for `ɄnitSys`
- `Time`: the time in yr, for `UnitSys`
"""
@inline _redshiftToConformalTime(U::AbstractUnitSystem, cosmo, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin
	return toUnitSystem(U, _comovingDistance(cosmo, z, z0, integrator) / UnitSys.c_0, u"s", u"yr")
end

@inline _redshiftToConformalTime(U::AbstractUnitSystem, cosmo, tables::ConversionsFromRedshift, z::Real, z0::Real) = begin
	return toUnitSystem(U, _tabulatedComovingDistance(tables, z, z0) / ɄnitSys.c_0 * u"s", u"s", u"yr")
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	_lookbackTimeBetween(cosmo, z, z0, integrator)

Time light takes from a source at redshift `z` to an observer at `z0`, as a single integral over the scale factor:

	t = t_H ∫ da / (a E(a))

from `a = 1 / (1 + z)` to `a0 = 1 / (1 + z0)`, with `t_H` the present-day Hubble time.
It is computed by [`Cosmos._integrateScaleFactor`](@ref) with the integrand [`Cosmos._comovingIntegrand`](@ref) and the algorithm `integrator` of Integrals.jl, with the limits converted to double precision (see [`Cosmos._scaleFactorDouble`](@ref)).
A single integral, instead of the difference of two lookback times, halves the cost and avoids cancellation for close redshifts.
It serves [`Cosmos._redshiftToLookbackTime`](@ref), [`Cosmos._redshiftToLightTravelDistance`](@ref) and [`Cosmos.buildConversionTables`](@ref).

# Output
- `Time`: the time, in Gyr
"""
@inline _lookbackTimeBetween(cosmo, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin
	return _hubbleTimeToday(cosmo) * _integrateScaleFactor(_lookbackIntegrand, cosmo, _scaleFactorDouble(z), _scaleFactorDouble(z0), integrator)
end


@doc """
	_tabulatedComovingDistance(tables, z, z0)
	_tabulatedLookbackTime(tables, z, z0)
	_tabulatedTransverseComovingDistance(cosmo, tables, z, z0)

Comoving distance (m), lookback time (s) and transverse comoving distance (m) between a source at `z` and an observer at `z0`, from the tables of a model: the difference of the interpolated values at `z` and `z0` (the value at `z0 = 0` is not interpolated, since it is zero).
They serve the methods of the forward conversions that use the tables.
"""
@inline _tabulatedComovingDistance(tables::ConversionsFromRedshift, z::Real, z0::Real) = begin
	return iszero(z0) ? _tabulatedAt(tables.comoving, z) : _tabulatedAt(tables.comoving, z) - _tabulatedAt(tables.comoving, z0)
end

@inline _tabulatedLookbackTime(tables::ConversionsFromRedshift, z::Real, z0::Real) = begin
	return iszero(z0) ? _tabulatedAt(tables.lookback, z) : _tabulatedAt(tables.lookback, z) - _tabulatedAt(tables.lookback, z0)
end

@inline _tabulatedTransverseComovingDistance(cosmo, tables::ConversionsFromRedshift, z::Real, z0::Real) = begin
	return transverseFromComoving(cosmo, _tabulatedComovingDistance(tables, z, z0), ustrip(u"m", _hubbleDistanceToday(cosmo)))
end


@doc """
	_tabulatedAt(f, z)

Value of a table from redshifts, `f(ln(1 + z))`.

# Exceptions
- `DomainError` if `z` lies outside the redshift range of the table
"""
@inline _tabulatedAt(f::InterpolationHermite, z::Real) = begin
	x = log1p(z)
	first(f.knots) ≤ x ≤ last(f.knots) || _throwOutOfRedshiftRange(f, z)
	return f(x)
end

@noinline _throwOutOfRedshiftRange(f::InterpolationHermite, z::Real) = begin
	throw(DomainError(z, "Redshift outside the tabulated range [$(expm1(first(f.knots))), $(expm1(last(f.knots)))] of the model. Use `ConversionQuadrature()`, or extend the redshift samples (keyword `z` of `CosmologicalModel`)."))
	return nothing
end


###################################################################################################
#                     inverse conversions: from distance and time to redshift                     #
###################################################################################################


@doc """
	inverseRedshift(method, cosmo, table, key, q, integrator)

Redshift of a source whose measure, for a present-day observer, is `q` (a plain number in the S.I. unit of the table, or a `Unitful` quantity).
With [`ConversionInterpolation`](@ref), it is interpolated in the table, `z = exp(x) - 1` with `x = table(q)`.
With [`ConversionQuadrature`](@ref), the interpolated redshift is refined by Newton's method, `z → z - (q(z) - q) / q′(z)`, with the measure `q(z)` integrated by Integrals.jl with the algorithm `integrator` and its analytic derivative `q′(z)` (see [`Cosmos._measureAndSlope`](@ref)).
The iteration stops after the first step smaller than `√eps (1 + |z|)` in the precision of the redshift, or after three steps, or before a step that would leave the redshift range of the table by more than this tolerance (e.g. beyond the maximum of the angular-diameter distance).
The tolerance at the ends of the range admits roots on the first or last sample, which the step reaches only up to rounding.

# Input
- `method` [`AbstractConversionMethod`]: the method
- `cosmo` [`AbstractCosmology`]: the background cosmology of the model
- `table` [`UnitInterpolation`]: the table of the measure (a field of `ConversionsToRedshift`)
- `key` [`Val`]: the name of the table, e.g. `Val(:comoving)`
- `q` [`Real` or `Unitful.Quantity`]: the measure
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl (ignored by `ConversionInterpolation`)

# Output
- `Real`: the redshift

# Exceptions
- `DomainError` if `q` lies outside the range of the table
"""
@inline inverseRedshift(::ConversionInterpolation, cosmo, table::UnitInterpolation, ::Val, q, ::AbstractIntegralAlgorithm) = expm1(table(q))

function inverseRedshift(::ConversionQuadrature, cosmo, table::UnitInterpolation, key::Val, q, integrator::AbstractIntegralAlgorithm)
	qTable = _toTableUnits(table, q)
	z = expm1(table(qTable))
	tolerance = sqrt(eps(typeof(z)))
	zMin = expm1(first(table.interp.values))
	zMax = expm1(last(table.interp.values))

	for _ ∈ 1 : 3
		value, slope = _measureAndSlope(key, cosmo, z, integrator)
		Δz = (value - qTable) / slope
		zNew = z - Δz
		(isfinite(zNew) && -1 < zNew && zMin - tolerance * (1 + abs(zMin)) ≤ zNew ≤ zMax + tolerance * (1 + abs(zMax))) || break
		z = oftype(z, zNew)
		abs(Δz) ≤ tolerance * (1 + abs(z)) && break
	end

	return z
end


@doc """
	_measureAndSlope(key, cosmo, z, integrator)

Measure tabulated as `key` (e.g. `Val(:luminosity)`), for a source at `z` and a present-day observer, and its derivative with respect to `z`, in S.I. units.
The comoving distance or the lookback time is integrated by Integrals.jl with the algorithm `integrator` (see [`Cosmos._comovingDistance`](@ref) and [`Cosmos._lookbackTimeBetween`](@ref)); the other measures and the derivatives follow analytically (see [`Cosmos._measureFromComoving`](@ref)), with `d t_L / dz = t_H / ((1 + z) E(z))` for the lookback time.
It serves [`Cosmos.inverseRedshift`](@ref).
"""
@inline _measureAndSlope(::Val{:lookback}, cosmo, z::Real, integrator::AbstractIntegralAlgorithm) = begin
	tH = ustrip(u"s", _hubbleTimeToday(cosmo))
	return ustrip(u"s", _lookbackTimeBetween(cosmo, z, zero(z), integrator)), tH / ((1 + z) * _scalingFunctionAt(cosmo, z))
end

@inline _measureAndSlope(key::Val, cosmo, z::Real, integrator::AbstractIntegralAlgorithm) = begin
	dH = ustrip(u"m", _hubbleDistanceToday(cosmo))
	return _measureFromComoving(key, cosmo, z, ustrip(u"m", _comovingDistance(cosmo, z, zero(z), integrator)), dH / _scalingFunctionAt(cosmo, z), dH)
end


@doc """
	_measureFromComoving(key, cosmo, z, dC, dC′, dH)

Distance tabulated as `key` and its derivative with respect to `z`, from the comoving distance `dC`, its derivative `dC′ = d_H / E(z)` and the present-day Hubble distance `dH`, all in the same units:
- `Val(:comoving)`: `d_C`, with derivative `d_C′`
- `Val(:transverseComoving)`: `d_M = f(d_C)` (see [`Cosmos.transverseFromComoving`](@ref)), with derivative `f′(d_C) d_C′`
- `Val(:luminosity)`: `d_L = (1 + z) d_M`, with derivative `d_M + (1 + z) d_M′`
- `Val(:angularDiameter)`: `d_A = d_M / (1 + z)`, with derivative `(d_M′ - d_A) / (1 + z)`

# Output
- `Tuple{Real, Real}`: the distance and its derivative
"""
@inline _measureFromComoving(::Val{:comoving}, cosmo, z::Real, dC, dC′, dH) = (dC, dC′)

@inline _measureFromComoving(::Val{:transverseComoving}, cosmo, z::Real, dC, dC′, dH) = (transverseFromComoving(cosmo, dC, dH), transverseFromComovingDerivative(cosmo, dC, dH) * dC′)

@inline _measureFromComoving(::Val{:luminosity}, cosmo, z::Real, dC, dC′, dH) = begin
	dM, dM′ = _measureFromComoving(Val(:transverseComoving), cosmo, z, dC, dC′, dH)
	return (1 + z) * dM, dM + (1 + z) * dM′
end

@inline _measureFromComoving(::Val{:angularDiameter}, cosmo, z::Real, dC, dC′, dH) = begin
	dM, dM′ = _measureFromComoving(Val(:transverseComoving), cosmo, z, dC, dC′, dH)
	dA = dM / (1 + z)
	return dA, (dM′ - dA) / (1 + z)
end


@doc """
	_lightTravelToLookback(d)
	_conformalToComoving(t)

Lookback time `d / c` of a light-travel distance, and comoving distance `c t` of a conformal time, in the unit system of the argument; the conversions to redshift of these measures use the tables of the lookback time and of the comoving distance.
"""
@inline _lightTravelToLookback(d) = d / getUnitSystem(d).c_0
@inline _conformalToComoving(t) = t * getUnitSystem(t).c_0


# ----------------------------------------------------------------------------------------------- #
