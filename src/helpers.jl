###################################################################################################
#                                     tables of the integrals                                     #
###################################################################################################


@doc raw"""
	BranchInversion{T}

The increasing branch of a measure on the tables of a model, from ``z = 0`` up to the first maximum of the measure, or to the end of the tables if the measure increases everywhere (see [`Cosmos.TablesModel`](@ref)).

# Fields
- `kEnd` [`Int`]: the last knot of the tables on the branch
- `xMax` [`T`]: the end of the branch in ``x = \ln(1 + z)``, the maximum of the measure on the cubic of the interval after `kEnd`, or the last knot
- `qMax` [`T`]: the dimensionless measure at `xMax`, the largest one that has a redshift
"""
struct BranchInversion{T <: Real}
	kEnd::Int
	xMax::T
	qMax::T
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	TablesModel{T}

Tables of a [`CosmologicalModel`](@ref), used by [`ConversionInterpolation`](@ref) and as starting points of the inversions of [`ConversionQuadrature`](@ref).
They hold the dimensionless comoving distance ``\chi(0, z)`` and lookback time ``\tau(0, z)`` (see [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref)) as cubic Hermite interpolations in ``x = \ln(1 + z)``, with the exact slopes ``\text{d} \chi / \text{d} x = (1 + z) / E`` and ``\text{d} \tau / \text{d} x = 1 / E`` at the knots, for ``z \ge 0``; the first knot is ``x = 0``, where both values are exactly 0.
Every measure follows from one of them (see [`Cosmos._mapMeasure`](@ref)).
For each measure, the end of its increasing branch is located when the tables are built: the first knot where the slope of the measure is not positive, and then the maximum on the cubic of the preceding interval, by bisection on its slope (see [`Cosmos.BranchInversion`](@ref)).

# Fields
- `χ` [`InterpolationHermite{T}`]: ``\chi(0, z)`` as a function of ``x``
- `τ` [`InterpolationHermite{T}`]: ``\tau(0, z)`` as a function of ``x``
- `branches` [`NamedTuple`]: the [`Cosmos.BranchInversion`](@ref) of each measure, by the keys of [`Cosmos._mapMeasure`](@ref)
- `onePlusZ` [`Vector{T}`]: ``1 + z = e^x`` at the knots, shared by the two tables, for the maps of the inversions

# Constructors
	TablesModel(χ, τ, Ωk)

with the curvature density parameter `Ωk`, which locates the branches; the two tables must have the same knots.
"""
struct TablesModel{T <: Real}
	χ::InterpolationHermite{T}
	τ::InterpolationHermite{T}
	branches::NamedTuple{(:comoving, :transverseComoving, :angularDiameter, :luminosity, :conformal, :lightTravel, :lookback), NTuple{7, BranchInversion{T}}}
	onePlusZ::Vector{T}
end

TablesModel(χ::InterpolationHermite{T}, τ::InterpolationHermite{T}, Ωk::Real) where {T} = begin
	χ.knots == τ.knots || throw(ArgumentError("The tables of χ and τ must have the same knots."))
	keys = (:comoving, :transverseComoving, :angularDiameter, :luminosity, :conformal, :lightTravel, :lookback)
	onePlusZ = exp.(χ.knots)
	branches = map(key -> _findBranch(Val(key), T(Ωk), _getTable((; χ = χ, τ = τ), Val(key)), onePlusZ), keys)
	return TablesModel{T}(χ, τ, NamedTuple{keys}(branches), onePlusZ)
end


@doc """
	_getTable(tables, key)
	_getBranch(tables, key)

The table of the integral of the measure `key` (`τ` for the light-travel distance and the lookback time, `χ` otherwise), and the increasing branch of the measure.
"""
@inline _getTable(tables, ::Union{Val{:lightTravel}, Val{:lookback}}) = tables.τ
@inline _getTable(tables, ::Val) = tables.χ


@inline _getBranch(tables::TablesModel, ::Val{K}) where {K} = getfield(tables.branches, K)


@doc raw"""
	_findBranch(key, Ωk, table, onePlusZ)

The increasing branch of the measure `key` on the table of its integral, with ``1 + z`` at its knots (see [`Cosmos.BranchInversion`](@ref)).
The slope of the measure at ``x = 0`` is 1 for every measure; the branch ends before the first knot where the slope is not positive, and its maximum is the root of the slope on the cubic of the preceding interval, found by the method `Bisection()` of Roots.jl, down to adjacent floating-point numbers.
"""
function _findBranch(key::Val, Ωk::T, table::InterpolationHermite{T}, onePlusZ::Vector{T}) where {T}
	(; knots, values, slopes) = table
	n = length(knots)
	kNonPositive = findnext(k -> ! (last(_mapMeasureAndSlope(key, Ωk, values[k], slopes[k], onePlusZ[k])) > 0), eachindex(knots), firstindex(knots) + 1)
	isnothing(kNonPositive) && return BranchInversion{T}(n, knots[n], first(_mapMeasureAndSlope(key, Ωk, values[n], slopes[n], onePlusZ[n])))

	k = kNonPositive - 1
	measureAt(x) = _mapMeasureAndSlope(key, Ωk, _hermiteAndSlopeAt(table, k, x)..., exp(x))
	xMax = find_zero(x -> last(measureAt(x)), (knots[k], knots[k + 1]), Bisection())
	return BranchInversion{T}(k, xMax, first(measureAt(xMax)))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_buildTables(T, model, integrator)

Tables of the model `model` at the redshift samples of [`Cosmos._defaultRedshiftSamples`](@ref) (see [`Cosmos.TablesModel`](@ref)), from its parameters: the constructor of [`CosmologicalModel`](@ref) calls it on the named tuple of the parameters of the expansion rate of the model it builds (see [`Cosmos.computeScaledExpansionRate`](@ref)).
The samples are in the element type `T`, and the integrals between consecutive samples are computed by [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref) with the algorithm `integrator` and accumulated in `T`; knots that rounding in `T` makes equal are dropped (see [`Cosmos._strictlyIncreasing`](@ref)).
Two integrals are computed per sample.

# Input
- `T` [`Type{<: Real}`]: the element type of the model
- `model` [`CosmologicalModel{T}` or `NamedTuple`]: the model, or the named tuple of the parameters of its expansion rate
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `TablesModel{T}`: the tables

# Exceptions
- `DomainError` (from `sqrt`) if ``E^2 < 0`` at a redshift of the tables
- `ErrorException` if an integral does not converge (see [`Cosmos._integrate`](@ref))
"""
function _buildTables(::Type{T}, model, integrator::AbstractIntegralAlgorithm) where {T <: Real}
	zSamples = _defaultRedshiftSamples(T)
	χ = zeros(T, length(zSamples))
	τ = zeros(T, length(zSamples))
	for k ∈ firstindex(zSamples) + 1 : lastindex(zSamples)
		χ[k] = χ[k - 1] + _χ(model, zSamples[k], zSamples[k - 1], integrator)
		τ[k] = τ[k - 1] + _τ(model, zSamples[k], zSamples[k - 1], integrator)
	end

	E = [_scalingFunctionAt(model, zk) for zk ∈ zSamples]
	x = log1p.(zSamples)
	χTable = InterpolationHermite(_strictlyIncreasing(x, χ, (1 .+ zSamples) ./ E)...)
	τTable = InterpolationHermite(_strictlyIncreasing(x, τ, 1 ./ E)...)
	return TablesModel(χTable, τTable, model.Ωk)
end


@doc raw"""
	_defaultRedshiftSamples(F)

The redshift samples of the tables, in the floating-point type `F`: ``z = 0``, 30 values logarithmically spaced from ``10^{-6}`` to ``0.02``, and 461 values uniformly spaced in ``x = \ln(1 + z)`` from 0 to ``\ln(1 + 10^4)``.
"""
function _defaultRedshiftSamples(::Type{F}) where {F}
	zUniform = expm1.(range(zero(F), log1p(F(10_000)); length = 461))
	# expm1 of the last knot is not exactly 10⁴
	zUniform[end] = F(10_000)
	zNearZero = exp10.(range(F(-6), log10(F(2) / 100); length = 30))
	return sort!(unique!(vcat(zUniform, zNearZero)))
end


###################################################################################################
#                                        conversion methods                                       #
###################################################################################################


@doc """
	AbstractConversionMethod

Abstract supertype of the methods that convert redshifts into distance and time measures, and back.
A method is passed as the last positional argument of the constructors of the measures and of the conversions to redshift, e.g. `DistanceComoving(cosmo, z, ConversionInterpolation())` or `Redshift(d, ConversionQuadrature())`.
The two methods trade accuracy for speed:
- [`ConversionQuadrature`](@ref): accurate to the tolerance of the numerical integrals, computed with Integrals.jl
- [`ConversionInterpolation`](@ref): cubic interpolation of the tables of the model, several times faster (see its documentation for the accuracy)

Without a method, the measures are computed from redshifts with `ConversionQuadrature`, and redshifts from measures with `ConversionInterpolation`.
"""
abstract type AbstractConversionMethod end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	ConversionQuadrature()

Conversion between redshifts and distance or time measures accurate to the tolerance of the numerical integrals, computed with Integrals.jl.
The integrals are computed by the algorithm given by the keyword `integrator` of the constructors and conversions of the measures (default `QuadGKJL()`, the adaptive Gauss-Kronrod rule of QuadGK.jl), over `u = 1 - a = z / (1 + z)` up to `z = 1` and over `s = √a` beyond (see `Cosmos._χ` and `Cosmos._τ`), with the relative tolerance `eps^(2/3)` of the floating-point type of the integration limits, that of the redshifts (see `Cosmos._integrate`); the results are then converted to the element type `T` of the model.
Each integral is checked for convergence, and one that does not converge throws an `ErrorException` (see `Cosmos._integrate`).

From redshifts, the measure is integrated at each call, directly between the redshifts of the source and of the observer; this is the default.
Any redshifts greater than -1 are accepted, including negative ones, provided that ``E^2 > 0`` between them.
To redshifts, the root found on the tables of the model (see [`ConversionInterpolation`](@ref), whose branch convention applies) is found again in ``x = \ln(1 + z)`` with the integrals, by the bracketing method `A42()` of Roots.jl on the interval of the tables that contains it; at the maximum of a measure, or for a root closer to an end of that interval than the error of the tables, where the integrals may not change sign over the interval, the root of the tables is returned (see `Cosmos._refineRedshift`).

In round trips redshift → measure → redshift with the samples of the tables, at 400 redshifts logarithmically spaced from ``10^{-4}`` to 9999 on the increasing branch of each measure, in the models listed in [`ConversionInterpolation`](@ref), the largest relative errors of the redshift were `1.4 × 10⁻¹³` for the measures derived from ``\chi`` and `2.2 × 10⁻¹⁰` for the lookback time and the light-travel distance, which become insensitive to the redshift as the lookback time approaches the age of the Universe; for the angular-diameter distance of the Milne model, which flattens as ``(1 + z)^{-3}`` at high redshifts, it was `4.6 × 10⁻⁸`.
These are observations, not guaranteed bounds.

# Example
```julia
cosmo = CosmologyPlanck()
d = DistanceComoving(cosmo, Redshift(1.))
Redshift(d, ConversionQuadrature()) # z = 1, to the accuracy of the integral
```
"""
struct ConversionQuadrature <: AbstractConversionMethod 
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	ConversionInterpolation()

Conversion between redshifts and distance or time measures with the tables of the model (see [`Cosmos.TablesModel`](@ref)): piecewise cubic Hermite interpolations of the dimensionless comoving distance ``\chi`` and lookback time ``\tau`` as functions of ``x = \ln(1 + z)``, with their exact derivatives at the redshift samples, which cover ``0 \le z \le 10^4`` (see [`Cosmos._defaultRedshiftSamples`](@ref)).

From redshifts, the integral between the observer and the source is the difference of two tabulated values (a single value for an observer at ``z_0 = 0``), and the measure follows from it (see `Cosmos._mapMeasure`).
Negative redshifts are not tabulated: they need [`ConversionQuadrature`](@ref), from redshifts to measures only.

To redshifts, for an observer at ``z_0 = 0``, the redshift is the root of the tabulated measure, found by a binary search on the samples and the bracketing method `A42()` of Roots.jl on the cubic of the bracketing interval (see `Cosmos._findRedshiftOnTables`); this is the default.
Not every measure increases with the redshift: the angular-diameter distance has a maximum (at ``z \approx 1.6`` for ``\Omega_\text{m} \approx 0.3``), and in strongly closed models the transverse comoving and luminosity distances have one at the equator, ``\sqrt{-\Omega_k} \chi = \pi / 2``.
The inversion **returns the smallest redshift with the given measure**, on the branch from ``z = 0`` to the first maximum, which is located on the tables when the model is built; a value above the maximum has no redshift and throws a `DomainError`.
Hence an angular-diameter distance computed at a redshift beyond its maximum converts back to the redshift on the near side of the maximum with the same distance.

The accuracy depends on the redshift samples of the tables (see [`Cosmos._defaultRedshiftSamples`](@ref)).
With these samples, at 400 redshifts logarithmically spaced from ``10^{-4}`` to 9999 on the increasing branch of each measure, in flat, open (``\Omega_k = 0.1``) and closed (``\Omega_k = -0.1``) ΛCDM, Einstein-de Sitter, Milne and flat w₀wₐCDM (``w_0 = -0.9``, ``w_a = 0.1``) models, the largest relative errors measured with respect to [`ConversionQuadrature`](@ref) were `4.7 × 10⁻⁸` for the measures and `4.8 × 10⁻⁸` for the redshifts, except for the angular-diameter distance close to its maximum, where ``\text{d} z / \text{d} d_A`` diverges (`2.6 × 10⁻⁷` in the closed model), and at high redshifts in the Milne model, where it flattens (`1.6 × 10⁻⁷`).
In a strongly closed model without radiation (``\Omega_\text{m} = 4``, ``\Omega_k = -3``), whose integrands vary faster, they were up to `1.4 × 10⁻⁶`.
The arithmetic is in the element type of the model, and the accuracy figures above are for `Float64`.
These are observations, not guaranteed bounds.
In `Float64`, for `CosmologicalModel(0.69, 0.29)` (medians of BenchmarkTools on an Apple M1 Max), a measure from a redshift took 39 ns (155 to 181 ns with [`ConversionQuadrature`](@ref)), and a redshift from a measure 60 to 171 ns, without allocations.

# Exceptions
- `DomainError` if a redshift lies outside the tables (``z < 0`` or ``z > 10^4``), or if a measure is negative, `NaN` or above the maximum of its branch

# Example
```julia
cosmo = CosmologyPlanck()
DistanceComoving(cosmo, Redshift(1.), ConversionInterpolation())
```
"""
struct ConversionInterpolation <: AbstractConversionMethod
end


###################################################################################################
#                             maps from the integrals to the measures                             #
###################################################################################################


@doc raw"""
	_transverseFactor(v)

Ratio ``S = d_M / d_C`` of the transverse comoving distance to the line-of-sight comoving distance, as a function of the single variable ``v = \Omega_k \chi^2``, with ``\chi = d_C / d_H`` and the present-day Hubble distance ``d_H``:
```math
	S(v) = \frac{d_M}{d_C} =
		\begin{cases}
			\sinh(\sqrt{v}) / \sqrt{v} & v > 0 \\
			1 & v = 0 \\
			\sin(\sqrt{-v}) / \sqrt{-v} & v < 0
		\end{cases}
```
Hence ``d_M = d_C \, S(\Omega_k \chi^2)`` is ``d_H \sinh(\sqrt{\Omega_k} \chi) / \sqrt{\Omega_k}`` in an open universe (``\Omega_k > 0``), ``d_C`` in a flat one, and ``d_H \sin(\sqrt{|\Omega_k|} \chi) / \sqrt{|\Omega_k|}`` in a closed one (``\Omega_k < 0``), where it decreases beyond the equator, ``\sqrt{|\Omega_k|} \chi > \pi / 2``.
``S`` is even in ``\chi``, so that ``d_M = d_C \, S(\Omega_k (d_C / d_H)^2)`` is odd in ``d_C``; in a closed universe, ``d_M`` changes sign beyond the antipode, ``\sqrt{-\Omega_k} \chi > \pi``.
It is the Stumpff function ``c_1(-v)``, with ``c_n(x) = \sum_{k = 0}^\infty (-x)^k / (2 k + n)!``; the derivative ``\text{d} d_M / \text{d} d_C`` is ``c_0(-v)`` (see [`Cosmos._transverseDerivative`](@ref)), and the factor of the comoving volume, [`Cosmos._comovingVolumeFactor`](@ref), is ``6 c_3(-4 v)``, of the same family.

The geometry is read from the value of `v`, i.e. of ``\Omega_k``.
`iszero(v)` is tested first and `v > 0` second, so that the closed branch comes last and a `NaN` propagates; every branch returns the type of a floating-point `v` (`one(v)` for `v = 0`).

# Input
- `v` [`Real`]: the argument ``\Omega_k (d_C / d_H)^2``

# Output
- `Real`: ``S(v) = d_M / d_C``
"""
@inline _transverseFactor(v::Real) = begin
	iszero(v) && return one(v)
	if v > 0
		y = sqrt(v)
		return sinh(y) / y
	end
	y = sqrt(-v)
	return sin(y) / y
end


@doc raw"""
	_transverseDerivative(v)

Derivative of the transverse comoving distance with respect to the line-of-sight comoving distance, as a function of ``v = \Omega_k \chi^2`` (see [`Cosmos._transverseFactor`](@ref), whose branches it shares):
```math
	\frac{\text{d} d_M}{\text{d} d_C} =
		\begin{cases}
			\cosh(\sqrt{v}) & v > 0 \\
			1 & v = 0 \\
			\cos(\sqrt{-v}) & v < 0
		\end{cases}
```
the Stumpff function ``c_0(-v)``.
In a closed universe, ``\cos(\sqrt{-v})`` vanishes where ``\sqrt{-v}`` is an odd multiple of ``\pi / 2``, the first being the equator; near these zeros it loses relative accuracy, while its absolute error stays at the rounding level of its argument, which only matters as a slope, of the tables (see [`Cosmos._mapMeasureAndSlope`](@ref)).
"""
@inline _transverseDerivative(v::Real) = begin
	iszero(v) && return one(v)
	v > 0 && return cosh(sqrt(v))
	return cos(sqrt(-v))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_mapMeasure(key, Ωk, I, onePlusZ, onePlusZ0)

Dimensionless measure `key` of a source at the redshift ``z`` for an observer at ``z_0``, the measure in units of its scale (see [`Cosmos._getScale`](@ref)), from the integral ``I`` between the redshifts (see [`Cosmos._computeIntegral`](@ref)), with ``\chi = \chi(z_0, z)`` and ``\tau = \tau(z_0, z)`` of [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref):

| measure | key | integral | scale | dimensionless measure |
| :--- | :--- | :--- | :--- | :--- |
| comoving distance ``d_C`` | `Val(:comoving)` | ``\chi`` | ``d_H`` | ``\chi`` |
| conformal time ``\eta`` | `Val(:conformal)` | ``\chi`` | ``t_H`` | ``\chi`` |
| transverse comoving distance ``d_M`` | `Val(:transverseComoving)` | ``\chi`` | ``d_H`` | ``\chi \, S(\Omega_k \chi^2)`` |
| angular-diameter distance ``d_A`` | `Val(:angularDiameter)` | ``\chi`` | ``d_H`` | ``\chi \, S(\Omega_k \chi^2) / (1 + z)`` |
| luminosity distance ``d_L`` | `Val(:luminosity)` | ``\chi`` | ``d_H`` | ``\chi \, S(\Omega_k \chi^2) \, (1 + z) / (1 + z_0)^2`` |
| light-travel distance ``d_\text{LT}`` | `Val(:lightTravel)` | ``\tau`` | ``d_H`` | ``\tau`` |
| lookback time ``t_L`` | `Val(:lookback)` | ``\tau`` | ``t_H`` | ``\tau`` |

with the present-day Hubble distance ``d_H = c / H_0`` and Hubble time ``t_H = 1 / H_0``, and the ratio ``S = d_M / d_C`` of [`Cosmos._transverseFactor`](@ref).
The luminosity distance satisfies Etherington's relation ``d_L = ((1 + z) / (1 + z_0))^2 d_A``.

# Input
- `key` [`Val`]: the measure, one of the keys above
- `Ωk` [`Real`]: the curvature density parameter
- `I` [`Real`]: the integral, ``\chi`` or ``\tau``, between the redshifts
- `onePlusZ`, `onePlusZ0` [`Real`]: ``1 + z`` and ``1 + z_0``

# Output
- `Real`: the dimensionless measure
"""
@inline _mapMeasure(::Val, Ωk::Real, I::Real, onePlusZ::Real, onePlusZ0::Real) = I
@inline _mapMeasure(::Val{:transverseComoving}, Ωk::Real, χ::Real, onePlusZ::Real, onePlusZ0::Real) = χ * _transverseFactor(Ωk * χ ^ 2)
@inline _mapMeasure(::Val{:angularDiameter}, Ωk::Real, χ::Real, onePlusZ::Real, onePlusZ0::Real) = _mapMeasure(Val(:transverseComoving), Ωk, χ, onePlusZ, onePlusZ0) / onePlusZ
@inline _mapMeasure(::Val{:luminosity}, Ωk::Real, χ::Real, onePlusZ::Real, onePlusZ0::Real) = _mapMeasure(Val(:transverseComoving), Ωk, χ, onePlusZ, onePlusZ0) * onePlusZ / onePlusZ0 ^ 2


@doc raw"""
	_mapMeasureAndSlope(key, Ωk, I, I′, onePlusZ)

Dimensionless measure `key` of a source at the redshift ``z`` for an observer at ``z_0 = 0`` (see [`Cosmos._mapMeasure`](@ref)) and its derivative with respect to ``x = \ln(1 + z)``, from the integral ``I`` and its derivative ``I'`` with respect to ``x``, ``\text{d} \chi / \text{d} x = (1 + z) / E(z)`` or ``\text{d} \tau / \text{d} x = 1 / E(z)``:
- ``\chi``, ``\tau``: ``(I, I')``
- ``d_M / d_H``: ``(\chi S, C \chi')``, with ``C = \text{d} d_M / \text{d} d_C`` of [`Cosmos._transverseDerivative`](@ref)
- ``d_A / d_H``: ``(d_M / (1 + z), (d_M' - d_M) / (1 + z))``, in units of ``d_H``
- ``d_L / d_H``: ``(d_M (1 + z), (d_M' + d_M) (1 + z))``, in units of ``d_H``

since ``1 + z = e^x``.
It serves the tables of the model (see [`Cosmos.TablesModel`](@ref)) and the inversions.
"""
@inline _mapMeasureAndSlope(::Val, Ωk::Real, I::Real, I′::Real, onePlusZ::Real) = (I, I′)

@inline _mapMeasureAndSlope(::Val{:transverseComoving}, Ωk::Real, χ::Real, χ′::Real, onePlusZ::Real) = begin
	v = Ωk * χ ^ 2
	return χ * _transverseFactor(v), _transverseDerivative(v) * χ′
end

@inline _mapMeasureAndSlope(::Val{:angularDiameter}, Ωk::Real, χ::Real, χ′::Real, onePlusZ::Real) = begin
	dM, dM′ = _mapMeasureAndSlope(Val(:transverseComoving), Ωk, χ, χ′, onePlusZ)
	return dM / onePlusZ, (dM′ - dM) / onePlusZ
end

@inline _mapMeasureAndSlope(::Val{:luminosity}, Ωk::Real, χ::Real, χ′::Real, onePlusZ::Real) = begin
	dM, dM′ = _mapMeasureAndSlope(Val(:transverseComoving), Ωk, χ, χ′, onePlusZ)
	return dM * onePlusZ, (dM′ + dM) * onePlusZ
end


@doc raw"""
	_computeIntegral(key, model, z, z0, integrator)

The integral of the measure `key` between the redshifts `z0` and `z`, ``\tau`` (see [`Cosmos._τ`](@ref)) for the light-travel distance and the lookback time and ``\chi`` (see [`Cosmos._χ`](@ref)) for the other measures.
"""
@inline _computeIntegral(::Union{Val{:lightTravel}, Val{:lookback}}, model, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = _τ(model, z, z0, integrator)
@inline _computeIntegral(::Val, model, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = _χ(model, z, z0, integrator)


@doc """
	_getScale(key, model)
	_getUnits(key)

Scale of the measure `key`, the present-day Hubble time `t_H` (in Gyr) for the conformal and lookback times and the present-day Hubble distance `d_H` (in Mpc) for the distances, and the units of the measure, its S.I. unit (of the numbers of `ɄnitSys`) and the unit of `UnitSys`.
"""
@inline _getScale(::Union{Val{:conformal}, Val{:lookback}}, model) = _hubbleTimeToday(model)
@inline _getScale(::Val, model) = _hubbleDistanceToday(model)


@inline _getUnits(::Union{Val{:conformal}, Val{:lookback}}) = (u"s", u"Gyr")
@inline _getUnits(::Val) = (u"m", u"Mpc")


###################################################################################################
#                     forward conversions: from redshift to distance and time                     #
###################################################################################################


@doc """
	_convertRedshiftToMeasure(method, key, U, model, z, z0, integrator)

The measure `key` (see [`Cosmos._mapMeasure`](@ref)) of a source at the redshift `z` for an observer at `z0`, in the unit system `U`: a number in S.I. units for `ɄnitSys`, a quantity in Mpc or Gyr for `UnitSys`.
With [`ConversionQuadrature`](@ref), the integral between the redshifts is computed with the algorithm `integrator` in the promoted type of the redshifts and of the model (see [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref)); with [`ConversionInterpolation`](@ref), it is the difference of two values of the table (a single value for `z0 = 0`), and `integrator` is not used.
It is positive for `z > z0`.
The constructors of the measure types call it and convert the result to the element type of the model.

# Exceptions
- `DomainError` with [`ConversionInterpolation`](@ref) if a redshift lies outside the tables
- the exceptions of [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref) with [`ConversionQuadrature`](@ref)
"""
function _convertRedshiftToMeasure(::ConversionQuadrature, key::Val, U::AbstractUnitSystem, model, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm)
	I = _computeIntegral(key, model, z, z0, integrator)
	q = _mapMeasure(key, model.Ωk, I, 1 + z, 1 + z0)
	return toUnitSystem(U, q * _getScale(key, model), _getUnits(key)...)
end

function _convertRedshiftToMeasure(::ConversionInterpolation, key::Val, U::AbstractUnitSystem, model, z::Real, z0::Real, ::AbstractIntegralAlgorithm)
	table = _getTable(model.tables, key)
	I = iszero(z0) ? _tabulatedAt(table, z) : _tabulatedAt(table, z) - _tabulatedAt(table, z0)
	q = _mapMeasure(key, model.Ωk, I, 1 + z, 1 + z0)
	return toUnitSystem(U, q * _getScale(key, model), _getUnits(key)...)
end


@doc """
	_tabulatedAt(table, z)

The value of the table `table` at the redshift `z`, which must lie within the tables; a `DomainError` is thrown otherwise.
"""
@inline _tabulatedAt(table::InterpolationHermite, z::Real) = begin
	x = log1p(z)
	zero(x) ≤ x ≤ last(table.knots) || _throwOutsideTables(table, z)
	return table(x)
end


@noinline _throwOutsideTables(table::InterpolationHermite, z::Real) = begin
	throw(DomainError(z, "The redshift z = $(z) lies outside the tables of the model, which cover 0 ≤ z ≤ $(expm1(last(table.knots))). ConversionQuadrature() works for any z > -1."))
	return nothing
end


###################################################################################################
#                     inverse conversions: from distance and time to redshift                     #
###################################################################################################


@doc raw"""
	_convertMeasureToRedshift(method, key, model, value, integrator)

Redshift of a source whose measure `key` (see [`Cosmos._mapMeasure`](@ref)) is `value`, for an observer at ``z_0 = 0``.
The redshift is the smallest one with this measure, on the branch from ``z = 0`` to the first maximum of the measure (see [`Cosmos.BranchInversion`](@ref)).
It is found on the tables (see [`Cosmos._findRedshiftOnTables`](@ref)), and, with [`ConversionQuadrature`](@ref), refined with the integrals (see [`Cosmos._refineRedshift`](@ref)).

# Input
- `method` [`AbstractConversionMethod`]: the conversion method
- `key` [`Val`]: the measure
- `model` [`CosmologicalModel{T}`]: the cosmological model, with its tables
- `value` [`Real` or `Quantity`]: the measure, in S.I. units if it is a number
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl, used by [`ConversionQuadrature`](@ref)

# Output
- `Real`: the redshift

# Exceptions
- `DomainError` if the measure is negative, `NaN` or above the maximum of its branch
"""
function _convertMeasureToRedshift(method::AbstractConversionMethod, key::Val, model, value::MaybeUnit{AbstractQuantity}, integrator::AbstractIntegralAlgorithm)
	T = eltype(model)
	q = T(_toDimensionless(key, model, value))
	tables = model.tables
	branch = _getBranch(tables, key)
	zero(q) ≤ q ≤ branch.qMax || _throwOutsideBranch(key, model, value)
	x, xLow, xHigh = _findRedshiftOnTables(key, model.Ωk, _getTable(tables, key), tables.onePlusZ, branch, q)
	return _refineRedshift(method, key, model, q, x, xLow, xHigh, integrator)
end


@inline _toDimensionless(key::Val, model, value::Real) = value / ustrip(first(_getUnits(key)), _getScale(key, model))
@inline _toDimensionless(key::Val, model, value::AbstractQuantity) = uconvert(NoUnits, value / _getScale(key, model))


@noinline _throwOutsideBranch(key::Val, model, value::MaybeUnit{AbstractQuantity}) = begin
	tables = model.tables
	branch = _getBranch(tables, key)
	qMax = toUnitSystem(getUnitSystem(value), branch.qMax * _getScale(key, model), _getUnits(key)...)
	zMax = expm1(branch.xMax)
	reason = if ! (_toDimensionless(key, model, value) ≥ 0)
		"negative values belong to sources at negative redshifts, which the tables (z ≥ 0) do not cover, and NaN to none"
	elseif branch.kEnd < length(_getTable(tables, key).knots)
		"the measure has a maximum $(qMax) at z = $(zMax): no redshift has a larger value, and smaller values also have a solution beyond the maximum, which the inversion does not return"
	else
		"the tables of the model end at z = $(zMax), where the measure is $(qMax)"
	end
	throw(DomainError(value, "The measure must lie in [0, $(qMax)] to have a redshift: $(reason)."))
	return nothing
end


@doc raw"""
	_findRedshiftOnTables(key, Ωk, table, onePlusZ, branch, q)

Root ``x = \ln(1 + z)`` of the tabulated dimensionless measure `key` equal to `q`, with ``0 \le q \le q_\text{max}`` on the branch `branch`, and the interval of the tables that brackets it.
A binary search over the knots of the branch (see [`Cosmos._firstTrue`](@ref)), with the measure evaluated at the knots from the values and slopes of the table and ``1 + z`` at the knots `onePlusZ`, finds the interval; the root on the cubic of that interval, mapped to the measure, is found by the bracketing method `A42()` of Roots.jl.
The interval that contains the maximum of a measure ends at the maximum, so that every value up to it has a redshift.

# Output
- `Tuple{T, T, T}`: the root and the ends of the bracketing interval
"""
function _findRedshiftOnTables(key::Val, Ωk::T, table::InterpolationHermite{T}, onePlusZ::Vector{T}, branch::BranchInversion{T}, q::T) where {T}
	(; knots, values, slopes) = table
	(; kEnd, xMax, qMax) = branch
	measureAtKnot(k) = first(_mapMeasureAndSlope(key, Ωk, values[k], slopes[k], onePlusZ[k]))
	k = _firstTrue(k -> measureAtKnot(k) ≥ q, firstindex(knots) : kEnd)
	k ≤ kEnd && measureAtKnot(k) == q && return knots[k], knots[max(k - 1, firstindex(knots))], k < kEnd ? knots[k + 1] : xMax

	j, xHigh = k ≤ kEnd ? (k - 1, knots[k]) : (kEnd, xMax)
	measureAt(x) = first(_mapMeasureAndSlope(key, Ωk, _hermiteAndSlopeAt(table, j, x)..., exp(x)))
	return find_zero(x -> measureAt(x) - q, (knots[j], xHigh), A42()), knots[j], xHigh
end


@doc """
	_firstTrue(predicate, indices)

First index of `indices` for which `predicate` holds, by binary search, assuming that it is false and then true; `last(indices) + 1` if it never holds.
"""
function _firstTrue(predicate::P, indices::AbstractUnitRange) where {P}
	low, high = first(indices), last(indices) + 1
	while low < high
		middle = (low + high) >>> 1
		predicate(middle) ? (high = middle) : (low = middle + 1)
	end
	return low
end


@doc raw"""
	_refineRedshift(method, key, model, q, x, xLow, xHigh, integrator)

The redshift ``z = e^x - 1`` of the root ``x`` found on the tables with [`ConversionInterpolation`](@ref).
With [`ConversionQuadrature`](@ref), the root is found again with the dimensionless measure `key` computed from the integral with the algorithm `integrator`, by the bracketing method `A42()` of Roots.jl on the interval `[xLow, xHigh]` of the tables that contains the root of the tables.
If the measure from the integrals minus `q` does not change sign over that interval, which happens at the maximum of a measure or for a root closer to an end of the interval than the error of the tables, the root of the tables is returned.
"""
@inline _refineRedshift(::ConversionInterpolation, key::Val, model, q::Real, x::Real, xLow::Real, xHigh::Real, ::AbstractIntegralAlgorithm) = expm1(x)

function _refineRedshift(::ConversionQuadrature, key::Val, model, q::Real, x::Real, xLow::Real, xHigh::Real, integrator::AbstractIntegralAlgorithm)
	residual(x) = _mapMeasure(key, model.Ωk, _computeIntegral(key, model, expm1(x), zero(x), integrator), exp(x), one(x)) - q
	sign(residual(xLow)) * sign(residual(xHigh)) ≤ 0 || return expm1(x)
	return expm1(find_zero(residual, (xLow, xHigh), A42()))
end


# ----------------------------------------------------------------------------------------------- #
