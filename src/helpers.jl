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

Tables of a [`CosmologicalModel`](@ref) built with `tabulateData = true`, from which every conversion between redshifts and distance or time measures of the model is interpolated, in both directions, instead of integrated (see [`Cosmos._convertRedshiftToMeasure`](@ref) and [`Cosmos._convertMeasureToRedshift`](@ref)).
They hold the dimensionless comoving distance ``\chi(0, z)`` and lookback time ``\tau(0, z)`` (see [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref)) as cubic Hermite interpolations in ``x = \ln(1 + z)``, with the exact slopes ``\text{d} \chi / \text{d} x = (1 + z) / E`` and ``\text{d} \tau / \text{d} x = 1 / E`` at the knots (see [`Cosmos._computeIntegralSlope`](@ref)), for ``z_\text{min} \le z \le z_\text{max}``, the keyword `tabulationRange` of the model (by default ``0 \le z \le 10^4``; see [`Cosmos._redshiftSamples`](@ref)).
The knot ``x = 0``, of index `kZero`, is always present, and both values are exactly 0 there.
Every measure follows from one of them (see [`Cosmos._mapMeasure`](@ref)).

From redshifts, the integral between the observer and the source is the difference of two tabulated values (a single value for an observer at ``z_0 = 0``), and the measure follows from it; a redshift outside the tables throws a `DomainError`.
To redshifts, for an observer at ``z_0 = 0``, the redshift is the root of the tabulated measure, found by a binary search on the knots from ``x = 0`` and the bracketing method `A42()` of Roots.jl on the cubic of the bracketing interval (see [`Cosmos._findRedshiftOnTables`](@ref)); only redshifts ``z \ge 0`` are returned, even if the tables extend to negative ones.
For each measure, the end of its increasing branch is located when the tables are built: the first knot above ``x = 0`` where the slope of the measure is not positive, and then the maximum on the cubic of the preceding interval, by bisection on its slope (see [`Cosmos.BranchInversion`](@ref)).

The accuracy depends on the redshift samples of the tables (see [`Cosmos._redshiftSamples`](@ref)).
With the samples of the default range, ``0 \le z \le 10^4``, at 400 redshifts logarithmically spaced from ``10^{-4}`` to 9999 on the increasing branch of each measure, in flat, open (``\Omega_k = 0.1``) and closed (``\Omega_k = -0.1``) ΛCDM, Einstein-de Sitter, Milne and flat w₀wₐCDM (``w_0 = -0.9``, ``w_a = 0.1``) models, the largest relative errors measured with respect to the integrals were `4.7 × 10⁻⁸` for the measures and `4.8 × 10⁻⁸` for the redshifts, except for the angular-diameter distance close to its maximum, where ``\text{d} z / \text{d} d_A`` diverges (`2.6 × 10⁻⁷` in the closed model), and at high redshifts in the Milne model, where it flattens (`1.6 × 10⁻⁷`).
In a strongly closed model without radiation (``\Omega_\text{m} = 4``, ``\Omega_k = -3``), whose integrands vary faster, they were up to `1.4 × 10⁻⁶`.
The arithmetic is in the element type of the model, and the accuracy figures above are for `Float64`.
These are observations, not guaranteed bounds.

# Fields
- `χ` [`InterpolationHermite{T}`]: ``\chi(0, z)`` as a function of ``x``
- `τ` [`InterpolationHermite{T}`]: ``\tau(0, z)`` as a function of ``x``
- `branches` [`NamedTuple`]: the [`Cosmos.BranchInversion`](@ref) of each measure, by the keys of [`Cosmos._mapMeasure`](@ref)
- `onePlusZ` [`Vector{T}`]: ``1 + z = e^x`` at the knots, shared by the two tables, for the maps of the inversions
- `zMin`, `zMax` [`T`]: the range of redshifts of the tables, as given to [`Cosmos._buildTables`](@ref); the first and last knots are their `log1p`
- `kZero` [`Int`]: the index of the knot ``x = 0``, where the branches and the inversions start

# Constructors
	TablesModel(χ, τ, Ωk, zMin, zMax)

with the curvature density parameter `Ωk`, which locates the branches, and the range of redshifts `zMin`, `zMax` of the tables; the two tables must have the same knots, one of which is ``x = 0``.
"""
struct TablesModel{T <: Real}
	χ::InterpolationHermite{T}
	τ::InterpolationHermite{T}
	branches::NamedTuple{(:comoving, :transverseComoving, :angularDiameter, :luminosity, :conformal, :lightTravel, :lookback), NTuple{7, BranchInversion{T}}}
	onePlusZ::Vector{T}
	zMin::T
	zMax::T
	kZero::Int
end

TablesModel(χ::InterpolationHermite{T}, τ::InterpolationHermite{T}, Ωk::Real, zMin::Real, zMax::Real) where {T} = begin
	χ.knots == τ.knots || throw(ArgumentError("The tables of χ and τ must have the same knots."))
	kZero = findfirst(iszero, χ.knots)
	! isnothing(kZero) || throw(ArgumentError("The tables must have a knot at x = 0, i.e. z = 0, but their knots, from $(first(χ.knots)) to $(last(χ.knots)), do not include it."))
	keys = (:comoving, :transverseComoving, :angularDiameter, :luminosity, :conformal, :lightTravel, :lookback)
	onePlusZ = exp.(χ.knots)
	branches = map(key -> _findBranch(Val(key), T(Ωk), _getTable((; χ = χ, τ = τ), Val(key)), onePlusZ, kZero), keys)
	return TablesModel{T}(χ, τ, NamedTuple{keys}(branches), onePlusZ, T(zMin), T(zMax), kZero)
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
	_findBranch(key, Ωk, table, onePlusZ, kZero)

The increasing branch of the measure `key` on the table of its integral, with ``1 + z`` at its knots and the index `kZero` of the knot ``x = 0`` (see [`Cosmos.BranchInversion`](@ref)).
The slope of the measure at ``x = 0`` is 1 for every measure; the branch starts at the knot ``x = 0`` and ends before the first knot above it where the slope is not positive, and its maximum is the root of the slope on the cubic of the preceding interval, found by the method `Bisection()` of Roots.jl, down to adjacent floating-point numbers.
The knots below ``x = 0``, if any, are not part of the branch.
"""
function _findBranch(key::Val, Ωk::T, table::InterpolationHermite{T}, onePlusZ::Vector{T}, kZero::Int) where {T}
	(; knots, values, slopes) = table
	n = length(knots)
	kNonPositive = findnext(k -> ! (last(_mapMeasureAndSlope(key, Ωk, values[k], slopes[k], onePlusZ[k])) > 0), eachindex(knots), kZero + 1)
	isnothing(kNonPositive) && return BranchInversion{T}(n, knots[n], first(_mapMeasureAndSlope(key, Ωk, values[n], slopes[n], onePlusZ[n])))

	k = kNonPositive - 1
	measureAt(x) = _mapMeasureAndSlope(key, Ωk, _hermiteAndSlopeAt(table, k, x)..., exp(x))
	xMax = find_zero(x -> last(measureAt(x)), (knots[k], knots[k + 1]), Bisection())
	return BranchInversion{T}(k, xMax, first(measureAt(xMax)))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_buildTables(T, model, zMin, zMax, integrator)

Tables of the model `model` over the redshifts ``z_\text{min} \le z \le z_\text{max}``, at the redshift samples of [`Cosmos._redshiftSamples`](@ref) (see [`Cosmos.TablesModel`](@ref)), from its parameters: the constructor of [`CosmologicalModel`](@ref) calls it, with `tabulateData = true`, on the named tuple of the parameters of the expansion rate of the model it builds (see [`Cosmos.computeScaledExpansionRate`](@ref)).
The samples are in the element type `T`, and the integrals between consecutive samples are computed by [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref) with the algorithm `integrator` and accumulated in `T` outward from ``z = 0``, in both directions (negative increments below ``z = 0``), so that both tables are exactly 0 at ``z = 0``.
The slopes at the knots are those of [`Cosmos._computeIntegralSlope`](@ref); knots that rounding in `T` makes equal are dropped (see [`Cosmos._strictlyIncreasing`](@ref)).
Two integrals are computed per sample.

# Input
- `T` [`Type{<: Real}`]: the element type of the model
- `model` [`CosmologicalModel{T}` or `NamedTuple`]: the model, or the named tuple of the parameters of its expansion rate
- `zMin`, `zMax` [`Real`]: the range of redshifts of the tables, with ``-1 < z_\text{min} \le 0 < z_\text{max} < \infty``, validated by the constructor of [`CosmologicalModel`](@ref)
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `TablesModel{T}`: the tables

# Exceptions
- `DomainError` (from `sqrt`) if ``E^2 < 0`` at a redshift of the tables
- `ErrorException` if an integral does not converge (see [`Cosmos._integrate`](@ref))
"""
function _buildTables(::Type{T}, model, zMin::Real, zMax::Real, integrator::AbstractIntegralAlgorithm) where {T <: Real}
	zSamples = _redshiftSamples(T, zMin, zMax)
	kZero = findfirst(iszero, zSamples)
	χ = zeros(T, length(zSamples))
	τ = zeros(T, length(zSamples))
	for k ∈ kZero + 1 : lastindex(zSamples)
		χ[k] = χ[k - 1] + _χ(model, zSamples[k], zSamples[k - 1], integrator)
		τ[k] = τ[k - 1] + _τ(model, zSamples[k], zSamples[k - 1], integrator)
	end
	for k ∈ kZero - 1 : -1 : firstindex(zSamples)
		χ[k] = χ[k + 1] + _χ(model, zSamples[k], zSamples[k + 1], integrator)
		τ[k] = τ[k + 1] + _τ(model, zSamples[k], zSamples[k + 1], integrator)
	end

	x = log1p.(zSamples)
	χSlopes = [_computeIntegralSlope(Val(:comoving), model, inv(1 + z)) for z ∈ zSamples]
	τSlopes = [_computeIntegralSlope(Val(:lookback), model, inv(1 + z)) for z ∈ zSamples]
	χTable = InterpolationHermite(_strictlyIncreasing(x, χ, χSlopes)...)
	τTable = InterpolationHermite(_strictlyIncreasing(x, τ, τSlopes)...)
	return TablesModel(χTable, τTable, model.Ωk, zMin, zMax)
end


@doc raw"""
	_redshiftSamples(F, zMin, zMax)

The redshift samples of the tables over ``z_\text{min} \le z \le z_\text{max}``, with ``-1 < z_\text{min} \le 0 < z_\text{max}``, in the floating-point type `F`:
- values uniformly spaced in ``x = \ln(1 + z)`` from 0 to ``\ln(1 + z_\text{max})`` and, if ``z_\text{min} < 0``, from ``\ln(1 + z_\text{min})`` to 0, with, on each side of length ``L`` in ``x``, ``\max(1, \text{round}(L / \Delta x))`` intervals, where ``\Delta x = \ln(1 + 10^4) / 460`` is the spacing of the default range; the ends are exactly ``z_\text{min}`` and ``z_\text{max}``;
- the 30 values logarithmically spaced from ``10^{-6}`` to ``0.02``, and their negatives, that lie within the range, which resolve the small redshifts.

``z = 0`` is always a sample.
For the default range, ``0 \le z \le 10^4``, the samples are the 461 values uniformly spaced in ``x`` from ``z = 0`` to ``10^4`` and the 30 small redshifts, 491 in all, those on which the accuracy of the tables was measured (see [`Cosmos.TablesModel`](@ref)).
"""
function _redshiftSamples(::Type{F}, zMin::Real, zMax::Real) where {F}
	Δx = log1p(F(10_000)) / 460
	xMax = log1p(F(zMax))
	zPositive = expm1.(range(zero(F), xMax; length = max(2, round(Int, xMax / Δx) + 1)))
	# expm1 of the last knot is not exactly zMax
	zPositive[end] = F(zMax)
	zNegative = F[]
	if zMin < 0
		xMin = log1p(F(zMin))
		# x = 0 is the first sample of zPositive
		zNegative = expm1.(range(xMin, zero(F); length = max(2, round(Int, -xMin / Δx) + 1))[begin : end - 1])
		zNegative[begin] = F(zMin)
	end
	zNearZero = exp10.(range(F(-6), log10(F(2) / 100); length = 30))
	zSmall = filter(z -> zMin ≤ z ≤ zMax, vcat(zNearZero, -zNearZero))
	return sort!(unique!(vcat(zNegative, zPositive, zSmall)))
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

Dimensionless measure `key` of a source at the redshift ``z`` for an observer at ``z_0 = 0`` (see [`Cosmos._mapMeasure`](@ref)) and its derivative with respect to ``x = \ln(1 + z)``, from the integral ``I`` and its derivative ``I'`` with respect to ``x``, ``\text{d} \chi / \text{d} x = (1 + z) / E(z)`` or ``\text{d} \tau / \text{d} x = 1 / E(z)`` (see [`Cosmos._computeIntegralSlope`](@ref)):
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


@doc raw"""
	_computeIntegralSlope(key, model, a)

Derivative of the integral of the measure `key` (see [`Cosmos._computeIntegral`](@ref)) with respect to ``x = \ln(1 + z)``, at the scale factor ``a = 1 / (1 + z) = e^{-x}``:
```math
	\frac{\text{d} \chi}{\text{d} x} = \frac{1 + z}{E} = \frac{a}{a^2 E} ,
	\qquad
	\frac{\text{d} \tau}{\text{d} x} = \frac{1}{E} = \frac{a^2}{a^2 E} ,
```
with the scaled expansion rate ``a^2 E`` of [`Cosmos.computeScaledExpansionRate`](@ref), which stays finite at high redshifts, where ``E`` itself would overflow.
Where ``a^2`` underflows, at huge redshifts, the slope of ``\tau`` is exactly 0.
`model` may also be the named tuple of the parameters of the expansion rate, as in [`Cosmos._buildTables`](@ref).
"""
@inline _computeIntegralSlope(::Union{Val{:lightTravel}, Val{:lookback}}, model, a::Real) = a ^ 2 / computeScaledExpansionRate(model, a)
@inline _computeIntegralSlope(::Val, model, a::Real) = a / computeScaledExpansionRate(model, a)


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


@doc raw"""
	_convertRedshiftToMeasure(tables, key, U, model, z, z0, integrator)

The measure `key` (see [`Cosmos._mapMeasure`](@ref)) of a source at the redshift `z` for an observer at `z0`, in the unit system `U`: a number in S.I. units for `ɄnitSys`, a quantity in Mpc or Gyr for `UnitSys`.
It is positive for `z > z0`.
The constructors of the measure types call it with the tables of the model, `model.tables`, which select the method, and convert the result to the element type of the model.

Without tables (`tables = nothing`, a model built without `tabulateData`), the integral is computed at each call, directly between the redshifts of the source and of the observer, by [`Cosmos._χ`](@ref) or [`Cosmos._τ`](@ref) with the algorithm `integrator` (`QuadGKJL()` by default in the callers, the adaptive Gauss-Kronrod rule of QuadGK.jl), over ``u = 1 - a = z / (1 + z)`` up to ``z = 1`` and over ``s = \sqrt{a}`` beyond, with the relative tolerance ``\varepsilon^{2/3}`` of the floating-point type of the integration limits, that of the redshifts, in the promoted type of the redshifts and of the model (see [`Cosmos._integrate`](@ref)).
Each integral is checked for convergence, and one that does not converge throws an `ErrorException`.
Any redshifts greater than -1 are accepted, including negative ones, provided that ``E^2 > 0`` between them.

With the tables of the model, the integral is the difference of two tabulated values (a single value for `z0 = 0`), both redshifts must lie within the tables, and `integrator` is not used (see [`Cosmos.TablesModel`](@ref)).

# Input
- `tables` [`Maybe{TablesModel}`]: the tables of the model, or `nothing`
- `key` [`Val`]: the measure
- `U` [`AbstractUnitSystem`]: the unit system of the result
- `model` [`CosmologicalModel`]: the cosmological model
- `z`, `z0` [`Real`]: the redshifts of the source and of the observer
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl, used without tables

# Exceptions
- `DomainError` with tables if a redshift lies outside them
- the exceptions of [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref) without tables
"""
function _convertRedshiftToMeasure(::Nothing, key::Val, U::AbstractUnitSystem, model, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm)
	I = _computeIntegral(key, model, z, z0, integrator)
	q = _mapMeasure(key, model.Ωk, I, 1 + z, 1 + z0)
	return toUnitSystem(U, q * _getScale(key, model), _getUnits(key)...)
end

function _convertRedshiftToMeasure(tables::TablesModel, key::Val, U::AbstractUnitSystem, model, z::Real, z0::Real, ::AbstractIntegralAlgorithm)
	I = iszero(z0) ? _tabulatedAt(tables, key, z) : _tabulatedAt(tables, key, z) - _tabulatedAt(tables, key, z0)
	q = _mapMeasure(key, model.Ωk, I, 1 + z, 1 + z0)
	return toUnitSystem(U, q * _getScale(key, model), _getUnits(key)...)
end


@doc """
	_tabulatedAt(tables, key, z)

The value at the redshift `z` of the table of the integral of the measure `key` in the tables `tables`, which must cover `z`; a `DomainError` that gives the range of the tables is thrown otherwise.
"""
@inline _tabulatedAt(tables::TablesModel, key::Val, z::Real) = begin
	table = _getTable(tables, key)
	x = log1p(z)
	first(table.knots) ≤ x ≤ last(table.knots) || _throwOutsideTables(tables, z)
	return table(x)
end


@noinline _throwOutsideTables(tables::TablesModel, z::Real) = begin
	throw(DomainError(z, "The redshift z = $(z) lies outside the tables of the model, which cover $(tables.zMin) ≤ z ≤ $(tables.zMax). A model built without tabulateData integrates at any z > -1."))
	return nothing
end


###################################################################################################
#                     inverse conversions: from distance and time to redshift                     #
###################################################################################################


@doc raw"""
	_convertMeasureToRedshift(tables, key, model, value, integrator)

Redshift ``z \ge 0`` of a source whose measure `key` (see [`Cosmos._mapMeasure`](@ref)) is `value`, for an observer at ``z_0 = 0``: the root in ``x = \ln(1 + z)`` of the dimensionless measure minus ``q``, the value in units of the scale of the measure, converted to the element type `T` of the model.
The conversions to redshift of the measure types call it with the tables of the model, `model.tables`, which select the method.

Not every measure increases with the redshift: the angular-diameter distance has a maximum (at ``z \approx 1.6`` for ``\Omega_\text{m} \approx 0.3``), and in strongly closed models the transverse comoving and luminosity distances can have one too, at or beyond the equator ``\sqrt{-\Omega_k} \chi = \pi / 2``.
The inversion **returns the smallest redshift with the given measure**, on the branch from ``z = 0`` to the first maximum of the measure; a value above that maximum throws a `DomainError`.
Hence an angular-diameter distance computed at a redshift beyond its maximum converts back to the redshift on the near side of the maximum with the same distance.
Negative measures, which belong to negative redshifts, are not converted.
A measure below `floatmin(T)`, a subnormal number, converts to ``z = q``: every measure is ``z + O(z^2)``, its slope at ``z = 0`` being ``1 / E(0) = 1``, so that the correction is far below the precision of ``q``, whereas the integrals of subnormal limits are 0 and the tables do not resolve such redshifts.

Without tables (`tables = nothing`, a model built without `tabulateData`), the measure is computed from the integral from ``z = 0`` (see [`Cosmos._computeIntegral`](@ref)), with the algorithm `integrator`, and its slope from [`Cosmos._computeIntegralSlope`](@ref).
The root is bracketed between ``x_\text{low} = 0`` and ``x_\text{high} = \ln(1 + q)``, i.e. the redshift ``z = q`` of the Hubble law, which holds for every measure at small redshifts.
While the measure ``q_\text{high}`` at ``x_\text{high}`` is below ``q``, the bracket moves to ``[x_\text{high}, x_\text{high} + \Delta x]``, with ``\Delta x = 2 (q - q_\text{high}) / q'_\text{high}``, twice the step to the root of the tangent of the measure at ``x_\text{high}``, which puts that root at the centre of the new bracket, but at least one ulp of ``x_\text{high}``, so that the search advances, and at most ``x_\text{high}``, so that ``x_\text{high}`` at most doubles (as it does for a slope 0).
For a measure linear in ``x``, such as the comoving distance of the Milne model, the last trial point is then at most ``4/3`` of the root in ``x``.
If the slope of the measure at ``x_\text{high}`` is negative while the measure is still below ``q``, the measure has passed its first maximum: the maximum is the root of the slope on ``[x_\text{low}, x_\text{high}]``, found by the bracketing method `A42()` of Roots.jl, and it either is below ``q`` beyond the tolerance for rounding described below, which then has no redshift on the branch, or becomes the upper end of the bracket.
A slope exactly 0, as that of ``\tau`` where ``a^2`` underflows at huge redshifts, is not taken as a maximum.
The root is then found by `A42()` on the bracket, each evaluation of the measure costing one integral.
The search assumes that the measure has at most one extremum between consecutive trial points, which holds for every measure except beyond the antipode of very strongly closed models, where the transverse comoving, angular-diameter and luminosity distances oscillate.
It stops with a `DomainError` when the next trial redshift would not be representable, e.g. for a lookback time above the age of the Universe.
In a model without matter and radiation, whose integrands over ``s = \sqrt{a}`` are singular at ``z = \infty`` (see [`Cosmos._χ`](@ref)), the integrals stop converging at very high redshifts: with `QuadGKJL()` in `Float64`, from ``z \approx 1.7 \times 10^{23}`` (``x = 53.5``) for ``\chi`` in the Milne model `CosmologicalModel(0.7, 0, 1, 0)` and for ``\tau`` in the de Sitter model `CosmologicalModel(0.7, 0, 0, 0)`, and from ``z \approx 1.5 \times 10^{21}`` (``x = 48.75``) for ``\chi`` in the de Sitter model; in `Float32`, from ``z \approx 2.4 \times 10^{12}`` (``x = 28.5``) for ``\chi`` in the Milne model (the first failures on a grid of step 0.25 in ``x``).
A trial point beyond them throws the `ErrorException` of [`Cosmos._integrate`](@ref): for a value whose redshift lies beyond them, for one whose redshift lies close enough below them that the last trial point lies beyond, and for a value without a redshift (e.g. ``d_A = d_H / 2`` in the Milne model, the limit of its angular-diameter distance).
On a grid of step 0.5 in ``x``, in `Float64`, the roots were found up to ``x = 41.5`` (``z \approx 10^{18}``) for ``\chi`` in that Milne model and ``\tau`` in that de Sitter model, and up to ``x = 48.5`` for ``\chi`` in that de Sitter model; in `Float32`, up to ``x = 27.5`` for ``\chi`` in that Milne model.

Where the measure flattens towards an asymptote, as the angular-diameter distance of the Milne model, which tends to ``d_H / 2``, the inversion is ill-conditioned: once the variation of the measure over the bracket is comparable with the errors of the integral and of the rounding, at least of order ``\varepsilon`` times the measure, the computed measure and slope are dominated by them, and the search may report a maximum that is an artefact of rounding, where the computed slope is negative (a `DomainError`), stop on an integral that does not converge (an `ErrorException`), or return a redshift with a large error.
For that measure, with `QuadGKJL()`, the relative errors of the round trip from a redshift were `1.5 × 10⁻⁶` at ``z = 10^5``, `1.4 × 10⁻⁴` (value in S.I. units) to `2.6 × 10⁻⁴` (value in Mpc) at ``z = 10^6`` and `0.16` at ``z = 10^7`` in `Float64`, and `2.3 × 10⁻³` at ``z = 100`` in `Float32`.

With the tables of the model, the root is found on the tables (see [`Cosmos._findRedshiftOnTables`](@ref)), on the increasing branch of the measure located when they were built (see [`Cosmos.BranchInversion`](@ref)), and `integrator` is not used.

With or without tables, a value above the end ``q_\text{max}`` of the branch by at most ``(4 + x_\text{max}) \varepsilon`` relative, with ``x_\text{max}`` the end of the branch in ``x`` and ``\varepsilon`` that of `T`, converts as ``q_\text{max}``: rounding can put a measure computed at the end of the branch that much above it, through the rounding of ``x`` at the knots, which the map ``1 + z = e^x`` of the branch amplifies to up to ``x \varepsilon`` relative (the conversions from redshifts use ``1 + z`` itself), and those of ``e^x``, of ``1 + z`` and of the conversion of units, a few ``\varepsilon``.
A larger value throws a `DomainError`.

# Input
- `tables` [`Maybe{TablesModel{T}}`]: the tables of the model, or `nothing`
- `key` [`Val`]: the measure
- `model` [`CosmologicalModel{T}`]: the cosmological model
- `value` [`Real` or `Quantity`]: the measure, in S.I. units if it is a number
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl, used without tables

# Output
- `T`: the redshift

# Exceptions
- `DomainError` if the measure, converted to `T`, is negative, `NaN` or infinite
- `DomainError` if the measure is above the maximum of its increasing branch, or, with tables, above its value at the end of the tables, beyond the tolerance for rounding described above
- `DomainError` without tables if the measure stays below the value up to the largest trial redshift that can be represented
- the exceptions of [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref) without tables
"""
function _convertMeasureToRedshift(::Nothing, key::Val, model, value::MaybeUnit{AbstractQuantity}, integrator::AbstractIntegralAlgorithm)
	T = eltype(model)
	q = T(_toDimensionless(key, model, value))
	isfinite(q) && q ≥ 0 || _throwInvalidMeasure(model, value)
	iszero(q) && return zero(q)
	# every measure is z + O(z²), so that z = q in T below floatmin(T), where the integrals of the subnormal limits are 0
	q < floatmin(q) && return q

	Ωk = model.Ωk
	measureAt(x) = _mapMeasure(key, Ωk, _computeIntegral(key, model, expm1(x), zero(x), integrator), exp(x), one(x))
	measureAndSlopeAt(x) = _mapMeasureAndSlope(key, Ωk, _computeIntegral(key, model, expm1(x), zero(x), integrator), _computeIntegralSlope(key, model, exp(-x)), exp(x))
	xLow, xHigh = zero(q), log1p(q)
	qHigh, slopeHigh = measureAndSlopeAt(xHigh)
	while qHigh < q
		if slopeHigh < 0
			# the measure passed its first maximum within [xLow, xHigh]
			xMax = find_zero(x -> last(measureAndSlopeAt(x)), (xLow, xHigh), A42())
			qMax = measureAt(xMax)
			# rounding can put a measure computed at the maximum slightly above qMax (see the docstring)
			qMax * (1 + (4 + xMax) * eps(T)) < q && _throwAboveMaximum(key, model, value, qMax, expm1(xMax))
			q ≥ qMax && return expm1(xMax)
			xHigh = xMax
			break
		end
		# twice the step to the root of the tangent at xHigh, at least one ulp of xHigh and at most xHigh
		xNext = xHigh + clamp(2(q - qHigh) / slopeHigh, eps(xHigh), xHigh)
		isfinite(expm1(xNext)) || _throwBelowMeasure(key, model, value, qHigh, expm1(xHigh))
		xLow, xHigh = xHigh, xNext
		qHigh, slopeHigh = measureAndSlopeAt(xHigh)
	end
	return expm1(find_zero(x -> measureAt(x) - q, (xLow, xHigh), A42()))
end

function _convertMeasureToRedshift(tables::TablesModel, key::Val, model, value::MaybeUnit{AbstractQuantity}, ::AbstractIntegralAlgorithm)
	T = eltype(model)
	q = T(_toDimensionless(key, model, value))
	branch = _getBranch(tables, key)
	# rounding can put a measure computed at the end of the branch slightly above qMax (see the docstring)
	zero(q) ≤ q ≤ branch.qMax * (1 + (4 + branch.xMax) * eps(T)) || _throwOutsideBranch(tables, key, model, value)
	zero(q) < q < floatmin(q) && return q
	return expm1(_findRedshiftOnTables(key, model.Ωk, _getTable(tables, key), tables.onePlusZ, tables.kZero, branch, min(q, branch.qMax)))
end


@inline _toDimensionless(key::Val, model, value::Real) = value / ustrip(first(_getUnits(key)), _getScale(key, model))
@inline _toDimensionless(key::Val, model, value::AbstractQuantity) = uconvert(NoUnits, value / _getScale(key, model))


@doc """
	_throwInvalidMeasure(model, value)
	_throwAboveMaximum(key, model, value, qMax, zMax)
	_throwBelowMeasure(key, model, value, qEnd, zEnd)
	_throwOutsideBranch(tables, key, model, value)

Throw the `DomainError` of a measure `value` without a redshift on the branch of the inversion (see [`Cosmos._convertMeasureToRedshift`](@ref)), with the dimensionless measures `qMax` and `qEnd`, shown in the message in the unit system of `value`: negative, `NaN` or infinite; above the maximum `qMax` of the measure at the redshift `zMax`; above every value of the measure up to the last trial redshift `zEnd` of the inversion with the integrals, where the measure is `qEnd`; or, with the tables `tables`, one of the first two or above the measure at the end of the tables.
"""
@noinline _throwInvalidMeasure(model, value::MaybeUnit{AbstractQuantity}) = begin
	throw(DomainError(value, "The measure $(value) has no redshift: it must be finite and non-negative in the element type $(eltype(model)) of the model, since negative values belong to sources at negative redshifts, which the conversions to redshift do not cover, and NaN and Inf to none."))
	return nothing
end


@noinline _throwAboveMaximum(key::Val, model, value::MaybeUnit{AbstractQuantity}, qMax::Real, zMax::Real) = begin
	measureMax = eltype(model)(toUnitSystem(getUnitSystem(value), qMax * _getScale(key, model), _getUnits(key)...))
	throw(DomainError(value, "The measure $(value) has no redshift up to the first maximum of the measure, $(measureMax) at z = $(zMax), the end of the branch on which the inversion returns redshifts; values below the maximum also have a solution beyond it, which the inversion does not return."))
	return nothing
end


@noinline _throwBelowMeasure(key::Val, model, value::MaybeUnit{AbstractQuantity}, qEnd::Real, zEnd::Real) = begin
	measureEnd = eltype(model)(toUnitSystem(getUnitSystem(value), qEnd * _getScale(key, model), _getUnits(key)...))
	throw(DomainError(value, "The measure $(value) has no redshift within the floating-point range: the measure stays below it up to z = $(zEnd), where it is $(measureEnd), and the next trial redshift of the inversion would not be representable."))
	return nothing
end


@noinline _throwOutsideBranch(tables::TablesModel, key::Val, model, value::MaybeUnit{AbstractQuantity}) = begin
	q = _toDimensionless(key, model, value)
	isfinite(q) && q ≥ 0 || _throwInvalidMeasure(model, value)
	branch = _getBranch(tables, key)
	branch.kEnd < length(_getTable(tables, key).knots) && _throwAboveMaximum(key, model, value, branch.qMax, expm1(branch.xMax))
	measureEnd = eltype(model)(toUnitSystem(getUnitSystem(value), branch.qMax * _getScale(key, model), _getUnits(key)...))
	throw(DomainError(value, "The measure $(value) has no redshift on the tables of the model, which end at z = $(tables.zMax), where the measure is $(measureEnd). A model with a larger tabulationRange, or built without tabulateData, may convert it."))
	return nothing
end


@doc raw"""
	_findRedshiftOnTables(key, Ωk, table, onePlusZ, kZero, branch, q)

Root ``x = \ln(1 + z)`` of the tabulated dimensionless measure `key` equal to `q`, with ``0 \le q \le q_\text{max}`` on the branch `branch`, which starts at the knot ``x = 0`` of index `kZero`.
A binary search over the knots of the branch (see [`Cosmos._firstTrue`](@ref)), with the measure evaluated at the knots from the values and slopes of the table and ``1 + z`` at the knots `onePlusZ`, finds the interval; the root on the cubic of that interval, mapped to the measure, is found by the bracketing method `A42()` of Roots.jl.
The interval that contains the maximum of a measure ends at the maximum, so that every value up to it has a redshift.

# Output
- `T`: the root ``x \ge 0``
"""
function _findRedshiftOnTables(key::Val, Ωk::T, table::InterpolationHermite{T}, onePlusZ::Vector{T}, kZero::Int, branch::BranchInversion{T}, q::T) where {T}
	(; knots, values, slopes) = table
	(; kEnd, xMax) = branch
	measureAtKnot(k) = first(_mapMeasureAndSlope(key, Ωk, values[k], slopes[k], onePlusZ[k]))
	k = _firstTrue(k -> measureAtKnot(k) ≥ q, kZero : kEnd)
	k ≤ kEnd && measureAtKnot(k) == q && return knots[k]

	j, xHigh = k ≤ kEnd ? (k - 1, knots[k]) : (kEnd, xMax)
	measureAt(x) = first(_mapMeasureAndSlope(key, Ωk, _hermiteAndSlopeAt(table, j, x)..., exp(x)))
	return find_zero(x -> measureAt(x) - q, (knots[j], xHigh), A42())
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


# ----------------------------------------------------------------------------------------------- #
