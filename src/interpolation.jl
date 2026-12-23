# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	InterpolationHermite{T}

Piecewise cubic Hermite interpolation of the samples ``(x_k, y_k)`` with slopes ``s_k = \text{d} y / \text{d} x``.
On ``[x_k, x_{k + 1}]``, with ``h = x_{k + 1} - x_k``, ``t = (x - x_k) / h`` and ``u = 1 - t``,
```math
	y(x) = u^2 \left[ (1 + 2 t) y_k + t h s_k \right] + t^2 \left[ (3 - 2 t) y_{k + 1} - u h s_{k + 1} \right] .
```
The interpolation passes through the samples with the given slopes, and reproduces cubic polynomials exactly.
If the slopes are the exact derivatives of a function with a continuous fourth derivative, the error on an interval is at most ``h^4 \max |y^{(4)}| / 384``.
The object is callable; it does not check that `x` lies within the knots (it extrapolates the first or last cubic), which [`Cosmos.UnitInterpolation`](@ref) does.

# Fields
- `knots` [`Vector{T}`]: the abscissae ``x_k``, strictly increasing
- `values` [`Vector{T}`]: the ordinates ``y_k``
- `slopes` [`Vector{T}`]: the slopes ``s_k``

# Exceptions
- `ArgumentError` if there are fewer than two knots or the knots are not strictly increasing
- `DimensionMismatch` if `knots`, `values` and `slopes` differ in length
"""
struct InterpolationHermite{T <: Real}
	knots::Vector{T}
	values::Vector{T}
	slopes::Vector{T}

	InterpolationHermite(knots::Vector{T}, values::Vector{T}, slopes::Vector{T}) where {T <: Real} = begin
		n = length(knots)
		if n < 2
			throw(ArgumentError("An interpolation needs at least two knots, but $(n) were given."))
		end
		if length(values) ≠ n || length(slopes) ≠ n
			throw(DimensionMismatch("There are $(n) knots, $(length(values)) values and $(length(slopes)) slopes, but they must be equally many."))
		end

		i = findfirst(k -> ! (knots[k] < knots[k + 1]), 1 : n - 1)
		if ! isnothing(i)
			throw(ArgumentError("The knots of an interpolation must be strictly increasing, but knots $(i) and $(i + 1) are $(knots[i]) and $(knots[i + 1])."))
		end

		return new{T}(knots, values, slopes)
	end
end

@inline (f::InterpolationHermite)(x::Real) = begin
	(; knots, values, slopes) = f
	k = clamp(searchsortedlast(knots, x), firstindex(knots), lastindex(knots) - 1)
	h = knots[k + 1] - knots[k]
	t = (x - knots[k]) / h
	u = 1 - t
	return u ^ 2 * ((1 + 2t) * values[k] + t * h * slopes[k]) + t ^ 2 * ((3 - 2t) * values[k + 1] - u * h * slopes[k + 1])
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	UnitInterpolation{I, U, T}

Callable struct pairing an interpolation object with a Unitful unit for input normalisation.
Calling with a bare `Real` forwards the value directly to the interpolation (must already be expressed in `unit`).
Calling with a `Unitful.Quantity` first converts to `unit`, strips, then forwards.
Inputs outside the tabulated range `[lower, upper]` throw a `DomainError` instead of extrapolating.

# Fields
- `interp` [`I`]: the underlying interpolation object
- `unit` [`U`]: Unitful unit used to normalise `Quantity` inputs (e.g. `u"m"`, `u"s"`)
- `lower` [`T`]: smallest tabulated input value (in `unit`)
- `upper` [`T`]: largest tabulated input value (in `unit`)
"""
struct UnitInterpolation{I, U, T <: Real}
	interp::I
	unit::U
	lower::T
	upper::T
end

UnitInterpolation(interp::InterpolationHermite, unit) = UnitInterpolation(interp, unit, first(interp.knots), last(interp.knots))

@inline (w::UnitInterpolation)(x::Real) = begin
	w.lower ≤ x ≤ w.upper || throwOutOfRange(w, x)
	return w.interp(x)
end

@inline (w::UnitInterpolation)(x::Unitful.Quantity) = w(_toTableUnits(w, x))

@noinline throwOutOfRange(w::UnitInterpolation, x::Real) = begin
	throw(DomainError(x, "Value outside the tabulated range [$(w.lower), $(w.upper)] $(w.unit). Either no redshift corresponds to it (e.g. angular-diameter distances above their maximum), or the redshift samples (keyword `z` of `CosmologicalModel`) do not cover it."))
	return nothing
end


@doc """
	_toTableUnits(w, x)

Value of `x` in the unit of the table `w`, stripped: `x` itself if it is a plain number, which is assumed to be in that unit.
"""
@inline _toTableUnits(::UnitInterpolation, x::Real) = x
@inline _toTableUnits(w::UnitInterpolation, x::Unitful.Quantity) = ustrip(uconvert(w.unit, x))


###################################################################################################
#                                     construction of tables                                      #
###################################################################################################


@doc """
	_strictlyIncreasing(knots, values, slopes)

Copies of `knots`, `values` and `slopes` without the samples whose knot is not larger than the previous kept knot.
For knots computed from a monotonic function, this happens only when consecutive values coincide in the floating-point precision of the table (e.g. lookback times near the age of the Universe in `Float32`); the first sample of each such group is kept.
"""
function _strictlyIncreasing(knots::AbstractVector, values::AbstractVector, slopes::AbstractVector)
	keep = [firstindex(knots)]
	for k ∈ firstindex(knots) + 1 : lastindex(knots)
		knots[k] > knots[last(keep)] && push!(keep, k)
	end
	return knots[keep], values[keep], slopes[keep]
end


@doc """
	_monotoneSlopes(knots, values, slopes)

Slopes for a monotonic (non-decreasing) cubic Hermite interpolation of non-decreasing `values`, as close as possible to the given `slopes`.
First, every slope that is not finite or is negative is replaced by the slope of Steffen's method (see [`Cosmos._slopeSteffen`](@ref)).
Then, on each interval with secant `Δ`, the slopes `s₁` and `s₂` at its ends are scaled by `3 / √(α² + β²)` if `α² + β² > 9`, with `α = s₁ / Δ` and `β = s₂ / Δ`; both slopes are set to zero if `Δ = 0`.
The condition `α, β ≥ 0` and `α² + β² ≤ 9` is sufficient for the cubic to be monotonic on the interval (Fritsch and Carlson), and scaling a slope down keeps the intervals already treated monotonic.
Exact slopes of a smoothly varying function sampled finely enough are left unchanged.

# Input
- `knots` [`AbstractVector`]: strictly increasing abscissae
- `values` [`AbstractVector`]: non-decreasing ordinates
- `slopes` [`AbstractVector`]: the slopes to be limited (not mutated)

# Output
- `Vector`: the limited slopes

# Exceptions
- `ArgumentError` if `values` decrease somewhere

# Reference
	"Monotone Piecewise Cubic Interpolation"
	F. N. Fritsch and R. E. Carlson
	SIAM Journal on Numerical Analysis 17 (1980) 238.
	https://doi.org/10.1137/0717021
"""
function _monotoneSlopes(knots::AbstractVector, values::AbstractVector, slopes::AbstractVector)
	n = length(knots)
	Δ = [(values[k + 1] - values[k]) / (knots[k + 1] - knots[k]) for k ∈ 1 : n - 1]
	i = findfirst(δ -> ! (δ ≥ 0), Δ)
	if ! isnothing(i)
		throw(ArgumentError("Monotonic slopes need non-decreasing values, but values $(i) and $(i + 1) are $(values[i]) and $(values[i + 1])."))
	end

	s = collect(slopes)
	for k ∈ 1 : n
		if ! isfinite(s[k]) || s[k] < 0
			s[k] = _slopeSteffen(knots, Δ, k)
		end
	end

	for k ∈ 1 : n - 1
		if iszero(Δ[k])
			s[k] = zero(eltype(s))
			s[k + 1] = zero(eltype(s))
			continue
		end
		α = s[k] / Δ[k]
		β = s[k + 1] / Δ[k]
		r = hypot(α, β)
		if r > 3
			s[k] = 3 * α / r * Δ[k]
			s[k + 1] = 3 * β / r * Δ[k]
		end
	end

	return s
end


@doc """
	_slopeSteffen(knots, Δ, k)

Slope at the knot `k` of Steffen's monotonic interpolation, from the secants `Δ` of the intervals: the secant of the adjacent interval at the first and last knots, and otherwise
```math
	(sign(Δₖ₋₁) + sign(Δₖ)) min(|Δₖ₋₁|, |Δₖ|, |p| / 2)
```
where `p` is the slope at the knot of the parabola through the knot and its two neighbours.
It serves [`Cosmos._monotoneSlopes`](@ref).

# Reference
	"A Simple Method for Monotonic Interpolation in One Dimension"
	M. Steffen
	Astronomy and Astrophysics 239 (1990) 443.
	https://adsabs.harvard.edu/abs/1990A%26A...239..443S
"""
function _slopeSteffen(knots::AbstractVector, Δ::AbstractVector, k::Integer)
	k == 1 && return Δ[1]
	k == length(knots) && return Δ[end]
	hLeft = knots[k] - knots[k - 1]
	hRight = knots[k + 1] - knots[k]
	p = (hRight * Δ[k - 1] + hLeft * Δ[k]) / (hLeft + hRight)
	return (sign(Δ[k - 1]) + sign(Δ[k])) * min(abs(Δ[k - 1]), abs(Δ[k]), abs(p) / 2)
end


# ----------------------------------------------------------------------------------------------- #
