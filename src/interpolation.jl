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
The object is callable; it does not check that `x` lies within the knots (it extrapolates the first or last cubic), which [`Cosmos._tabulatedAt`](@ref) does for the tables of the models.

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


@doc raw"""
	_hermiteAndSlopeAt(f, k, x)

Value and slope ``\text{d} y / \text{d} x`` at `x` of the cubic of the interpolation `f` on the interval ``[x_k, x_{k + 1}]`` (see [`Cosmos.InterpolationHermite`](@ref)), with ``t = (x - x_k) / h`` and ``u = 1 - t``:
```math
	\frac{\text{d} y}{\text{d} x} = \frac{6 t u (y_{k + 1} - y_k)}{h} + u (1 - 3 t) s_k + t (3 t - 2) s_{k + 1} .
```
At the knots, the value and the slope are exactly ``y_k`` and ``s_k``.
"""
@inline _hermiteAndSlopeAt(f::InterpolationHermite, k::Integer, x::Real) = begin
	(; knots, values, slopes) = f
	h = knots[k + 1] - knots[k]
	t = (x - knots[k]) / h
	u = 1 - t
	y = u ^ 2 * ((1 + 2t) * values[k] + t * h * slopes[k]) + t ^ 2 * ((3 - 2t) * values[k + 1] - u * h * slopes[k + 1])
	y′ = 6t * u * (values[k + 1] - values[k]) / h + u * (1 - 3t) * slopes[k] + t * (3t - 2) * slopes[k + 1]
	return y, y′
end


###################################################################################################
#                                     construction of tables                                      #
###################################################################################################


@doc """
	_strictlyIncreasing(knots, values, slopes)

Copies of `knots`, `values` and `slopes` without the samples whose knot is not larger than the previous kept knot.
For knots computed from a monotonic function, this happens only when consecutive values coincide in the floating-point precision of the table (e.g. knots close to each other rounded to `Float32`); the first sample of each such group is kept.
"""
function _strictlyIncreasing(knots::AbstractVector, values::AbstractVector, slopes::AbstractVector)
	keep = [firstindex(knots)]
	for k ∈ firstindex(knots) + 1 : lastindex(knots)
		knots[k] > knots[last(keep)] && push!(keep, k)
	end
	return knots[keep], values[keep], slopes[keep]
end


# ----------------------------------------------------------------------------------------------- #
