# ----------------------------------------------------------------------------------------------- #
#
@doc """
	UnitInterpolation{I, U, T}

Callable struct pairing a monotonic interpolation object with a Unitful unit for input normalisation.
Calling with a bare `Real` forwards the value directly to the interpolation (must already be expressed in `unit`).
Calling with a `Unitful.Quantity` first converts to `unit`, strips, then forwards.
Inputs outside the tabulated range `[lower, upper]` throw a `DomainError` instead of extrapolating.

# Fields
- `interp` [`I`]: the underlying monotonic interpolation object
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

UnitInterpolation(xs::Vector{T}, ys::Vector{T}, unit) where {T <: Real} = begin
	p = sortperm(xs)
	return UnitInterpolation(interpolate(xs[p], ys[p], SteffenMonotonicInterpolation()), unit, xs[p[1]], xs[p[end]])
end

@inline (w::UnitInterpolation)(x::Real) = begin
	w.lower ≤ x ≤ w.upper || throwOutOfRange(w, x)
	return w.interp(x)
end

@inline (w::UnitInterpolation)(x::Unitful.Quantity) = w(ustrip(uconvert(w.unit, x)))

@noinline throwOutOfRange(w::UnitInterpolation, x::Real) = begin
	throw(DomainError(x, "Value outside the tabulated range [$(w.lower), $(w.upper)] $(w.unit). Either no redshift corresponds to it (e.g. angular-diameter distances above their maximum), or the redshift samples (keyword `z` of `CosmologicalModel`) do not cover it."))
	return nothing
end


# ----------------------------------------------------------------------------------------------- #
