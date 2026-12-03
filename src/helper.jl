# ----------------------------------------------------------------------------------------------- #
#
@doc """
	UnitInterpolation{I, U, T}

Callable struct pairing a monotonic interpolation object with a Unitful unit for input normalisation.
Calling with a bare `Real` forwards the value directly to the interpolation (must already be expressed in `unit`).
Calling with a `Unitful.Quantity` first converts to `unit`, strips, then forwards.
Inputs outside the tabulated range `[lower, upper]` throw a `DomainError` instead of extrapolating.

# Members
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

@noinline function throwOutOfRange(w::UnitInterpolation, x::Real)
	throw(DomainError(x, "Value outside the tabulated range [$(w.lower), $(w.upper)] $(w.unit). Either no redshift corresponds to it (e.g. angular-diameter distances above their maximum), or the redshift samples (keyword `z` of `CosmologicalModel`) do not cover it."))
	return nothing
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	RedshiftConversion{T, C, F}

Callable struct encoding one redshift-to-observable conversion.
Storing the specific Cosmology.jl function as the concrete type parameter `F` avoids heap-allocated closures and enables full inlining.

# Members
- `cosmo` [`C`]: the underlying `AbstractCosmology` object
- `f` [`F`]: a top-level function `(cosmo, z2, z1) -> observable`
"""
struct RedshiftConversion{T <: Real, C <: AbstractCosmology, F}
	cosmo::C
	f::F
end

RedshiftConversion{T}(cosmo::C, f::F) where {T <: Real, C <: AbstractCosmology, F} = RedshiftConversion{T, C, F}(cosmo, f)


@inline (w::RedshiftConversion{T, C, F})(z2::Real, z1::Real) where {T, C, F} = T(w.f(w.cosmo, z2, z1))


# The two-redshift functions of Cosmology.jl take `(cosmo, z₁, z₂)`, with `z₁` the observer and `z₂` the source.
# The wrappers below forward `(z2, z1)` in that same order, except where a difference of one-redshift quantities is taken.
@inline _redshiftToComovingDistance(cosmo, z2::Real, z1::Real) = Cosmology.comoving_radial_dist(cosmo, z2, z1)
@inline _redshiftToLuminosityDistance(cosmo, z2::Real, z1::Real) = Cosmology.luminosity_dist(cosmo, z2) - Cosmology.luminosity_dist(cosmo, z1)
@inline _redshiftToTransverseComovingDistance(cosmo, z2::Real, z1::Real) = Cosmology.transverse_comoving_dist(cosmo, z2, z1)
@inline _redshiftToAngularDiameterDistance(cosmo, z2::Real, z1::Real) = Cosmology.angular_diameter_dist(cosmo, z2, z1)
@inline _redshiftToLookbackTime(cosmo, z2::Real, z1::Real) = Cosmology.lookback_time(cosmo, z2) - Cosmology.lookback_time(cosmo, z1)
@inline _redshiftToConformalTime(cosmo, z2::Real, z1::Real) = Cosmology.comoving_radial_dist(cosmo, z2, z1) / SpeedOfLightInVacuum |> u"yr"
@inline _redshiftToLightTravelDistance(cosmo, z2::Real, z1::Real) = (Cosmology.lookback_time(cosmo, z2) - Cosmology.lookback_time(cosmo, z1)) * SpeedOfLightInVacuum |> u"Mpc"


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	ConversionsFromRedshift{T, C}

Concrete container for the redshift-to-observable conversions of a `CosmologicalModel`.
Each field is a `RedshiftConversion` called as `(z2, z1) -> observable`.

# Members
- `comoving`, `lightTravel`, `luminosity`, `transverseComoving`, `angularDiameter` [`RedshiftConversion`]: distance conversions
- `lookback`, `conformal` [`RedshiftConversion`]: time conversions
"""
struct ConversionsFromRedshift{T <: Real, C <: AbstractCosmology}
	comoving::RedshiftConversion{T, C, typeof(_redshiftToComovingDistance)}
	lightTravel::RedshiftConversion{T, C, typeof(_redshiftToLightTravelDistance)}
	luminosity::RedshiftConversion{T, C, typeof(_redshiftToLuminosityDistance)}
	transverseComoving::RedshiftConversion{T, C, typeof(_redshiftToTransverseComovingDistance)}
	angularDiameter::RedshiftConversion{T, C, typeof(_redshiftToAngularDiameterDistance)}
	lookback::RedshiftConversion{T, C, typeof(_redshiftToLookbackTime)}
	conformal::RedshiftConversion{T, C, typeof(_redshiftToConformalTime)}
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	ConversionsToRedshift{I, T}

Concrete container for the observable-to-redshift interpolations of a `CosmologicalModel`.
Distances are tabulated in metres and times in seconds.

# Members
- `comoving`, `lightTravel`, `luminosity`, `transverseComoving`, `angularDiameter` [`UnitInterpolation`]: distance-to-redshift interpolations
- `lookback`, `conformal` [`UnitInterpolation`]: time-to-redshift interpolations
"""
struct ConversionsToRedshift{I, T <: Real}
	comoving::UnitInterpolation{I, typeof(u"m"), T}
	lightTravel::UnitInterpolation{I, typeof(u"m"), T}
	luminosity::UnitInterpolation{I, typeof(u"m"), T}
	transverseComoving::UnitInterpolation{I, typeof(u"m"), T}
	angularDiameter::UnitInterpolation{I, typeof(u"m"), T}
	lookback::UnitInterpolation{I, typeof(u"s"), T}
	conformal::UnitInterpolation{I, typeof(u"s"), T}
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	prepareRedshiftSamples(T)

Default redshift samples used to tabulate the observable-to-redshift interpolations.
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
function conversionsFromRedshift(cosmo::C, ::Type{T}) where {C <: AbstractCosmology, T <: Real}
	return ConversionsFromRedshift{T, C}(
		RedshiftConversion{T}(cosmo, _redshiftToComovingDistance),
		RedshiftConversion{T}(cosmo, _redshiftToLightTravelDistance),
		RedshiftConversion{T}(cosmo, _redshiftToLuminosityDistance),
		RedshiftConversion{T}(cosmo, _redshiftToTransverseComovingDistance),
		RedshiftConversion{T}(cosmo, _redshiftToAngularDiameterDistance),
		RedshiftConversion{T}(cosmo, _redshiftToLookbackTime),
		RedshiftConversion{T}(cosmo, _redshiftToConformalTime),
	)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	transverseFromComoving(cosmo, dC)

Transverse comoving distance from the line-of-sight comoving distance, following the same definitions as `Cosmology.comoving_transverse_dist`:
```math
d_M = \begin{cases}
	d_C & \Omega_k = 0 \\
	d_H \sinh(\sqrt{\Omega_k} d_C / d_H) / \sqrt{\Omega_k} & \Omega_k > 0 \\
	d_H \sin(\sqrt{|\Omega_k|} d_C / d_H) / \sqrt{|\Omega_k|} & \Omega_k < 0
\end{cases}
```
where ``d_H`` is the present-day Hubble distance.

# Input
- `cosmo` [`AbstractCosmology`]: the underlying `Cosmology.jl` object
- `dC` [`Length`]: the comoving distance

# Output
- `Length`: the transverse comoving distance
"""
@inline transverseFromComoving(::Cosmology.AbstractFlatCosmology, dC) = dC

function transverseFromComoving(cosmo::Cosmology.AbstractOpenCosmology, dC)
	dH = Cosmology.hubble_dist0(cosmo)
	sqrtΩk = sqrt(cosmo.Ω_k)
	return dH * sinh(sqrtΩk * dC / dH) / sqrtΩk
end

function transverseFromComoving(cosmo::Cosmology.AbstractClosedCosmology, dC)
	dH = Cosmology.hubble_dist0(cosmo)
	sqrtΩk = sqrt(abs(cosmo.Ω_k))
	return dH * sin(sqrtΩk * dC / dH) / sqrtΩk
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	conversionsToRedshift(cosmo, z, T)

Tabulate the observable-to-redshift interpolations of a cosmology.
Only two integrals are computed per sample: the comoving distance (accumulated between consecutive samples) and the lookback time; the other observables are derived from them.
The input vector `z` is not mutated.

The angular-diameter distance is not monotonic in redshift (it has a maximum at z ≈ 1.6 for Planck-like cosmologies).
Its inverse is therefore tabulated only up to that maximum, i.e. it returns the lower of the two possible redshifts.

# Input
- `cosmo` [`AbstractCosmology`]: the underlying `Cosmology.jl` object
- `z` [`AbstractVector`]: redshift samples (values ≤ -1 are discarded)
- `T` [`Type{<: Real}`]: element type of the tables

# Output
- `ConversionsToRedshift`
"""
function conversionsToRedshift(cosmo::AbstractCosmology, z::AbstractVector, ::Type{T}) where {T <: Real}
	zSamples = sort!(filter(>(T(-1)), convert(Vector{T}, z)))

	n = length(zSamples)
	dC = Vector{T}(undef, n)
	dL = Vector{T}(undef, n)
	dP = Vector{T}(undef, n)
	dT = Vector{T}(undef, n)
	dA = Vector{T}(undef, n)
	tC = Vector{T}(undef, n)
	tL = Vector{T}(undef, n)

	# the comoving distance is accumulated over consecutive samples (short integrals are much cheaper)
	dC0 = Cosmology.comoving_radial_dist(cosmo, zSamples[1])
	for i ∈ eachindex(zSamples)
		zi = zSamples[i]
		if i > 1
			dC0 += Cosmology.comoving_radial_dist(cosmo, zSamples[i - 1], zi)
		end
		tL0 = Cosmology.lookback_time(cosmo, zi)
		dT0 = transverseFromComoving(cosmo, dC0)
		dC[i] = ustrip(u"m", dC0)
		dT[i] = ustrip(u"m", dT0)
		dL[i] = ustrip(u"m", dT0 * (1 + zi))
		dA[i] = ustrip(u"m", dT0 / (1 + zi))
		dP[i] = ustrip(u"m", tL0 * SpeedOfLightInVacuum)
		tL[i] = ustrip(u"s", tL0)
		tC[i] = ustrip(u"s", dC0 / SpeedOfLightInVacuum)
	end

	iPeak = argmax(dA)

	return ConversionsToRedshift(
		UnitInterpolation(dC, zSamples, u"m"),
		UnitInterpolation(dP, zSamples, u"m"),
		UnitInterpolation(dL, zSamples, u"m"),
		UnitInterpolation(dT, zSamples, u"m"),
		UnitInterpolation(dA[1 : iPeak], zSamples[1 : iPeak], u"m"),
		UnitInterpolation(tL, zSamples, u"s"),
		UnitInterpolation(tC, zSamples, u"s"),
	)
end


# ----------------------------------------------------------------------------------------------- #
#
