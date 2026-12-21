###################################################################################################
#                     forward conversions: from redshift to distance and time                     #
###################################################################################################


const _inputForwardConversion = """
It is computed with `Cosmology.jl` at each call (no tabulation), and called by the constructors of the measure types (see [`Cosmos.AbstractDistanceMeasure`](@ref) and [`Cosmos.AbstractTimeMeasure`](@ref)), which convert the result to the element type of the model.
The source is at redshift `z` and the observer at `z0`, and the result is positive for `z > z0`.
The two-redshift functions of `Cosmology.jl` take the redshifts in the opposite order, `(cosmo, z₁, z₂)` with `z₁` the observer and `z₂` the source, so they are called with `(cosmo, z0, z)`.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys`
- `cosmo` [`AbstractCosmology`]: the underlying `Cosmology.jl` object
- `z` [`Real`]: the redshift of the source
- `z0` [`Real`]: the redshift of the observer
"""


@doc """
	_redshiftToComovingDistance(U, cosmo, z, z0)

Line-of-sight comoving distance, `Cosmology.comoving_radial_dist(cosmo, z0, z)`.
$(_inputForwardConversion)
# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
@inline _redshiftToComovingDistance(U::AbstractUnitSystem, cosmo, z::Real, z0::Real) = _toUnitSystem(U, Cosmology.comoving_radial_dist(cosmo, z0, z), u"m", u"Mpc")


@doc """
	_redshiftToLightTravelDistance(U, cosmo, z, z0)

Light-travel distance, the speed of light times the time light takes from the source to the observer (see [`Cosmos._lookbackTimeBetween`](@ref)).
$(_inputForwardConversion)
# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
@inline _redshiftToLightTravelDistance(U::AbstractUnitSystem, cosmo, z::Real, z0::Real) = _toUnitSystem(U, _lookbackTimeBetween(cosmo, z, z0) * UnitSys.c_0, u"m", u"Mpc")


@doc """
	_redshiftToLuminosityDistance(U, cosmo, z, z0)

Luminosity distance of a source at `z` for an observer at `z0`:

	d_L = (1 + z) d_M / (1 + z0)²

where `d_M = Cosmology.comoving_transverse_dist(cosmo, z0, z)` is the transverse comoving distance.
It follows from the reciprocity relation `d_L = (1 + z_rel)² d_A`, with the redshift of the source relative to the observer, `1 + z_rel = (1 + z) / (1 + z0)`, and the angular-diameter distance `d_A = d_M / (1 + z)` (see [`Cosmos._redshiftToAngularDiameterDistance`](@ref)).
For `z0 = 0` it is `Cosmology.luminosity_dist(cosmo, z)`.
$(_inputForwardConversion)
# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
@inline _redshiftToLuminosityDistance(U::AbstractUnitSystem, cosmo, z::Real, z0::Real) = _toUnitSystem(U, Cosmology.comoving_transverse_dist(cosmo, z0, z) * (1 + z) / (1 + z0) ^ 2, u"m", u"Mpc")


@doc """
	_redshiftToTransverseComovingDistance(U, cosmo, z, z0)

Transverse comoving distance, `Cosmology.comoving_transverse_dist(cosmo, z0, z)`.
$(_inputForwardConversion)
# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
@inline _redshiftToTransverseComovingDistance(U::AbstractUnitSystem, cosmo, z::Real, z0::Real) = _toUnitSystem(U, Cosmology.comoving_transverse_dist(cosmo, z0, z), u"m", u"Mpc")


@doc """
	_redshiftToAngularDiameterDistance(U, cosmo, z, z0)

Angular-diameter distance, `Cosmology.angular_diameter_dist(cosmo, z0, z)`, the transverse comoving distance divided by `1 + z`.
$(_inputForwardConversion)
# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
@inline _redshiftToAngularDiameterDistance(U::AbstractUnitSystem, cosmo, z::Real, z0::Real) = _toUnitSystem(U, Cosmology.angular_diameter_dist(cosmo, z0, z), u"m", u"Mpc")


@doc """
	_redshiftToLookbackTime(U, cosmo, z, z0)

Time light takes from the source to the observer (see [`Cosmos._lookbackTimeBetween`](@ref)).
$(_inputForwardConversion)
# Output
- `Real`: the time in s, for `ɄnitSys`
- `Time`: the time in Gyr, for `UnitSys`
"""
@inline _redshiftToLookbackTime(U::AbstractUnitSystem, cosmo, z::Real, z0::Real) = _toUnitSystem(U, _lookbackTimeBetween(cosmo, z, z0), u"s", u"Gyr")


@doc """
	_lookbackTimeBetween(cosmo, z, z0)

Time light takes from a source at redshift `z` to an observer at `z0`, the difference of lookback times `Cosmology.lookback_time(cosmo, z) - Cosmology.lookback_time(cosmo, z0)`.
The lookback time at `z0 = 0` is zero and is not computed, which halves the cost of the most common call.
It serves [`Cosmos._redshiftToLookbackTime`](@ref) and [`Cosmos._redshiftToLightTravelDistance`](@ref).

# Output
- `Time`: the time, in Gyr
"""
@inline _lookbackTimeBetween(cosmo, z::Real, z0::Real) = iszero(z0) ? Cosmology.lookback_time(cosmo, z) : Cosmology.lookback_time(cosmo, z) - Cosmology.lookback_time(cosmo, z0)


@doc """
	_redshiftToConformalTime(U, cosmo, z, z0)

Conformal time, the comoving distance `Cosmology.comoving_radial_dist(cosmo, z0, z)` divided by the speed of light.
$(_inputForwardConversion)
# Output
- `Real`: the time in s, for `ɄnitSys`
- `Time`: the time in yr, for `UnitSys`
"""
@inline _redshiftToConformalTime(U::AbstractUnitSystem, cosmo, z::Real, z0::Real) = _toUnitSystem(U, Cosmology.comoving_radial_dist(cosmo, z0, z) / UnitSys.c_0, u"s", u"yr")


###################################################################################################
#                     inverse conversions: from distance and time to redshift                     #
###################################################################################################


@doc """
	ConversionsToRedshift{I, T}

Concrete container for the observable-to-redshift interpolations of a `CosmologicalModel`.
Distances are tabulated in metres and times in seconds.

# Fields
- `comoving`, `lightTravel`, `luminosity`, `transverseComoving`, `angularDiameter` [`UnitInterpolation`]: distance-to-redshift interpolations
- `lookback`, `conformal` [`UnitInterpolation`]: time-to-redshift interpolations
- `redshiftSamples` [`Vector{T}`]: the redshift samples of the tables, sorted and greater than -1 (they allow a model to be rebuilt with another element type)
"""
struct ConversionsToRedshift{I, T <: Real}
	comoving::UnitInterpolation{I, typeof(u"m"), T}
	lightTravel::UnitInterpolation{I, typeof(u"m"), T}
	luminosity::UnitInterpolation{I, typeof(u"m"), T}
	transverseComoving::UnitInterpolation{I, typeof(u"m"), T}
	angularDiameter::UnitInterpolation{I, typeof(u"m"), T}
	lookback::UnitInterpolation{I, typeof(u"s"), T}
	conformal::UnitInterpolation{I, typeof(u"s"), T}
	redshiftSamples::Vector{T}
end


@doc """
	_interpolationType(toRedshift)

Type `I` of the interpolation objects stored in a `ConversionsToRedshift{I, T}`, used as the third parameter of `CosmologicalModel`.
"""
@inline _interpolationType(::ConversionsToRedshift{I}) where {I} = I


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
		zSamples,
	)
end


# ----------------------------------------------------------------------------------------------- #
#
