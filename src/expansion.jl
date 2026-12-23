export
	computeAgeOfUniverse,
	getHubbleConstant,
	computeHubbleDistance,
	computeHubbleTime,
	computeHubbleParameter,
	computeNormalisedHubbleParameter,
	computeComovingVolume,
	computeComovingVolumeElement


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	computeNormalisedHubbleParameter(cosmology, z)

Compute the scaling function for the Hubble parameter (often dubbed `E`):
```math
	E(z) = \frac{H(z)}{H(0)} = \sqrt{\Omega_r (1 + z)^4 + \Omega_m (1 + z)^3 + \Omega_k (1 + z)^2 + \Omega_\Lambda}
```
This follows the definition from Peebles 1993 (p. ~310-322), adopted by Hogg, arXiv:astro-ph/9905116.
The formula is that of the background [`BackgroundFLRW`](@ref) with a cosmological constant; in general, ``E(z)`` is the expansion rate of the background of the model (see [`Cosmos.computeScaledExpansionRate`](@ref) and [`Cosmos._scalingFunctionAt`](@ref)).


# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)
"""
function computeNormalisedHubbleParameter(cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return _scalingFunctionAt(cosmo, _redshiftValue(z))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	computeHubbleParameter(cosmology, z)
	computeHubbleParameter(U, cosmology, z)

Compute the Hubble parameter H(z).


# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Output
- `Real`: H(z) in s⁻¹, for `ɄnitSys`
- `Quantity`: H(z) in km s⁻¹ Mpc⁻¹, for `UnitSys`
"""
function computeHubbleParameter(cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeHubbleParameter(UnitSys, cosmo, z)
end

function computeHubbleParameter(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return toUnitSystem(U, _hubbleParameterAt(cosmo, _redshiftValue(z)), u"s^-1", u"km/s/Mpc")
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getHubbleConstant(cosmology)
	getHubbleConstant(U, cosmology)

Compute the present-day Hubble constant.
It is the Hubble parameter at the redshift `z = 0` in the element type of the model, where ``E(0) = 1``: exactly for the background [`BackgroundFLRW`](@ref), under the condition stated there, so that it equals `100 h` km s⁻¹ Mpc⁻¹ exactly, and up to rounding for [`BackgroundDGP`](@ref).

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model

# Output
- `Real`: H₀ in s⁻¹, for `ɄnitSys`
- `Quantity`: H₀ in km s⁻¹ Mpc⁻¹, for `UnitSys`
"""
function getHubbleConstant(U::AbstractUnitSystem, cosmo::CosmologicalModel)
	return computeHubbleParameter(U, cosmo, zero(eltype(cosmo)))
end

function getHubbleConstant(cosmo::CosmologicalModel)
	return getHubbleConstant(UnitSys, cosmo)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	computeHubbleDistance(cosmo)
	computeHubbleDistance(cosmo, z)
	computeHubbleDistance(U, cosmo)
	computeHubbleDistance(U, cosmo, z)

Computes the Hubble distance ``c / H(z)`` for a given cosmology, at present time or at a given redshift.
At a redshift `z`, it is also the derivative ``\\text{d} d_C / \\text{d} z = d_H / E(z)`` of the line-of-sight comoving distance for a present-day observer.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
function computeHubbleDistance(U::AbstractUnitSystem, cosmo::CosmologicalModel)
	return toUnitSystem(U, _hubbleDistanceToday(cosmo), u"m", u"Mpc")
end

function computeHubbleDistance(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return toUnitSystem(U, _hubbleDistanceAt(cosmo, _redshiftValue(z)), u"m", u"Mpc")
end

function computeHubbleDistance(cosmo::CosmologicalModel)
	return computeHubbleDistance(UnitSys, cosmo)
end

function computeHubbleDistance(cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeHubbleDistance(UnitSys, cosmo, z)
end


@doc """
	computeHubbleTime(cosmo)
	computeHubbleTime(cosmo, z)
	computeHubbleTime(U, cosmo)
	computeHubbleTime(U, cosmo, z)

Computes the Hubble time ``1 / H(z)`` for a given cosmology, at present time or at a given redshift.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Output
- `Real`: the time in s, for `ɄnitSys`
- `Time`: the time in Gyr, for `UnitSys`
"""
function computeHubbleTime(U::AbstractUnitSystem, cosmo::CosmologicalModel)
	return toUnitSystem(U, _hubbleTimeToday(cosmo), u"s", u"Gyr")
end

function computeHubbleTime(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return toUnitSystem(U, _hubbleTimeAt(cosmo, _redshiftValue(z)), u"s", u"Gyr")
end

function computeHubbleTime(cosmo::CosmologicalModel)
	return computeHubbleTime(UnitSys, cosmo)
end

function computeHubbleTime(cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeHubbleTime(UnitSys, cosmo, z)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	computeAgeOfUniverse(cosmo; integrator = QuadGKJL())
	computeAgeOfUniverse(cosmo, z; integrator = QuadGKJL())
	computeAgeOfUniverse(U, cosmo; integrator = QuadGKJL())
	computeAgeOfUniverse(U, cosmo, z; integrator = QuadGKJL())

Computes the age of the universe for a given cosmology, at present time or at a given redshift.
The age is integrated with Integrals.jl at each call (see `Cosmos._ageAt`), over the square root of the scale factor, with a convergence check (see `Cosmos._α`).
The integral is computed in the element type of the model (promoted with the type of `z`); the result is then scaled by the Hubble time, a `Float64` quantity (see `Cosmos._hubbleTimeToday`), so it is a `Float64` for a `Float32` model.
The age is finite with matter, radiation or curvature; a universe without a Big Bang, such as de Sitter (`CosmologicalModel(h, 0, 0, 0)`), has no finite age, and the integral does not converge.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor; default `0`)

# Keywords
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl (default `QuadGKJL()`)

# Output
- `Real`: the age in s, for `ɄnitSys`
- `Time`: the age in Gyr, for `UnitSys`

# Exceptions
- `ErrorException` if the integral does not converge, e.g. if it diverges (see `Cosmos._integrate`)
"""
function computeAgeOfUniverse(U::AbstractUnitSystem, cosmo::CosmologicalModel; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return computeAgeOfUniverse(U, cosmo, zero(eltype(cosmo)); integrator = integrator)
end

function computeAgeOfUniverse(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor}; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return toUnitSystem(U, _ageAt(cosmo, _redshiftValue(z), integrator), u"s", u"Gyr")
end

function computeAgeOfUniverse(cosmo::CosmologicalModel; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return computeAgeOfUniverse(UnitSys, cosmo; integrator = integrator)
end

function computeAgeOfUniverse(cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor}; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return computeAgeOfUniverse(UnitSys, cosmo, z; integrator = integrator)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	computeComovingVolume(cosmology, z; integrator = QuadGKJL())
	computeComovingVolume(U, cosmology, z; integrator = QuadGKJL())

Calculates the full-sky comoving volume within a given redshift, for a present-day observer:
```math
	V_C = \frac{4 \pi}{3} d_C^3 \, W\left( \Omega_k \frac{d_C^2}{d_H^2} \right) ,
```
where ``d_C`` is the comoving distance, ``d_H`` the present-day Hubble distance, and ``W`` a factor of the curvature (``W = 1`` for a flat universe; see `Cosmos._comovingVolumeFactor`).
Written in terms of ``d_C``, it is valid also beyond the equator of a closed universe, where the transverse comoving distance decreases.
The comoving distance is integrated with Integrals.jl at each call (see `Cosmos._comovingVolume`).

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Keywords
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl (default `QuadGKJL()`)

# Output
- `Real`: the volume in m³, for `ɄnitSys`
- `Volume`: the volume in Gpc³, for `UnitSys`

# Exceptions
- `ErrorException` if the integral does not converge (see `Cosmos._integrate`)
"""
function computeComovingVolume(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor}; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return toUnitSystem(U, _comovingVolume(cosmo, _redshiftValue(z), integrator), u"m^3", u"Gpc^3")
end

function computeComovingVolume(cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor}; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return computeComovingVolume(UnitSys, cosmo, z; integrator = integrator)
end


@doc raw"""
	computeComovingVolumeElement(cosmology, z; integrator = QuadGKJL())
	computeComovingVolumeElement(U, cosmology, z; integrator = QuadGKJL())

Calculates the comoving volume element per unit redshift and per unit solid angle at a given redshift, for a present-day observer:
```math
	\frac{\text{d} V_C}{\text{d} z \, \text{d} \Omega} = \frac{d_H d_M^2}{E(z)} ,
```
where ``d_H`` is the present-day Hubble distance, ``d_M`` the transverse comoving distance and ``E(z) = H(z) / H_0``.
The transverse comoving distance is integrated with Integrals.jl at each call (see `Cosmos._comovingVolumeElement`), in the element type of the model; the result is then scaled by the cube of the Hubble distance, a `Float64` quantity, so it is a `Float64` for a `Float32` model.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Keywords
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl (default `QuadGKJL()`)

# Output
- `Real`: the volume element in m³ (per unit redshift and per steradian), for `ɄnitSys`
- `Volume`: the volume element in Gpc³ (per unit redshift and per steradian), for `UnitSys`

# Exceptions
- `ErrorException` if the integral does not converge (see `Cosmos._integrate`)
"""
function computeComovingVolumeElement(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor}; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return toUnitSystem(U, _comovingVolumeElement(cosmo, _redshiftValue(z), integrator), u"m^3", u"Gpc^3")
end

function computeComovingVolumeElement(cosmo::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor}; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return computeComovingVolumeElement(UnitSys, cosmo, z; integrator = integrator)
end


###################################################################################################
#                                          hubble scales                                          #
###################################################################################################


@doc raw"""
	_hubbleDistanceToday(model)
	_hubbleDistanceAt(model, z)
	_hubbleTimeToday(model)
	_hubbleTimeAt(model, z)
	_hubbleParameterAt(model, z)

Hubble distance ``d_H(z) = c / H(z)`` (in Mpc), Hubble time ``t_H(z) = 1 / H(z)`` (in Gyr), at present (``H_0 = 100 h`` km s⁻¹ Mpc⁻¹) or at the redshift `z`, and Hubble parameter ``H(z) = H_0 E(z)`` (in km s⁻¹ Mpc⁻¹), as `Unitful` quantities.
They are the functions `hubble_dist0`, `hubble_dist`, `hubble_time0`, `hubble_time` and `H` of Cosmology.jl.
The present-day scales are computed in the promoted type of `h` and `Float64` (see [`Cosmos.rH_h`](@ref)).
"""
@inline _hubbleDistanceToday(model::CosmologicalModel) = rH_h / model.h
@inline _hubbleDistanceAt(model::CosmologicalModel, z::Real) = _hubbleDistanceToday(model) / _scalingFunctionAt(model, z)
@inline _hubbleTimeToday(model::CosmologicalModel) = tH_h / model.h
@inline _hubbleTimeAt(model::CosmologicalModel, z::Real) = _hubbleTimeToday(model) / _scalingFunctionAt(model, z)
@inline _hubbleParameterAt(model::CosmologicalModel, z::Real) = 100 * model.h * _scalingFunctionAt(model, z) * u"km/s/Mpc"


# ----------------------------------------------------------------------------------------------- #
