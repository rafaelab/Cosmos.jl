export
	scaleFactor,
	ageOfUniverse,
	hubbleConstant,
	hubbleDistance,
	hubbleTime,
	hubbleParameter,
	scalingFunctionHubbleParameter,
	comovingVolume,
	comovingVolumeElement,
	comovingElement
	

# ----------------------------------------------------------------------------------------------- #
# 
@doc raw""" 
	scalingFunctionHubbleParameter(cosmology, z)

Compute the scaling function for the Hubble parameter (often dubbed `E`):  
```math
E(z) = \frac{H(z)}{H(0)} = \sqrt{\Omega_r (1 + z)^4 + \Omega_m (1 + z)^3 + \Omega_k (1 + z)^2 + \Omega_\Lambda}
```
This follows the definition from Peebles 1993 (p. ~310-322), adopted by Hogg, arXiv:astro-ph/9905116.  


# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)
"""
function scalingFunctionHubbleParameter(cosmo::CosmologicalModel, z::Real)
	return _scalingFunctionAt(cosmo.cosmology, z)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """ 
	hubbleParameter(cosmology, z)
	hubbleParameter(U, cosmology, z)

Compute the Hubble parameter H(z).  


# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Output
- `Real`: H(z) in s⁻¹, for `ɄnitSys`
- `Quantity`: H(z) in km s⁻¹ Mpc⁻¹, for `UnitSys`
"""
function hubbleParameter(cosmo::CosmologicalModel, z::Real)
	return hubbleParameter(UnitSys, cosmo, z)
end

function hubbleParameter(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real)
	return toUnitSystem(U, _hubbleParameterAt(cosmo.cosmology, z), u"s^-1", u"km/s/Mpc")
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	hubbleConstant(cosmology)
	hubbleConstant(U, cosmology)

Compute the present-day Hubble constant.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model

# Output
- `Real`: H₀ in s⁻¹, for `ɄnitSys`
- `Quantity`: H₀ in km s⁻¹ Mpc⁻¹, for `UnitSys`
"""
function hubbleConstant(U::AbstractUnitSystem, cosmo::CosmologicalModel)
	return hubbleParameter(U, cosmo, 0.)
end

function hubbleConstant(cosmo::CosmologicalModel)
	return hubbleConstant(UnitSys, cosmo)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """ 
	scaleFactor(z)
	scaleFactor(cosmology, z)

Compute the scale factor for a given cosmology. 
This should be the same for all cosmologies, by definition, but passing this argument fixes the correct type.

# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`]: the redshift

# Output
- `Real` if `z` is a `Real`
- `ScaleFactor` if `z` is a `Redshift`
"""
function scaleFactor(cosmo::CosmologicalModel, z::Real)
	return eltype(cosmo)(1 / (1 + z))
end

function scaleFactor(cosmo::CosmologicalModel, z::Redshift)
	return ScaleFactor(z)
end

function scaleFactor(z::Real)
	return promote_type(Float64, typeof(z))(1. / (1. + z))
end

function scaleFactor(z::Redshift)
	return ScaleFactor(z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """ 
	hubbleDistance(cosmo)
	hubbleDistance(cosmo, z)
	hubbleDistance(U, cosmo)
	hubbleDistance(U, cosmo, z)

Computes the Hubble distance for a given cosmology and possibly at a given redshift.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Output
- `Real`: the distance in m, for `ɄnitSys`
- `Length`: the distance in Mpc, for `UnitSys`
"""
function hubbleDistance(U::AbstractUnitSystem, cosmo::CosmologicalModel)
	return toUnitSystem(U, _hubbleDistanceToday(cosmo.cosmology), u"m", u"Mpc")
end

function hubbleDistance(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real)
	return toUnitSystem(U, _hubbleDistanceAt(cosmo.cosmology, z), u"m", u"Mpc")
end

function hubbleDistance(cosmo::CosmologicalModel)
	return hubbleDistance(UnitSys, cosmo)
end

function hubbleDistance(cosmo::CosmologicalModel, z::Real)
	return hubbleDistance(UnitSys, cosmo, z)
end


@doc """ 
	hubbleTime(cosmo)
	hubbleTime(cosmo, z)
	hubbleTime(U, cosmo)
	hubbleTime(U, cosmo, z)

Computes the Hubble time for a given cosmology and possibly at a given redshift.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Output
- `Real`: the time in s, for `ɄnitSys`
- `Time`: the time in Gyr, for `UnitSys`
"""
function hubbleTime(U::AbstractUnitSystem, cosmo::CosmologicalModel)
	return toUnitSystem(U, _hubbleTimeToday(cosmo.cosmology), u"s", u"Gyr")
end

function hubbleTime(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real)
	return toUnitSystem(U, _hubbleTimeAt(cosmo.cosmology, z), u"s", u"Gyr")
end

function hubbleTime(cosmo::CosmologicalModel)
	return hubbleTime(UnitSys, cosmo)
end

function hubbleTime(cosmo::CosmologicalModel, z::Real)
	return hubbleTime(UnitSys, cosmo, z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """ 
	ageOfUniverse(cosmo)
	ageOfUniverse(cosmo, z; integrator = QuadGKJL())
	ageOfUniverse(U, cosmo)
	ageOfUniverse(U, cosmo, z; integrator = QuadGKJL())

Computes the age of the universe for a given cosmology, at present time or at a given redshift.
The present age is computed once, when the model is built (field `ageToday`), and the age at a redshift `z` is integrated with Integrals.jl at each call (see `Cosmos._ageAt`).
The integral is computed in double precision (see `Cosmos._doublePrecision`), and so is the result (`Float64` for a `Float32` model); the stored present age is rounded to the element type of the model.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Keywords
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl for the age at `z` (default `QuadGKJL()`)

# Output
- `Real`: the age in s, for `ɄnitSys`
- `Time`: the age in Gyr, for `UnitSys`
"""
function ageOfUniverse(U::AbstractUnitSystem, cosmo::CosmologicalModel)
	return toUnitSystem(U, _doublePrecision(cosmo.ageToday) * u"Gyr", u"s", u"Gyr")
end

function ageOfUniverse(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return toUnitSystem(U, _ageAt(cosmo.cosmology, z, integrator), u"s", u"Gyr")
end

function ageOfUniverse(cosmo::CosmologicalModel)
	return ageOfUniverse(UnitSys, cosmo)
end

function ageOfUniverse(cosmo::CosmologicalModel, z::Real; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return ageOfUniverse(UnitSys, cosmo, z; integrator = integrator)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	comovingVolume(cosmology, z; integrator = QuadGKJL())
	comovingVolume(U, cosmology, z; integrator = QuadGKJL())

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
"""
function comovingVolume(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return toUnitSystem(U, _comovingVolume(cosmo.cosmology, z, integrator), u"m^3", u"Gpc^3")
end

function comovingVolume(cosmo::CosmologicalModel, z::Real; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return comovingVolume(UnitSys, cosmo, z; integrator = integrator)
end


@doc raw"""
	comovingVolumeElement(cosmology, z; integrator = QuadGKJL())
	comovingVolumeElement(U, cosmology, z; integrator = QuadGKJL())

Calculates the comoving volume element per unit redshift and per unit solid angle at a given redshift, for a present-day observer:
```math
\frac{\text{d} V_C}{\text{d} z \, \text{d} \Omega} = \frac{d_H d_M^2}{E(z)} ,
```
where ``d_H`` is the present-day Hubble distance, ``d_M`` the transverse comoving distance and ``E(z) = H(z) / H_0``.
The transverse comoving distance is integrated with Integrals.jl at each call (see `Cosmos._comovingVolumeElement`).

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Keywords
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl (default `QuadGKJL()`)

# Output
- `Real`: the volume element in m³ (per unit redshift and per steradian), for `ɄnitSys`
- `Volume`: the volume element in Gpc³ (per unit redshift and per steradian), for `UnitSys`
"""
function comovingVolumeElement(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return toUnitSystem(U, _comovingVolumeElement(cosmo.cosmology, z, integrator), u"m^3", u"Gpc^3")
end

function comovingVolumeElement(cosmo::CosmologicalModel, z::Real; integrator::AbstractIntegralAlgorithm = QuadGKJL())
	return comovingVolumeElement(UnitSys, cosmo, z; integrator = integrator)
end


@doc raw"""
	comovingElement(cosmology, z)
	comovingElement(cosmology, a)
	comovingElement(U, cosmology, z)
	comovingElement(U, cosmology, a)

Calculates the comoving line element at a given redshift, the derivative of the line-of-sight comoving distance ``d_C`` with respect to the redshift of the source, for a present-day observer:
```math
\frac{\text{d} d_C}{\text{d} z} = \frac{c}{H(z)} = \frac{d_H}{E(z)} ,
```
where ``d_H`` is the present-day Hubble distance and ``E(z) = H(z) / H_0``.
It equals the Hubble distance at the redshift `z` (see [`hubbleDistance`](@ref)).


# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`]: the redshift 
- `z` [`Redshift`]: the redshift (of type `Redshift`) 
- `a` [`ScaleFactor`]: the scale factor type 

# Output
- `Real`: the line element in m, for `ɄnitSys`
- `Length`: the line element in Mpc, for `UnitSys`
"""
function comovingElement(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real)
	return hubbleDistance(U, cosmo, z)
end

function comovingElement(cosmo::CosmologicalModel, z::Real)
	return comovingElement(UnitSys, cosmo, z)
end


###################################################################################################
#                              methods for redshift and scale factor                              #
###################################################################################################


# every function above whose redshift argument is a `Real` also accepts a `Redshift` or a `ScaleFactor`, with or without a unit system, and forwards the keywords (`integrator`)
for f ∈ (:scalingFunctionHubbleParameter, :hubbleParameter, :hubbleDistance, :hubbleTime, :ageOfUniverse, :comovingVolume, :comovingVolumeElement, :comovingElement)
	@eval begin
		$(f)(cosmo::CosmologicalModel, z::Redshift; kwargs...) = $(f)(cosmo, z.value; kwargs...)
		$(f)(cosmo::CosmologicalModel, a::ScaleFactor; kwargs...) = $(f)(cosmo, convert(Redshift, a); kwargs...)
	end
	f === :scalingFunctionHubbleParameter && continue
	@eval begin
		$(f)(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Redshift; kwargs...) = $(f)(U, cosmo, z.value; kwargs...)
		$(f)(U::AbstractUnitSystem, cosmo::CosmologicalModel, a::ScaleFactor; kwargs...) = $(f)(U, cosmo, convert(Redshift, a); kwargs...)
	end
end


# ----------------------------------------------------------------------------------------------- #
