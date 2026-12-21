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
	return Cosmology.E(cosmo.cosmology, z)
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
hubbleParameter(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real) = _toUnitSystem(U, Cosmology.H(cosmo.cosmology, z), u"s^-1", u"km/s/Mpc")
hubbleParameter(cosmo::CosmologicalModel, z::Real) = hubbleParameter(UnitSys, cosmo, z)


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
hubbleConstant(U::AbstractUnitSystem, cosmo::CosmologicalModel) = hubbleParameter(U, cosmo, 0.)
hubbleConstant(cosmo::CosmologicalModel) = hubbleConstant(UnitSys, cosmo)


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
hubbleDistance(U::AbstractUnitSystem, cosmo::CosmologicalModel) = _toUnitSystem(U, Cosmology.hubble_dist0(cosmo.cosmology), u"m", u"Mpc")
hubbleDistance(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real) = _toUnitSystem(U, Cosmology.hubble_dist(cosmo.cosmology, z), u"m", u"Mpc")
hubbleDistance(cosmo::CosmologicalModel) = hubbleDistance(UnitSys, cosmo)
hubbleDistance(cosmo::CosmologicalModel, z::Real) = hubbleDistance(UnitSys, cosmo, z)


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
hubbleTime(U::AbstractUnitSystem, cosmo::CosmologicalModel) = _toUnitSystem(U, Cosmology.hubble_time0(cosmo.cosmology), u"s", u"Gyr")
hubbleTime(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real) = _toUnitSystem(U, Cosmology.hubble_time(cosmo.cosmology, z), u"s", u"Gyr")
hubbleTime(cosmo::CosmologicalModel) = hubbleTime(UnitSys, cosmo)
hubbleTime(cosmo::CosmologicalModel, z::Real) = hubbleTime(UnitSys, cosmo, z)


# ----------------------------------------------------------------------------------------------- #
# 
@doc """ 
	ageOfUniverse(cosmo)
	ageOfUniverse(cosmo, z)
	ageOfUniverse(U, cosmo)
	ageOfUniverse(U, cosmo, z)

Computes the age of the universe for a given cosmology, at present time or at a given redshift.
The present age is computed once, when the model is built (field `ageToday`), and the age at a redshift `z` is integrated by `Cosmology.age` at each call.
The integral is computed in double precision (see `Cosmos._doublePrecision`), and so is the result (`Float64` for a `Float32` model); the stored present age is rounded to the element type of the model.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Output
- `Real`: the age in s, for `ɄnitSys`
- `Time`: the age in Gyr, for `UnitSys`
"""
ageOfUniverse(U::AbstractUnitSystem, cosmo::CosmologicalModel) = _toUnitSystem(U, _doublePrecision(cosmo.ageToday) * u"Gyr", u"s", u"Gyr")
ageOfUniverse(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real) = _toUnitSystem(U, Cosmology.age(cosmo.cosmology, _doublePrecision(z)), u"s", u"Gyr")
ageOfUniverse(cosmo::CosmologicalModel) = ageOfUniverse(UnitSys, cosmo)
ageOfUniverse(cosmo::CosmologicalModel, z::Real) = ageOfUniverse(UnitSys, cosmo, z)


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	comovingVolume(cosmology, z)
	comovingVolume(U, cosmology, z)

Calculates the comoving volume at a given redshift.  


# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Output
- `Real`: the volume in m³, for `ɄnitSys`
- `Volume`: the volume in Gpc³, for `UnitSys`
"""
comovingVolume(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real) = _toUnitSystem(U, Cosmology.comoving_volume(cosmo.cosmology, _doublePrecision(z)), u"m^3", u"Gpc^3")
comovingVolume(cosmo::CosmologicalModel, z::Real) = comovingVolume(UnitSys, cosmo, z)


@doc """
	comovingVolumeElement(cosmology, z)
	comovingVolumeElement(U, cosmology, z)

Calculates the comoving volume element at a given redshift.  


# Input
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)

# Output
- `Real`: the volume element in m³, for `ɄnitSys`
- `Volume`: the volume element in Gpc³, for `UnitSys`
"""
comovingVolumeElement(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real) = _toUnitSystem(U, Cosmology.comoving_volume_element(cosmo.cosmology, _doublePrecision(z)), u"m^3", u"Gpc^3")
comovingVolumeElement(cosmo::CosmologicalModel, z::Real) = comovingVolumeElement(UnitSys, cosmo, z)


@doc raw"""
	comovingElement(cosmology, z)
	comovingElement(cosmology, a)
	comovingElement(U, cosmology, z)
	comovingElement(U, cosmology, a)

Calculates the comoving line element at a given redshift.
This is Hogg's eq. 28 adjusted.
```math
\frac{\mathrm{d} \ell}{\mathrm{d}z} = \frac{c}{H(z)} \frac{1}{E(z)}
```
NOTE: check nomenclature.  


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
comovingElement(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Real) = hubbleDistance(U, cosmo, z) / Cosmology.E(cosmo.cosmology, z) / (1 + z)
comovingElement(cosmo::CosmologicalModel, z::Real) = comovingElement(UnitSys, cosmo, z)


###################################################################################################
#                              methods for redshift and scale factor                              #
###################################################################################################


# every function above whose redshift argument is a `Real` also accepts a `Redshift` or a `ScaleFactor`, with or without a unit system
for f ∈ (:scalingFunctionHubbleParameter, :hubbleParameter, :hubbleDistance, :hubbleTime, :ageOfUniverse, :comovingVolume, :comovingVolumeElement, :comovingElement)
	@eval begin
		$(f)(cosmo::CosmologicalModel, z::Redshift) = $(f)(cosmo, z.value)
		$(f)(cosmo::CosmologicalModel, a::ScaleFactor) = $(f)(cosmo, convert(Redshift, a))
	end
	f === :scalingFunctionHubbleParameter && continue
	@eval begin
		$(f)(U::AbstractUnitSystem, cosmo::CosmologicalModel, z::Redshift) = $(f)(U, cosmo, z.value)
		$(f)(U::AbstractUnitSystem, cosmo::CosmologicalModel, a::ScaleFactor) = $(f)(U, cosmo, convert(Redshift, a))
	end
end


# ----------------------------------------------------------------------------------------------- #
