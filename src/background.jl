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

Compute the Hubble parameter H(z).  


# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)
"""
function hubbleParameter(cosmo::CosmologicalModel, z::Real)
	return Cosmology.H(cosmo.cosmology, z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	hubbleConstant(cosmology)

Compute the present-day Hubble constant.

# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model
"""
function hubbleConstant(cosmo::CosmologicalModel)
	return hubbleParameter(cosmo, 0.)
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

Computes the Hubble distance for a given cosmology and possibly at a given redshift.

# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)
"""
function hubbleDistance(cosmo::CosmologicalModel)
	return Cosmology.hubble_dist0(cosmo.cosmology)
end

function hubbleDistance(cosmo::CosmologicalModel, z::Real)
	return Cosmology.hubble_dist(cosmo.cosmology, z)
end


@doc """ 
	hubbleTime(cosmo)
	hubbleTime(cosmo, z)

Computes the Hubble time for a given cosmology and possibly at a given redshift.

# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)
"""
function hubbleTime(cosmo::CosmologicalModel)
	return Cosmology.hubble_time0(cosmo.cosmology)
end
function hubbleTime(cosmo::CosmologicalModel, z::Real)
	return Cosmology.hubble_time(cosmo.cosmology, z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """ 
	ageOfUniverse(cosmo)
	ageOfUniverse(cosmo, z)

Computes the age of the universe for a given cosmology, at present time or at a given redshift.

# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)
"""
function ageOfUniverse(cosmo::CosmologicalModel)
	return Cosmology.age(cosmo.cosmology, zero(eltype(cosmo)))
end

function ageOfUniverse(cosmo::CosmologicalModel, z::Real)
	return Cosmology.age(cosmo.cosmology, z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	comovingVolume(cosmology, z)

Calculates the comoving volume at a given redshift.  


# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)
"""
function comovingVolume(cosmo::CosmologicalModel, z::Real)
	return Cosmology.comoving_volume(cosmo.cosmology, z)
end


@doc """
	comovingVolumeElement(cosmology, z)

Calculates the comoving volume element at a given redshift.  


# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor)
"""
function comovingVolumeElement(cosmo::CosmologicalModel, z::Real)
	return Cosmology.comoving_volume_element(cosmo.cosmology, z)
end


@doc raw"""
	comovingElement(cosmology, z)
	comovingElement(cosmology, a)

Calculates the comoving line element at a given redshift.
This is Hogg's eq. 28 adjusted.
```math
\frac{\mathrm{d} \ell}{\mathrm{d}z} = \frac{c}{H(z)} \frac{1}{E(z)}
```
NOTE: check nomenclature.  


# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model 
- `z` [`Real`]: the redshift 
- `z` [`Redshift`]: the redshift (of type `Redshift`) 
- `a` [`ScaleFactor`]: the scale factor type 
"""
function comovingElement(cosmo::CosmologicalModel, z::Real)
	return hubbleDistance(cosmo, z) / Cosmology.E(cosmo.cosmology, z) / (1 + z)
end


###################################################################################################
#                              methods for redshift and scale factor                              #
###################################################################################################


# every function above whose second argument is the redshift also accepts a `Redshift` or a `ScaleFactor`
for f ∈ (:scalingFunctionHubbleParameter, :hubbleParameter, :hubbleDistance, :hubbleTime, :ageOfUniverse, :comovingVolume, :comovingVolumeElement, :comovingElement)
	@eval begin
		$(f)(cosmo::CosmologicalModel, z::Redshift) = $(f)(cosmo, z.value)
		$(f)(cosmo::CosmologicalModel, a::ScaleFactor) = $(f)(cosmo, convert(Redshift, a))
	end
end


# ----------------------------------------------------------------------------------------------- #
