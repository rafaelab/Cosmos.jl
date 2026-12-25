export
	computeCriticalDensity,
	computeMatterDensity,
	computeDarkEnergyDensity,
	computeCurvatureDensity,
	computeRadiationDensity,
	computeBaryonDensity


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeCriticalDensity(cosmology)
	computeCriticalDensity(cosmology, z)
	computeCriticalDensity(U, cosmology)
	computeCriticalDensity(U, cosmology, z)

Computes the critical density of the universe at a given redshift:
```math
	\rho_\text{c} = \dfrac{3 H^2(z)}{8 \pi G}
```
The present-day value is computed from ``H_0 = 100 h`` km s⁻¹ Mpc⁻¹ directly, without evaluating ``E(0) = 1``, so that it is exact for every element type.

# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor) at which to compute the density; without it, the present-day density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeCriticalDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel)
	H₀ = toUnitSystem(U, 100 * cosmology.h * u"km/s/Mpc", u"s^-1", u"km/s/Mpc")
	return _toPreferredUnits(U, 3 * H₀ ^ 2 / (8 * getUnitSystemModule(U).G * π))
end

function computeCriticalDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return _toPreferredUnits(U, 3 * computeHubbleParameter(U, cosmology, z) ^ 2 / (8 * getUnitSystemModule(U).G * π))
end

function computeCriticalDensity(cosmology::CosmologicalModel)
	return computeCriticalDensity(UnitSys, cosmology)
end

function computeCriticalDensity(cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeCriticalDensity(UnitSys, cosmology, z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeMatterDensity(cosmology)
	computeMatterDensity(cosmology, z)
	computeMatterDensity(U, cosmology)
	computeMatterDensity(U, cosmology, z)

Computes the density of matter in the universe at a given redshift:
```math
	\rho_\text{m}(z) = \Omega_\text{m} \rho_{\text{c},0} (1 + z)^3 ,
```
where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)).

# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest 
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor) at which to compute the density; without it, the present-day density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeMatterDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel)
	return computeDensityToday(U, cosmology, cosmology.Ωm)
end

function computeMatterDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeDensityToday(U, cosmology, cosmology.Ωm) * (1 + float(_redshiftValue(z))) ^ 3
end

function computeMatterDensity(cosmology::CosmologicalModel)
	return computeMatterDensity(UnitSys, cosmology)
end

function computeMatterDensity(cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeMatterDensity(UnitSys, cosmology, z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeRadiationDensity(cosmology)
	computeRadiationDensity(cosmology, z)
	computeRadiationDensity(U, cosmology)
	computeRadiationDensity(U, cosmology, z)

Computes the density of radiation (photons and massless neutrinos) in the universe at a given redshift:
```math
	\rho_\text{r}(z) = \Omega_\text{r} \rho_{\text{c},0} (1 + z)^4 ,
```
where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)).


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor) at which to compute the density; without it, the present-day density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeRadiationDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel)
	return computeDensityToday(U, cosmology, cosmology.Ωr)
end

function computeRadiationDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeDensityToday(U, cosmology, cosmology.Ωr) * (1 + float(_redshiftValue(z))) ^ 4
end

function computeRadiationDensity(cosmology::CosmologicalModel)
	return computeRadiationDensity(UnitSys, cosmology)
end

function computeRadiationDensity(cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeRadiationDensity(UnitSys, cosmology, z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeCurvatureDensity(cosmology)
	computeCurvatureDensity(cosmology, z)
	computeCurvatureDensity(U, cosmology)
	computeCurvatureDensity(U, cosmology, z)

Computes the curvature density of the universe at a given redshift, i.e. the curvature term of the Friedmann equation written as a density:
```math
	\rho_k(z) = \Omega_k \rho_{\text{c},0} (1 + z)^2 ,
```
where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)); it is negative for a closed universe (``\Omega_k < 0``).


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor) at which to compute the density; without it, the present-day density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeCurvatureDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel)
	return computeDensityToday(U, cosmology, cosmology.Ωk)
end

function computeCurvatureDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeDensityToday(U, cosmology, cosmology.Ωk) * (1 + float(_redshiftValue(z))) ^ 2
end

function computeCurvatureDensity(cosmology::CosmologicalModel)
	return computeCurvatureDensity(UnitSys, cosmology)
end

function computeCurvatureDensity(cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeCurvatureDensity(UnitSys, cosmology, z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeDarkEnergyDensity(cosmology)
	computeDarkEnergyDensity(cosmology, z)
	computeDarkEnergyDensity(U, cosmology)
	computeDarkEnergyDensity(U, cosmology, z)

Computes the density of dark energy in the universe at a given redshift:
```math
	\rho_\Lambda(z) = \Omega_\Lambda \rho_{\text{c},0} \, g_\Lambda(z) ,
```
where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)), and ``g_\Lambda(z) = \rho_\Lambda(z) / \rho_\Lambda(0)`` is 1 for a cosmological constant ([`DarkEnergyLambda`](@ref)) and ``(1 + z)^{3 (1 + w_0 + w_a)} \exp[-3 w_a z / (1 + z)]`` for the Chevallier-Polarski-Linder equation of state, ``w(a) = w_0 + w_a (1 - a)`` ([`DarkEnergyCPL`](@ref)); it is computed by `Cosmos._darkEnergyDensityRatio` for the dark energy of the model, the same function as in the expansion rate.


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor) at which to compute the density; without it, the present-day density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeDarkEnergyDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel)
	return computeDensityToday(U, cosmology, cosmology.ΩΛ)
end

function computeDarkEnergyDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeDensityToday(U, cosmology, cosmology.ΩΛ) * _darkEnergyDensityRatio(cosmology.darkEnergyModel, 1 / (1 + float(_redshiftValue(z))))
end

function computeDarkEnergyDensity(cosmology::CosmologicalModel)
	return computeDarkEnergyDensity(UnitSys, cosmology)
end

function computeDarkEnergyDensity(cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeDarkEnergyDensity(UnitSys, cosmology, z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeBaryonDensity(cosmology)
	computeBaryonDensity(cosmology, z)
	computeBaryonDensity(U, cosmology)
	computeBaryonDensity(U, cosmology, z)

Computes the density of baryons in the universe at a given redshift:
```math
	\rho_\text{b}(z) = \Omega_\text{b} \rho_{\text{c},0} (1 + z)^3 ,
```
where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)).


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`, `Redshift`, `ScaleFactor`]: the redshift (or the scale factor) at which to compute the density; without it, the present-day density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`

# Exceptions
- `ArgumentError` if the baryon density parameter `Ωb` of the model is `nothing`, i.e. if it was not given to [`CosmologicalModel`](@ref)
"""
function computeBaryonDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel)
	Ωb = cosmology.Ωb
	! isnothing(Ωb) || throw(ArgumentError("The baryon density requires the baryon density parameter Ωb of the model, but it is nothing (the keyword Ωb was not given to `CosmologicalModel`)."))
	return computeDensityToday(U, cosmology, Ωb)
end

function computeBaryonDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeBaryonDensity(U, cosmology) * (1 + float(_redshiftValue(z))) ^ 3
end

function computeBaryonDensity(cosmology::CosmologicalModel)
	return computeBaryonDensity(UnitSys, cosmology)
end

function computeBaryonDensity(cosmology::CosmologicalModel, z::Union{Real, Redshift, ScaleFactor})
	return computeBaryonDensity(UnitSys, cosmology, z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeDensityToday(U, cosmology, Ω)

Present-day density ``\Omega \rho_{\text{c},0}`` of a component with density parameter `Ω`, where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)), in kg m⁻³.
It serves the densities of the components, which scale it with their own dependence on the redshift.
"""
@inline computeDensityToday(U::AbstractUnitSystem, cosmology::CosmologicalModel, Ω::Real) = Ω * computeCriticalDensity(U, cosmology)


# ----------------------------------------------------------------------------------------------- #
# 
