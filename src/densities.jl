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
	computeCriticalDensity(cosmology; z = 0.)
	computeCriticalDensity(U, cosmology; z = 0.)

Computes the critical density of the universe at a given redshift:
```math
	\rho_\text{c} = \dfrac{3 H^2(z)}{8 \pi G}
```

# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest 
- `z` [`Real`]: the redshift at which to compute the density 

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
@inline computeCriticalDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel; z::Real = 0.) = begin
	return _toPreferredUnits(U, 3. * hubbleParameter(U, cosmology, z) ^ 2 / 8π / U.G)
end

@inline computeCriticalDensity(cosmology::CosmologicalModel; z::Real = 0.) = computeCriticalDensity(UnitSys, cosmology; z = z)


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeMatterDensity(cosmology; z = 0.)
	computeMatterDensity(U, cosmology; z = 0.)

Computes the density of matter in the universe at a given redshift:
```math
	\rho_\text{m}(z) = \Omega_\text{m} \rho_{\text{c},0} (1 + z)^3 ,
```
where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)).

# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest 
- `z` [`Real`]: the redshift at which to compute the density 

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeMatterDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel; z::Real = 0.)
	return computeDensityToday(U, cosmology, cosmology.Ωm) * (1 + float(z)) ^ 3
end

function computeMatterDensity(cosmology::CosmologicalModel; z::Real = 0.)
	return computeMatterDensity(UnitSys, cosmology; z = z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeRadiationDensity(cosmology; z = 0.)
	computeRadiationDensity(U, cosmology; z = 0.)

Computes the density of radiation (photons and massless neutrinos) in the universe at a given redshift:
```math
	\rho_\text{r}(z) = \Omega_\text{r} \rho_{\text{c},0} (1 + z)^4 ,
```
where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)).


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`]: the redshift at which to compute the density 

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeRadiationDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel; z::Real = 0.)
	return computeDensityToday(U, cosmology, cosmology.Ωr) * (1 + float(z)) ^ 4
end

function computeRadiationDensity(cosmology::CosmologicalModel; z::Real = 0.)
	return computeRadiationDensity(UnitSys, cosmology; z = z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeCurvatureDensity(cosmology; z = 0.)
	computeCurvatureDensity(U, cosmology; z = 0.)

Computes the curvature density of the universe at a given redshift, i.e. the curvature term of the Friedmann equation written as a density:
```math
	\rho_k(z) = \Omega_k \rho_{\text{c},0} (1 + z)^2 ,
```
where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)); it is negative for a closed universe (``\Omega_k < 0``).


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`]: the redshift at which to compute the density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeCurvatureDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel; z::Real = 0.)
	return computeDensityToday(U, cosmology, cosmology.Ωk) * (1 + float(z)) ^ 2
end

function computeCurvatureDensity(cosmology::CosmologicalModel; z::Real = 0.)
	return computeCurvatureDensity(UnitSys, cosmology; z = z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeDarkEnergyDensity(cosmology; z = 0.)
	computeDarkEnergyDensity(U, cosmology; z = 0.)

Computes the density of dark energy in the universe at a given redshift:
```math
	\rho_\Lambda(z) = \Omega_\Lambda \rho_{\text{c},0} \, g_\Lambda(z) ,
```
where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)), and ``g_\Lambda(z) = \rho_\Lambda(z) / \rho_\Lambda(0)`` is 1 for a cosmological constant and ``(1 + z)^{3 (1 + w_0 + w_a)} \exp[-3 w_a z / (1 + z)]`` for the Chevallier-Polarski-Linder equation of state, ``w(a) = w_0 + w_a (1 - a)`` (see `Cosmos._darkEnergyDensityRatio`).


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`]: the redshift at which to compute the density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeDarkEnergyDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel; z::Real = 0.)
	return computeDensityToday(U, cosmology, cosmology.ΩΛ) * _darkEnergyDensityRatio(cosmology.cosmology, 1 / (1 + float(z)))
end

function computeDarkEnergyDensity(cosmology::CosmologicalModel; z::Real = 0.)
	return computeDarkEnergyDensity(UnitSys, cosmology; z = z)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeBaryonDensity(cosmology; z = 0.)
	computeBaryonDensity(U, cosmology; z = 0.)

Computes the density of baryons in the universe at a given redshift:
```math
	\rho_\text{b}(z) = \Omega_\text{b} \rho_{\text{c},0} (1 + z)^3 ,
```
where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)).


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`]: the redshift at which to compute the density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeBaryonDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel; z::Real = 0.)
	if cosmology.Ωb < 0
		throw(ArgumentError("Cannot compute the baryon density because the baryon fraction was not provided to the `CosmologicalModel`."))
	end
	return computeDensityToday(U, cosmology, cosmology.Ωb) * (1 + float(z)) ^ 3
end

function computeBaryonDensity(cosmology::CosmologicalModel; z::Real = 0.)
	return computeBaryonDensity(UnitSys, cosmology; z = z)
end



# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeDensityToday(U, cosmology, Ω)

Present-day density ``\Omega \rho_{\text{c},0}`` of a component with density parameter `Ω`, where ``\rho_{\text{c},0}`` is the present-day critical density (see [`computeCriticalDensity`](@ref)), in kg m⁻³.
It serves the densities of the components, which scale it with their own dependence on the redshift.
"""
@inline computeDensityToday(U::AbstractUnitSystem, cosmology::CosmologicalModel, Ω::Real) = Ω * computeCriticalDensity(U, cosmology; z = 0.)


@doc """
	_toPreferredUnits(U, ρ)

Express a density computed in the unit system `U` in S.I. units: `upreferred(ρ)` (kg m⁻³ with the default preferred units of `Unitful`) for `UnitSys`, and `ρ` itself, already in kg m⁻³, for `ɄnitSys`.
It serves all the density functions.
"""
@inline _toPreferredUnits(::UnitfullSystem, ρ::AbstractQuantity) = upreferred(ρ)
@inline _toPreferredUnits(::UnitlessSystem, ρ::Real) = ρ


# ----------------------------------------------------------------------------------------------- #
# 
