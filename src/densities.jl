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
	\rho_\text{m} = \Omega_\text{m} \rho_\text{c}
```

# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest 
- `z` [`Real`]: the redshift at which to compute the density 

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeMatterDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel; z::Real = 0.)
	ρc = computeCriticalDensity(U, cosmology; z = z)
	return _toPreferredUnits(U, cosmology.Ωm * ρc)
end

computeMatterDensity(cosmology::CosmologicalModel; z::Real = 0.) = computeMatterDensity(UnitSys, cosmology; z = z)


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeRadiationDensity(cosmology; z = 0.)
	computeRadiationDensity(U, cosmology; z = 0.)

Computes the density of radiation in the universe at a given redshift:
```math
	\rho_\text{r} =\Omega_\text{r} \rho_\text{c}
```


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`]: the redshift at which to compute the density 

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeRadiationDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel; z::Real = 0.)
	ρc = computeCriticalDensity(U, cosmology; z = z)
	return _toPreferredUnits(U, cosmology.Ωr * ρc)
end

computeRadiationDensity(cosmology::CosmologicalModel; z::Real = 0.) = computeRadiationDensity(UnitSys, cosmology; z = z)

# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeCurvatureDensity(cosmology; z = 0.)
	computeCurvatureDensity(U, cosmology; z = 0.)

Computes the curvature density of the universe at a given redshift:
```math
	\rho_\text{k} =\Omega_\text{k} \rho_\text{c}
```


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`]: the redshift at which to compute the density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeCurvatureDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel; z::Real = 0.)
	ρc = computeCriticalDensity(U, cosmology; z = z)
	return _toPreferredUnits(U, cosmology.Ωk * ρc)
end

computeCurvatureDensity(cosmology::CosmologicalModel; z::Real = 0.) = computeCurvatureDensity(UnitSys, cosmology; z = z)

# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeDarkEnergyDensity(cosmology; z = 0.)
	computeDarkEnergyDensity(U, cosmology; z = 0.)

Computes the density of dark energy in the universe at a given redshift:
```math
	\rho_\Lambda =\Omega_\Lambda \rho_\text{c}
```


# Input 
- `U` [`AbstractUnitSystem`]: the unit system of the result, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model of interest
- `z` [`Real`]: the redshift at which to compute the density

# Output
- `Real`: the density in kg m⁻³, for `ɄnitSys`
- `Quantity`: the density in kg m⁻³, for `UnitSys`
"""
function computeDarkEnergyDensity(U::AbstractUnitSystem, cosmology::CosmologicalModel; z::Real = 0.)
	ρc = computeCriticalDensity(U, cosmology; z = z)
	return _toPreferredUnits(U, cosmology.ΩΛ * ρc)
end

computeDarkEnergyDensity(cosmology::CosmologicalModel; z::Real = 0.) = computeDarkEnergyDensity(UnitSys, cosmology; z = z)

# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	computeBaryonDensity(cosmology; z = 0.)
	computeBaryonDensity(U, cosmology; z = 0.)

Computes the density of baryons in the universe at a given redshift:
```math
	\rho_\text{b} =\Omega_\text{b} \rho_\text{c}
```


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
	ρc = computeCriticalDensity(U, cosmology; z = z)
	return _toPreferredUnits(U, cosmology.Ωb * ρc)
end

computeBaryonDensity(cosmology::CosmologicalModel; z::Real = 0.) = computeBaryonDensity(UnitSys, cosmology; z = z)


@doc """
	_toPreferredUnits(U, ρ)

Express a density computed in the unit system `U` in S.I. units: `upreferred(ρ)` (kg m⁻³ with the default preferred units of `Unitful`) for `UnitSys`, and `ρ` itself, already in kg m⁻³, for `ɄnitSys`.
It serves all the density functions.
"""
@inline _toPreferredUnits(::UnitfullSystem, ρ::AbstractQuantity) = upreferred(ρ)
@inline _toPreferredUnits(::UnitlessSystem, ρ::Real) = ρ


# ----------------------------------------------------------------------------------------------- #
# 
