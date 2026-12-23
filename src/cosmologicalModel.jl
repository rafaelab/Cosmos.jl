export
	CosmologicalModel,
	CosmologyPlanck,
	isFlat,
	isOpen,
	isClosed,
	isWarm,
	isCold


# ----------------------------------------------------------------------------------------------- #
# 
@doc raw"""
	CosmologicalModel(cosmo; Ωb = -1, Tcmb = 2.7255, Nν = 3.04, z = nothing, integrator = QuadGKJL())
	CosmologicalModel{T}(cosmo; kwargs...)
	CosmologicalModel{T, C}(cosmo; kwargs...)
	CosmologicalModel{T}(model; integrator = QuadGKJL())
	CosmologicalModel(h, Ωm; kwargs...)
	CosmologicalModel(h, Ωm, Ωk; kwargs...)
	CosmologicalModel(h, Ωm, Ωk, Ωr; kwargs...)

General struct to hold a background cosmology of type `AbstractCosmology` ([`Cosmos.LCDMFlat`](@ref), [`Cosmos.LCDMOpen`](@ref), [`Cosmos.LCDMClosed`](@ref), [`Cosmos.WCDMFlat`](@ref), [`Cosmos.WCDMOpen`](@ref) or [`Cosmos.WCDMClosed`](@ref); see [`Cosmos.AbstractCosmology`](@ref)).
It exposes the relevant cosmological parameters and adds new ones.
It also stores tables of the conversions between redshifts and distance or time measures, in both directions (see [`ConversionInterpolation`](@ref)), and the present age of the Universe.
A model is immutable, but it is a mutable struct with constant fields, so that the distance and time measures, which store their model, hold a reference to it instead of a copy of its tables.
The equation of state of dark energy follows the Chevallier-Polarski-Linder parametrisation, ``w(a) = w_0 + w_a (1 - a)``.
The geometry (flat, open or closed) is a trait, [`Cosmos.getGeometry`](@ref), tested by [`isFlat`](@ref), [`isOpen`](@ref) and [`isClosed`](@ref).

The element type `T` is always that of the underlying cosmology.
`CosmologicalModel(h, Ωm, …)` uses the floating-point type of the promoted parameters and converts the cosmology to it; `CosmologicalModel{T}(cosmo)` converts it to `T`.
The constructors from parameters derive the dark-energy density parameter from the closure relation, ``\Omega_\Lambda = 1 - \Omega_k - \Omega_\text{m} - \Omega_\text{r}``, and choose the geometry from the sign of `Ωk`, with a cosmological constant (`LCDMFlat`, `LCDMOpen` or `LCDMClosed`); for the Chevallier-Polarski-Linder dark energy, pass a `WCDMFlat`, `WCDMOpen` or `WCDMClosed` to `CosmologicalModel(cosmo)`.
In `CosmologicalModel(h, Ωm)` and `CosmologicalModel(h, Ωm, Ωk)`, the radiation density parameter follows from the keywords `Tcmb` and `Nν`, for photons and massless neutrinos (see `Cosmos._radiationDensityParameter`); in the other constructors, `Tcmb` and `Nν` are only stored.
The integrals of the tables and of the present age are computed with Integrals.jl, with the algorithm given by the keyword `integrator`, which is not stored in the model.

`CosmologicalModel{T}(model)` and `convert(CosmologicalModel{T}, model)` change the element type of a model, keeping its parameters and redshift samples (keyword `z`), or return `model` itself if its element type is already `T`.
To a wider type (e.g. from `Float32` to `Float64`), the model is rebuilt, since its tables are not accurate enough for the new type; to a narrower type, its tables and age are rounded to `T` (see `Cosmos.convertTables`), which is faster and more accurate than rebuilding them in the narrower type.
Models whose cosmologies have the same type (e.g. two `LCDMFlat`) and different element types promote to the wider element type: `promote(model32, model64)` converts `model32` to `Float64`, rebuilding its tables.
`convert(T, model)` is not defined, because it would not return a `T`.

# Fields
- `cosmology` [`C`]: underlying background cosmology (concrete type, e.g. `LCDMFlat{T}`)
- `Ωb` [`T`]: baryon density parameter (set to -1 if unavailable)
- `Tcmb` [`T`]: CMB temperature at present time in kelvin (it determines `Ωr` only in the constructors `CosmologicalModel(h, Ωm)` and `CosmologicalModel(h, Ωm, Ωk)`)
- `Nν` [`T`]: effective number of neutrino species (it determines `Ωr` only in the constructors `CosmologicalModel(h, Ωm)` and `CosmologicalModel(h, Ωm, Ωk)`)
- `ageToday` [`T`]: age of the Universe at present time, in Gyr (see `Cosmos._ageAt`), returned by `ageOfUniverse(model)`
- `fromRedshift` [`ConversionsFromRedshift{I}`]: tabulated conversions `z -> distance/time` (fields: `comoving` and `lookback`), used by `ConversionInterpolation`
- `toRedshift` [`ConversionsToRedshift{I, T}`]: tabulated conversions `distance/time -> z` (fields: `comoving`, `luminosity`, `transverseComoving`, `angularDiameter`, `lookback`, and the redshift samples `redshiftSamples`)

The following properties are read from `cosmology` instead of being stored:
- `h` [`T`]: the dimensionless Hubble parameter
- `ΩΛ` [`T`]: the dark energy density parameter
- `Ωm` [`T`]: the matter density parameter
- `Ωr` [`T`]: the radiation density parameter
- `Ωk` [`T`]: the curvature density parameter (0 for flat cosmologies)
- `wEOSΛ` [`NTuple{2, T}`]: the parameters ``(w_0, w_a)`` of the equation of state of dark energy; ``(-1, 0)`` for ΛCDM

# Parameters
- `T`: element type, a concrete type equal to that of the parameters of `cosmology`
- `C`: concrete type of the background cosmology; `CosmologicalModel{T, C}(cosmo)` uses `typeof(cosmo)`, also when `C` is abstract
- `I`: type of the interpolation objects in `fromRedshift` and `toRedshift`

# Constructors
- `cosmo` [`AbstractCosmology`]: the underlying background cosmology
- `model` [`CosmologicalModel`]: a model to convert to the element type `T`
- `T` [`Type{<: Real}`]: the element type, a concrete type
- `h` [`Real`]: the dimensionless Hubble parameter
- `Ωm` [`Real`]: the matter density parameter
- `Ωk` [`Real`]: the curvature density parameter (default `0`)
- `Ωr` [`Real`]: the radiation density parameter (when omitted, it is computed from the keywords `Tcmb` and `Nν`)

# Keywords
- `Ωb` [`Real`]: baryon density parameter (default `-1`, i.e. unavailable)
- `Tcmb` [`Real` or `Temperature`]: CMB temperature at present time, in kelvin if a `Real` (default `2.7255`, `T_CMB` of Cosmonstants.jl)
- `Nν` [`Real`]: effective number of neutrino species (default `3.04`)
- `z` [`AbstractVector` or `Nothing`]: redshift samples of the tables (default `nothing`, i.e. `prepareRedshiftSamples(T)`, from `-0.9` to `10⁴`); at least two distinct values greater than -1; the tables cover the range of the samples (for the inverses of the angular-diameter and luminosity distances, only the part on which they increase), and a measure computed at the first or last sample may fall outside the table by rounding
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl for the integrals of the tables and of the present age (default `QuadGKJL()`); `CosmologicalModel{T}(model)` uses it only when the model is rebuilt in a wider type

# Exceptions
- `DomainError` from `CosmologicalModel(h, Ωm)` and `CosmologicalModel(h, Ωm, Ωk)` if `h` is not finite and positive, or if `Tcmb` or `Nν` is not finite and non-negative
- `ArgumentError` from `CosmologicalModel{T}` (and `CosmologyPlanck(; T)`) if `T` is not a concrete type, and from `CosmologicalModel{T, C}(cosmo)` if `T` differs from the element type of `cosmo`
- `ArgumentError` from `convert(M, model)` if the cosmology of `model` cannot have the type required by `M` (e.g. converting a flat model to a `CosmologicalModel{Float64, Cosmos.LCDMOpen{Float64}}`)
- `ArgumentError` if the keyword `z` has fewer than two distinct values greater than -1

# Example
```julia
# define parameters
Tcmb = 2.7255
h = 0.69
ΩΛ = 0.7099
Ωk = 0.
Ωm = 0.29
Ωr = 1. - ΩΛ - Ωk - Ωm
Nν = 3.04

# some constructors
cosmo1 = CosmologicalModel(Cosmos.LCDMFlat(h, Ωm, Ωr, ΩΛ); Nν = Nν, Tcmb = Tcmb)
cosmo2 = CosmologicalModel(h, Ωm; Tcmb = Tcmb, Nν = Nν) # flat; Ωr from Tcmb and Nν
cosmo3 = CosmologicalModel(h, Ωm, Ωk; Tcmb = Tcmb, Nν = Nν) # possibly curved; Ωr from Tcmb and Nν
cosmo4 = CosmologicalModel(h, Ωm, Ωk, Ωr; Tcmb = Tcmb, Nν = Nν) # possibly curved; Ωr given explicitly
cosmo5 = CosmologicalModel{Float32}(cosmo1) # the same model in single precision
cosmo6 = CosmologicalModel(Cosmos.WCDMFlat(h, Ωm, Ωr, ΩΛ, -0.9, 0.1)) # flat, with w(a) = -0.9 + 0.1 (1 - a)
```

# Reference
	"Accelerating Universes with Scaling Dark Matter"
	M. Chevallier and D. Polarski
	International Journal of Modern Physics D 10 (2001) 213.
	https://arxiv.org/abs/gr-qc/0009008
	https://doi.org/10.1142/S0218271801000822
	"Exploring the Expansion History of the Universe"
	E. Linder
	Physical Review Letters 90 (2003) 091301.
	https://doi.org/10.1103/PhysRevLett.90.091301
"""
mutable struct CosmologicalModel{T <: Real, C <: AbstractCosmology, I}
	const cosmology::C
	const Ωb::T
	const Tcmb::T
	const Nν::T
	const ageToday::T
	const fromRedshift::ConversionsFromRedshift{I}
	const toRedshift::ConversionsToRedshift{I, T}

	CosmologicalModel(cosmo::C, Ωb::T, Tcmb::T, Nν::T, ageToday::T, fromRedshift::ConversionsFromRedshift{I}, toRedshift::ConversionsToRedshift{I, T}) where {T <: Real, C <: AbstractCosmology{T}, I} = new{T, C, I}(cosmo, Ωb, Tcmb, Nν, ageToday, fromRedshift, toRedshift)
end

CosmologicalModel(cosmo::AbstractCosmology{T}; Ωb::Real = -1., Tcmb::Union{Real, Temperature} = ɄnitSys.T_CMB, Nν::Real = 3.04, z::Maybe{AbstractVector} = nothing, integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = begin
	fromRedshift, toRedshift = buildConversionTables(cosmo, isnothing(z) ? prepareRedshiftSamples(T) : z, T, integrator)
	ageToday = T(ustrip(u"Gyr", _ageAt(cosmo, zero(T), integrator)))
	return CosmologicalModel(cosmo, T(Ωb), T(unitifyQuantity(ɄnitSys, Tcmb, u"K")), T(Nν), ageToday, fromRedshift, toRedshift)
end

CosmologicalModel{T, C}(cosmo::C; args...) where {T <: Real, C <: AbstractCosmology} = begin
	eltype(cosmo) == T || throw(ArgumentError("The element type $(T) of the model differs from that of the cosmology, $(eltype(cosmo))."))
	return CosmologicalModel(cosmo; args...)
end

CosmologicalModel{T}(cosmo::AbstractCosmology; args...) where {T <: Real} = CosmologicalModel(_convertCosmology(T, cosmo); args...)

CosmologicalModel{T}(model::CosmologicalModel{T}; integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T <: Real} = model

CosmologicalModel{T}(model::CosmologicalModel{S}; integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T <: Real, S} = begin
	cosmo = _convertCosmology(T, getfield(model, :cosmology))
	promote_type(T, S) == S || return CosmologicalModel(cosmo; Ωb = model.Ωb, Tcmb = model.Tcmb, Nν = model.Nν, z = model.toRedshift.redshiftSamples, integrator = integrator)
	return CosmologicalModel(cosmo, T(model.Ωb), T(model.Tcmb), T(model.Nν), T(model.ageToday), convertTables(T, model.fromRedshift), convertTables(T, model.toRedshift))
end

CosmologicalModel(h::Real, Ωm::Real, Ωk::Real = 0; Tcmb::Union{Real, Temperature} = ɄnitSys.T_CMB, Nν::Real = 3.04, args...) = begin
	Ωr = _radiationDensityParameter(h, unitifyQuantity(ɄnitSys, Tcmb, u"K"), Nν)
	return CosmologicalModel{float(promote_type(typeof(h), typeof(Ωm), typeof(Ωk)))}(_buildCosmology(h, Ωm, Ωk, Ωr); Tcmb = Tcmb, Nν = Nν, args...)
end

CosmologicalModel(h::Real, Ωm::Real, Ωk::Real, Ωr::Real; args...) = CosmologicalModel{float(promote_type(typeof(h), typeof(Ωm), typeof(Ωk), typeof(Ωr)))}(_buildCosmology(h, Ωm, Ωk, Ωr); args...)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getproperty(cosmology, name)

Property access for `CosmologicalModel`.
The properties `h`, `ΩΛ`, `Ωm`, `Ωr`, `Ωk` and `wEOSΛ` are not stored; they are read from the underlying `cosmology` field to avoid data duplication.
Accessing them in a tight loop is fine; for absolute maximum performance use `cosmology.cosmology.h` etc. to bypass dispatch.
"""
function Base.getproperty(cosmology::CosmologicalModel{T, C}, name::Symbol) where {T, C}
	c = getfield(cosmology, :cosmology)
	if name === :h || name === :ΩΛ || name === :Ωm || name === :Ωr
		return getfield(c, name)
	elseif name === :Ωk
		return _curvatureParameter(c)
	elseif name === :wEOSΛ
		return C <: Union{WCDMFlat, WCDMOpen, WCDMClosed} ? (c.w0, c.wa) : (-one(T), zero(T))
	else
		return getfield(cosmology, name)
	end
end

@inline Base.propertynames(::CosmologicalModel) = (:cosmology, :Ωb, :Tcmb, :Nν, :ageToday, :fromRedshift, :toRedshift, :h, :ΩΛ, :Ωm, :Ωr, :Ωk, :wEOSΛ)




# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	CosmologyPlanck(; T = Float64, integrator = QuadGKJL())

Convenience constructor for the Planck 2018 cosmological parameters (TT,TE,EE+lowE+lensing).
The model is a flat ΛCDM cosmology (`Cosmos.LCDMFlat`) with `h = 0.69` and `Ωm = 0.29`, the former defaults of Cosmology.jl, the radiation density parameter from `Tcmb = 2.7255` K and `Nν = 3.04` (see `Cosmos._radiationDensityParameter`), `ΩΛ` from the closure relation, and `Ωb = 0.023`.

# Keywords
- `T` [`Type{<: Real}`]: the element type, a concrete type (default `Float64`)
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl for the integrals of the tables and of the present age (default `QuadGKJL()`)

# Reference
	"Planck 2018 results. VI. Cosmological parameters"
	Planck Collaboration
	Astronomy and Astrophysics 641 (2020) A6
	arXiv:1807.06209
	doi:10.1051/0004-6361/201833910
	bibkey: planck2020a
"""
function CosmologyPlanck(; T::Type = Float64, integrator::AbstractIntegralAlgorithm = QuadGKJL())
	cosmo = _buildCosmology(0.69, 0.29, 0, _radiationDensityParameter(0.69, ɄnitSys.T_CMB, 3.04))
	return CosmologicalModel{T}(cosmo; Ωb = 0.023, Tcmb = ɄnitSys.T_CMB, Nν = 3.04, integrator = integrator)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	isFlat(cosmology)

Determine whether a `CosmologicalModel` or a background cosmology has a flat geometry.
It tests the geometry trait (see [`Cosmos.getGeometry`](@ref)).

# Input
- `cosmology` [`CosmologicalModel` or `AbstractCosmology`]: the cosmological model or the background cosmology
"""
@inline isFlat(cosmology::Union{CosmologicalModel, AbstractCosmology}) = getGeometry(cosmology) isa GeometryFlat


@doc """
	isOpen(cosmology)

Determine whether a `CosmologicalModel` or a background cosmology has an open geometry.
It tests the geometry trait (see [`Cosmos.getGeometry`](@ref)).

# Input
- `cosmology` [`CosmologicalModel` or `AbstractCosmology`]: the cosmological model or the background cosmology
"""
@inline isOpen(cosmology::Union{CosmologicalModel, AbstractCosmology}) = getGeometry(cosmology) isa GeometryOpen


@doc """
	isClosed(cosmology)

Determine whether a `CosmologicalModel` or a background cosmology has a closed geometry.
It tests the geometry trait (see [`Cosmos.getGeometry`](@ref)).

# Input
- `cosmology` [`CosmologicalModel` or `AbstractCosmology`]: the cosmological model or the background cosmology
"""
@inline isClosed(cosmology::Union{CosmologicalModel, AbstractCosmology}) = getGeometry(cosmology) isa GeometryClosed


getGeometry(::Type{<: CosmologicalModel{T, C}}) where {T, C} = getGeometry(C)
getGeometry(cosmology::CosmologicalModel) = getGeometry(typeof(cosmology))


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	isCold(cosmology)

Determine whether the underlying cosmology of a `CosmologicalModel` has a ΛCDM type (`LCDMFlat`, `LCDMOpen` or `LCDMClosed`), whose dark energy is a cosmological constant.
The test is on the type only: a wCDM cosmology with `(w0, wa) = (-1, 0)` is not cold.
Despite the name, this does not refer to the dark matter, which is cold in all models.

# Input
- `cosmology` [`CosmologicalModel`]: the cosmological model
"""
@inline isCold(::CosmologicalModel{T, C}) where {T, C} = C <: Union{LCDMFlat, LCDMOpen, LCDMClosed}


@doc """
	isWarm(cosmology)

Determine whether the underlying cosmology of a `CosmologicalModel` has a wCDM type (`WCDMFlat`, `WCDMOpen` or `WCDMClosed`), whose dark energy follows the Chevallier-Polarski-Linder equation of state with free `w0` and `wa`.
The test is on the type only: it is `false` for ΛCDM cosmologies, although their dark energy corresponds to `(w0, wa) = (-1, 0)`, and `true` for a wCDM cosmology with these values.
Despite the name, this does not refer to warm dark matter.

# Input
- `cosmology` [`CosmologicalModel`]: the cosmological model
"""
@inline isWarm(cosmology::CosmologicalModel{T, C}) where {T, C} = C <: Union{WCDMFlat, WCDMOpen, WCDMClosed}


# ----------------------------------------------------------------------------------------------- #
# 
@inline Base.eltype(::CosmologicalModel{T}) where {T} = T

Base.:(==)(cosmol1::CosmologicalModel, cosmol2::CosmologicalModel) = begin
	return getfield(cosmol1, :cosmology) == getfield(cosmol2, :cosmology) && cosmol1.Ωb == cosmol2.Ωb && cosmol1.Nν == cosmol2.Nν
end

Base.convert(::Type{M}, model::CosmologicalModel) where {T, M <: CosmologicalModel{T}} = begin
	model isa M && return model
	converted = CosmologicalModel{T}(model)
	converted isa M || throw(ArgumentError("A model of type $(typeof(model)) cannot be converted to $(M), because the types of their cosmologies differ."))
	return converted
end

# models promote only if their cosmologies have the same type, up to the element type
for (; name) ∈ cosmologyTypes
	@eval Base.promote_rule(::Type{CosmologicalModel{T₁, $(name){T₁}, I₁}}, ::Type{CosmologicalModel{T₂, $(name){T₂}, I₂}}) where {T₁, T₂, I₁, I₂} = CosmologicalModel{promote_type(T₁, T₂), $(name){promote_type(T₁, T₂)}}
end


# ----------------------------------------------------------------------------------------------- #
# 
