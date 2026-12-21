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
	CosmologicalModel(cosmo; Ωb = -1, Tcmb = 2.7255, Nν = 3, z = nothing)
	CosmologicalModel{T}(cosmo; kwargs...)
	CosmologicalModel{T, C}(cosmo; kwargs...)
	CosmologicalModel{T}(model)
	CosmologicalModel(h, Ωm; kwargs...)
	CosmologicalModel(h, Ωm, Ωk; kwargs...)
	CosmologicalModel(h, Ωm, Ωk, Ωr; kwargs...)

General struct to hold a `Cosmology.jl` object of type `AbstractCosmology`.
It exposes the relevant cosmological parameters and adds new ones.
It also stores tables of the conversions between redshifts and distance or time measures, in both directions (see [`ConversionInterpolation`](@ref)), and the present age of the Universe.
A model is immutable, but it is a mutable struct with constant fields, so that the distance and time measures, which store their model, hold a reference to it instead of a copy of its tables.
The equation of state of dark energy follows the Chevallier-Polarski-Linder parametrisation, ``w(a) = w_0 + w_a (1 - a)``.

The element type `T` is always that of the underlying cosmology.
`CosmologicalModel(h, Ωm, …)` uses the floating-point type of the promoted parameters and converts the `Cosmology.jl` object to it; `CosmologicalModel{T}(cosmo)` converts it to `T`.

`CosmologicalModel{T}(model)` and `convert(CosmologicalModel{T}, model)` change the element type of a model, keeping its parameters and redshift samples (keyword `z`), or return `model` itself if its element type is already `T`.
To a wider type (e.g. from `Float32` to `Float64`), the model is rebuilt, since its tables are not accurate enough for the new type; to a narrower type, its tables and age are rounded to `T` (see `Cosmos.convertTables`), which is faster and more accurate than rebuilding them in the narrower type.
Models whose cosmologies have the same type (e.g. two `FlatLCDM`) and different element types promote to the wider element type: `promote(model32, model64)` converts `model32` to `Float64`, rebuilding its tables.
`convert(T, model)` is not defined, because it would not return a `T`.

# Fields
- `cosmology` [`C`]: underlying `Cosmology.jl` object (concrete type, e.g. `FlatLCDM{T}`)
- `Ωb` [`T`]: baryon density parameter (set to -1 if unavailable)
- `Tcmb` [`T`]: CMB temperature at present time in kelvin (stored only; it does not affect `Ωr`)
- `Nν` [`T`]: effective number of neutrino species (stored only; it does not affect `Ωr`)
- `ageToday` [`T`]: age of the Universe at present time, in Gyr (`Cosmology.age(cosmology, 0)`), returned by `ageOfUniverse(model)`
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
- `C`: concrete type of the `Cosmology.jl` object; `CosmologicalModel{T, C}(cosmo)` uses `typeof(cosmo)`, also when `C` is abstract
- `I`: type of the interpolation objects in `fromRedshift` and `toRedshift`

# Constructors
- `cosmo` [`AbstractCosmology`]: the underlying `Cosmology.jl` object
- `model` [`CosmologicalModel`]: a model to convert to the element type `T`
- `T` [`Type{<: Real}`]: the element type, a concrete type
- `h` [`Real`]: the dimensionless Hubble parameter
- `Ωm` [`Real`]: the matter density parameter
- `Ωk` [`Real`]: the curvature density parameter (default `0`)
- `Ωr` [`Real`]: the radiation density parameter (when omitted, `Cosmology.cosmology` computes it from its own defaults `Tcmb = 2.7255` K and `Neff = 3.04`)

# Keywords
- `Ωb` [`Real`]: baryon density parameter (default `-1`, i.e. unavailable)
- `Tcmb` [`Real` or `Temperature`]: CMB temperature at present time, in kelvin if a `Real` (default `2.7255`)
- `Nν` [`Real`]: effective number of neutrino species (default `3`)
- `z` [`AbstractVector` or `Nothing`]: redshift samples of the tables (default `nothing`, i.e. `prepareRedshiftSamples(T)`, from `-0.9` to `10⁴`); at least two distinct values greater than -1; the tables cover the range of the samples (for the inverses of the angular-diameter and luminosity distances, only the part on which they increase), and a measure computed at the first or last sample may fall outside the table by rounding

# Exceptions
- `ArgumentError` from `CosmologicalModel{T}` and `CosmologicalModel{T, C}` if `T` is not a concrete type (this applies also to `CosmologyPlanck(; T)`), and from `CosmologicalModel{T, C}(cosmo)` if `T` differs from the element type of `cosmo`
- `ArgumentError` from `convert(M, model)` if the cosmology of `model` cannot have the type required by `M` (e.g. converting a flat model to a `CosmologicalModel{Float64, OpenLCDM{Float64}}`)
- `ArgumentError` if the keyword `z` has fewer than two distinct values greater than -1

# Example
```julia
import Cosmology

# define parameters
Tcmb = 2.7255
h = 0.69
ΩΛ = 0.7099
Ωk = 0.
Ωm = 0.29
Ωr = 1. - ΩΛ - Ωk - Ωm
Nν = 3.04

# some constructors
cosmo1 = CosmologicalModel(Cosmology.FlatLCDM{Float64}(h, ΩΛ, Ωm, Ωr); Nν = Nν, Tcmb = Tcmb)
cosmo2 = CosmologicalModel(h, Ωm; Tcmb = Tcmb, Nν = Nν) # flat; Ωr from the defaults of Cosmology.jl
cosmo3 = CosmologicalModel(h, Ωm, Ωk; Tcmb = Tcmb, Nν = Nν) # possibly curved; Ωr from the defaults of Cosmology.jl
cosmo4 = CosmologicalModel(h, Ωm, Ωk, Ωr; Tcmb = Tcmb, Nν = Nν) # possibly curved; Ωr given explicitly
cosmo5 = CosmologicalModel{Float32}(cosmo1) # the same model in single precision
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

	CosmologicalModel(cosmo::AbstractCosmology; Ωb::Real = -1., Tcmb::Union{Real, Temperature} = 2.7255, Nν::Real = 3., z::Maybe{AbstractVector} = nothing) = begin
		T = _elementType(cosmo)
		zSamples = isnothing(z) ? prepareRedshiftSamples(T) : convert(Vector{T}, z)
		fromRedshift, toRedshift = buildConversionTables(cosmo, zSamples, T)
		ageToday = T(ustrip(u"Gyr", Cosmology.age(cosmo, _doublePrecision(zero(T)))))
		return new{T, typeof(cosmo), _interpolationType(toRedshift)}(cosmo, T(Ωb), T(unitifyQuantity(ɄnitSys, Tcmb, u"K")), T(Nν), ageToday, fromRedshift, toRedshift)
	end

	CosmologicalModel(cosmo::C, Ωb::T, Tcmb::T, Nν::T, ageToday::T, fromRedshift::ConversionsFromRedshift{I}, toRedshift::ConversionsToRedshift{I, T}) where {T <: Real, C <: AbstractCosmology, I} = begin
		_elementType(cosmo) == T || throw(ArgumentError("The element type $(T) of the model differs from that of the cosmology, $(_elementType(cosmo))."))
		return new{T, C, I}(cosmo, Ωb, Tcmb, Nν, ageToday, fromRedshift, toRedshift)
	end
end

CosmologicalModel{T, C}(cosmo::C; args...) where {T <: Real, C <: AbstractCosmology} = begin
	isconcretetype(T) || throw(ArgumentError("The element type $(T) of the model is not a concrete type; use a concrete type such as Float64."))
	_elementType(cosmo) == T || throw(ArgumentError("The element type $(T) of the model differs from that of the cosmology, $(_elementType(cosmo))."))
	return CosmologicalModel(cosmo; args...)
end

CosmologicalModel{T}(cosmo::AbstractCosmology; args...) where {T <: Real} = begin
	isconcretetype(T) || throw(ArgumentError("The element type $(T) of the model is not a concrete type; use a concrete type such as Float64."))
	return CosmologicalModel(_convertCosmology(T, cosmo); args...)
end

CosmologicalModel{T}(model::CosmologicalModel{T}) where {T <: Real} = model

CosmologicalModel{T}(model::CosmologicalModel{S}) where {T <: Real, S} = begin
	isconcretetype(T) || throw(ArgumentError("The element type $(T) of the model is not a concrete type; use a concrete type such as Float64."))
	cosmo = _convertCosmology(T, getfield(model, :cosmology))
	promote_type(T, S) == S || return CosmologicalModel(cosmo; Ωb = model.Ωb, Tcmb = model.Tcmb, Nν = model.Nν, z = model.toRedshift.redshiftSamples)
	return CosmologicalModel(cosmo, T(model.Ωb), T(model.Tcmb), T(model.Nν), T(model.ageToday), convertTables(T, model.fromRedshift), convertTables(T, model.toRedshift))
end

CosmologicalModel(h::Real, Ωm::Real; args...) = begin
	cosmo = Cosmology.cosmology(h = h, OmegaM = Ωm)
	return CosmologicalModel{float(promote_type(typeof(h), typeof(Ωm)))}(cosmo; args...)
end

CosmologicalModel(h::Real, Ωm::Real, Ωk::Real; args...) = begin
	cosmo = Cosmology.cosmology(h = h, OmegaM = Ωm, OmegaK = Ωk)
	return CosmologicalModel{float(promote_type(typeof(h), typeof(Ωm), typeof(Ωk)))}(cosmo; args...)
end

CosmologicalModel(h::Real, Ωm::Real, Ωk::Real, Ωr::Real; args...) = begin
	cosmo = Cosmology.cosmology(h = h, OmegaM = Ωm, OmegaK = Ωk, OmegaR = Ωr)
	return CosmologicalModel{float(promote_type(typeof(h), typeof(Ωm), typeof(Ωk), typeof(Ωr)))}(cosmo; args...)
end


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
	if name === :h
		return c.h
	elseif name === :ΩΛ
		return c.Ω_Λ
	elseif name === :Ωm
		return c.Ω_m
	elseif name === :Ωr
		return c.Ω_r
	elseif name === :Ωk
		return C <: Union{Cosmology.AbstractClosedCosmology, Cosmology.AbstractOpenCosmology} ? c.Ω_k : zero(T)
	elseif name === :wEOSΛ
		return C <: Union{FlatWCDM, OpenWCDM, ClosedWCDM} ? (T(c.w0), T(c.wa)) : (-one(T), zero(T))
	else
		return getfield(cosmology, name)
	end
end

@inline Base.propertynames(::CosmologicalModel) = (:cosmology, :Ωb, :Tcmb, :Nν, :ageToday, :fromRedshift, :toRedshift, :h, :ΩΛ, :Ωm, :Ωr, :Ωk, :wEOSΛ)




# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	CosmologyPlanck()

Convenience constructor for the Planck 2018 cosmological parameters (TT,TE,EE+lowE+lensing).

# Reference
	"Planck 2018 results. VI. Cosmological parameters"
	Planck Collaboration
	Astronomy and Astrophysics 641 (2020) A6
	arXiv:1807.06209
	doi:10.1051/0004-6361/201833910
	bibkey: planck2020a
"""
function CosmologyPlanck(; T::Type = Float64)
	c0 = Cosmology.cosmology()
	cosmo = Cosmology.FlatLCDM{T}(T(c0.h), T(c0.Ω_Λ), T(c0.Ω_m), T(c0.Ω_r))
	return CosmologicalModel{T, typeof(cosmo)}(cosmo; Ωb = T(0.023), Nν = T(3.04), Tcmb = T(2.7255))
end



# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	isFlat(cosmology)

Determine whether a `CosmologicalModel` has a flat geometry.

# Input
- `cosmology` [`CosmologicalModel`]: the cosmological model
"""
@inline isFlat(cosmology::CosmologicalModel) = cosmology.cosmology isa Cosmology.AbstractFlatCosmology


@doc """
	isOpen(cosmology)	

Determine whether a `CosmologicalModel` has an open geometry.

# Input
- `cosmology` [`CosmologicalModel`]: the cosmological model
"""
@inline isOpen(cosmology::CosmologicalModel) = cosmology.cosmology isa Cosmology.AbstractOpenCosmology


@doc """
	isClosed(cosmology)

Determine whether a `CosmologicalModel` has a closed geometry.

# Input
- `cosmology` [`CosmologicalModel`]: the cosmological model
"""
@inline isClosed(cosmology::CosmologicalModel) = cosmology.cosmology isa Cosmology.AbstractClosedCosmology


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	isCold(cosmology)

Determine whether the underlying cosmology of a `CosmologicalModel` has a ΛCDM type (`FlatLCDM`, `OpenLCDM` or `ClosedLCDM`), whose dark energy is a cosmological constant.
The test is on the type only: a wCDM cosmology with `(w0, wa) = (-1, 0)` is not cold.
Despite the name, this does not refer to the dark matter, which is cold in all models.

# Input
- `cosmology` [`CosmologicalModel`]: the cosmological model
"""
@inline isCold(::CosmologicalModel{T, C}) where {T, C} = C <: Union{Cosmology.FlatLCDM, Cosmology.OpenLCDM, Cosmology.ClosedLCDM}


@doc """
	isWarm(cosmology)

Determine whether the underlying cosmology of a `CosmologicalModel` has a wCDM type (`FlatWCDM`, `OpenWCDM` or `ClosedWCDM`), whose dark energy follows the Chevallier-Polarski-Linder equation of state with free `w0` and `wa`.
The test is on the type only: it is `false` for ΛCDM cosmologies, although their dark energy corresponds to `(w0, wa) = (-1, 0)`, and `true` for a wCDM cosmology with these values.
Despite the name, this does not refer to warm dark matter.

# Input
- `cosmology` [`CosmologicalModel`]: the cosmological model
"""
@inline isWarm(cosmology::CosmologicalModel{T, C}) where {T, C} = C <: Union{Cosmology.FlatWCDM, Cosmology.OpenWCDM, Cosmology.ClosedWCDM}


# ----------------------------------------------------------------------------------------------- #
# 
@inline Base.eltype(::CosmologicalModel{T}) where {T} = T

Base.:(==)(cosmol1::CosmologicalModel, cosmol2::CosmologicalModel) = begin
	return getfield(cosmol1, :cosmology) == getfield(cosmol2, :cosmology) && cosmol1.Ωb == cosmol2.Ωb && cosmol1.Nν == cosmol2.Nν && cosmol1.wEOSΛ == cosmol2.wEOSΛ
end

Base.convert(::Type{M}, model::CosmologicalModel) where {T, M <: CosmologicalModel{T}} = begin
	model isa M && return model
	converted = CosmologicalModel{T}(model)
	converted isa M || throw(ArgumentError("A model of type $(typeof(model)) cannot be converted to $(M), because the types of their cosmologies differ."))
	return converted
end

# models promote only if their cosmologies have the same type, up to the element type
for C ∈ (:FlatLCDM, :OpenLCDM, :ClosedLCDM, :FlatWCDM, :OpenWCDM, :ClosedWCDM)
	@eval Base.promote_rule(::Type{CosmologicalModel{T₁, $(C){T₁}, I₁}}, ::Type{CosmologicalModel{T₂, $(C){T₂}, I₂}}) where {T₁, T₂, I₁, I₂} = CosmologicalModel{promote_type(T₁, T₂), $(C){promote_type(T₁, T₂)}}
end


# ----------------------------------------------------------------------------------------------- #
# 
