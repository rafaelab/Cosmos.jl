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
	CosmologicalModel{C, T}(cosmo; kwargs...)
	CosmologicalModel(h, Ωm; kwargs...)
	CosmologicalModel(h, Ωm, Ωk; kwargs...)
	CosmologicalModel(h, Ωm, Ωk, Ωr; kwargs...)

General struct to hold a `Cosmology.jl` object of type `AbstractCosmology`.
It exposes the relevant cosmological parameters and adds new ones.
It also stores the tabulated inverse conversions (distance or time to redshift) used by `Redshift` and `ScaleFactor`; the forward conversions are computed directly from `cosmology` by the distance and time measures.
The equation of state of dark energy follows the Chevallier-Polarski-Linder parametrisation, ``w(a) = w_0 + w_a (1 - a)``.

The element type `T` is always that of the underlying cosmology.
`CosmologicalModel(h, Ωm, …)` uses the floating-point type of the promoted parameters and converts the `Cosmology.jl` object to it.

# Fields
- `cosmology` [`C`]: underlying `Cosmology.jl` object (concrete type, e.g. `FlatLCDM{T}`)
- `Ωb` [`T`]: baryon density parameter (set to -1 if unavailable)
- `Tcmb` [`T`]: CMB temperature at present time in kelvin (stored only; it does not affect `Ωr`)
- `Nν` [`T`]: effective number of neutrino species (stored only; it does not affect `Ωr`)
- `toRedshift` [`ConversionsToRedshift{I, T}`]: tabulated inverse conversions `distance/time -> z` (fields: `comoving`, `lightTravel`, `luminosity`, `transverseComoving`, `angularDiameter`, `lookback`, `conformal`)

The following properties are read from `cosmology` instead of being stored:
- `h` [`T`]: the dimensionless Hubble parameter
- `ΩΛ` [`T`]: the dark energy density parameter
- `Ωm` [`T`]: the matter density parameter
- `Ωr` [`T`]: the radiation density parameter
- `Ωk` [`T`]: the curvature density parameter (0 for flat cosmologies)
- `wEOSΛ` [`NTuple{2, T}`]: the parameters ``(w_0, w_a)`` of the equation of state of dark energy; ``(-1, 0)`` for ΛCDM

# Parameters
- `C`: concrete type of the `Cosmology.jl` object; `CosmologicalModel{C, T}(cosmo)` uses `typeof(cosmo)`, also when `C` is abstract
- `T`: element type, a concrete type equal to `eltype(cosmology)`
- `I`: type of the interpolation objects in `toRedshift`

# Constructors
- `cosmo` [`AbstractCosmology`]: the underlying `Cosmology.jl` object
- `h` [`Real`]: the dimensionless Hubble parameter
- `Ωm` [`Real`]: the matter density parameter
- `Ωk` [`Real`]: the curvature density parameter (default `0`)
- `Ωr` [`Real`]: the radiation density parameter (when omitted, `Cosmology.cosmology` computes it from its own defaults `Tcmb = 2.7255` K and `Neff = 3.04`)

# Keywords
- `Ωb` [`Real`]: baryon density parameter (default `-1`, i.e. unavailable)
- `Tcmb` [`Real`]: CMB temperature at present time in kelvin (default `2.7255`)
- `Nν` [`Real`]: effective number of neutrino species (default `3`)
- `z` [`AbstractVector` or `Nothing`]: redshift samples of the inverse tables (default `nothing`, i.e. `prepareRedshiftSamples(T)`)

# Exceptions
- `ArgumentError` from `CosmologicalModel{C, T}(cosmo)` if `T` is not a concrete type or `T ≠ eltype(cosmo)`; this applies also to `CosmologyPlanck(; T)` and `convert(T, model)`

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

# To do
- Consider taking `Unitful` quantities.
"""
struct CosmologicalModel{C <: AbstractCosmology, T <: Real, I}
	cosmology::C
	Ωb::T
	Tcmb::T
	Nν::T
	toRedshift::ConversionsToRedshift{I, T}

	CosmologicalModel(cosmo::AbstractCosmology; Ωb::Real = -1., Tcmb::Real = 2.7255, Nν::Real = 3., z::Maybe{AbstractVector} = nothing) = begin
		T = eltype(cosmo)
		zSamples = isnothing(z) ? prepareRedshiftSamples(T) : convert(Vector{T}, z)
		toRedshift = conversionsToRedshift(cosmo, zSamples, T)
		return new{typeof(cosmo), T, _interpolationType(toRedshift)}(cosmo, T(Ωb), T(Tcmb), T(Nν), toRedshift)
	end
end

CosmologicalModel{C, T}(cosmo::C; args...) where {C <: AbstractCosmology, T <: Real} = begin
	isconcretetype(T) || throw(ArgumentError("The element type $(T) of the model is not a concrete type; use a concrete type such as Float64."))
	eltype(cosmo) == T || throw(ArgumentError("The element type $(T) of the model differs from that of the cosmology, $(eltype(cosmo))."))
	return CosmologicalModel(cosmo; args...)
end

CosmologicalModel{T}(cosmo::AbstractCosmology; args...) where {T <: Real} = begin
	return CosmologicalModel(convert(T, cosmo); args...)
end

CosmologicalModel(h::Real, Ωm::Real; args...) = begin
	cosmo = Cosmology.cosmology(h = h, OmegaM = Ωm)
	return CosmologicalModel(convert(float(promote_type(typeof(h), typeof(Ωm))), cosmo); args...)
end

CosmologicalModel(h::Real, Ωm::Real, Ωk::Real; args...) = begin
	cosmo = Cosmology.cosmology(h = h, OmegaM = Ωm, OmegaK = Ωk)
	return CosmologicalModel(convert(float(promote_type(typeof(h), typeof(Ωm), typeof(Ωk))), cosmo); args...)
end

CosmologicalModel(h::Real, Ωm::Real, Ωk::Real, Ωr::Real; args...) = begin
	cosmo = Cosmology.cosmology(h = h, OmegaM = Ωm, OmegaK = Ωk, OmegaR = Ωr)
	return CosmologicalModel(convert(float(promote_type(typeof(h), typeof(Ωm), typeof(Ωk), typeof(Ωr))), cosmo); args...)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getproperty(cosmology, name)

Property access for `CosmologicalModel`.
The properties `h`, `ΩΛ`, `Ωm`, `Ωr`, `Ωk` and `wEOSΛ` are not stored; they are read from the underlying `cosmology` field to avoid data duplication.
Accessing them in a tight loop is fine; for absolute maximum performance use `cosmology.cosmology.h` etc. to bypass dispatch.
"""
function Base.getproperty(cosmology::CosmologicalModel{C, T}, name::Symbol) where {C, T}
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

@inline Base.propertynames(::CosmologicalModel) = (:cosmology, :Ωb, :Tcmb, :Nν, :toRedshift, :h, :ΩΛ, :Ωm, :Ωr, :Ωk, :wEOSΛ)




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
	return CosmologicalModel{typeof(cosmo), T}(cosmo; Ωb = T(0.023), Nν = T(3.04), Tcmb = T(2.7255))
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
@inline isCold(::CosmologicalModel{C}) where {C} = C <: Union{Cosmology.FlatLCDM, Cosmology.OpenLCDM, Cosmology.ClosedLCDM}


@doc """
	isWarm(cosmology)

Determine whether the underlying cosmology of a `CosmologicalModel` has a wCDM type (`FlatWCDM`, `OpenWCDM` or `ClosedWCDM`), whose dark energy follows the Chevallier-Polarski-Linder equation of state with free `w0` and `wa`.
The test is on the type only: it is `false` for ΛCDM cosmologies, although their dark energy corresponds to `(w0, wa) = (-1, 0)`, and `true` for a wCDM cosmology with these values.
Despite the name, this does not refer to warm dark matter.

# Input
- `cosmology` [`CosmologicalModel`]: the cosmological model
"""
@inline isWarm(cosmology::CosmologicalModel{C}) where {C} = C <: Union{Cosmology.FlatWCDM, Cosmology.OpenWCDM, Cosmology.ClosedWCDM}


# ----------------------------------------------------------------------------------------------- #
# 
@inline Base.eltype(::CosmologicalModel{C, T}) where {C, T} = T

Base.:(==)(cosmol1::CosmologicalModel, cosmol2::CosmologicalModel) = begin
	return getfield(cosmol1, :cosmology) == getfield(cosmol2, :cosmology) && cosmol1.Ωb == cosmol2.Ωb && cosmol1.Nν == cosmol2.Nν && cosmol1.wEOSΛ == cosmol2.wEOSΛ
end

Base.convert(::Type{T}, cosmology::CosmologicalModel{C, U}) where {C, T <: Real, U} = begin
	return CosmologicalModel{typeof(convert(T, cosmology.cosmology)), T}(convert(T, cosmology.cosmology); Ωb = cosmology.Ωb, Nν = cosmology.Nν, Tcmb = cosmology.Tcmb)
end

Base.promote_rule(::Type{CosmologicalModel{C, T₁, I₁}}, ::Type{CosmologicalModel{C, T₂, I₂}}) where {C, T₁, T₂, I₁, I₂} = begin
	return CosmologicalModel{C, promote_type(T₁, T₂)}
end


# ----------------------------------------------------------------------------------------------- #
# 
