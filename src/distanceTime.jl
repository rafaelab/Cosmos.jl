export
	DistanceLightTravel,
	DistanceComoving,
	DistanceLuminosity,
	DistanceAngularDiameter,
	DistanceTransverseComoving,
	TimeLookback,
	TimeConformal


###################################################################################################
#                                       abstract supertypes                                       #
###################################################################################################


@doc """
	AbstractDistanceMeasure

Abstract supertype for distance measures: [`DistanceComoving`](@ref), [`DistanceTransverseComoving`](@ref), [`DistanceAngularDiameter`](@ref), [`DistanceLuminosity`](@ref) and [`DistanceLightTravel`](@ref).
A distance measure stores a distance together with the `CosmologicalModel` used to relate it to redshift.
The constructors and conversions below exist for every subtype; `DistanceType` and `DistanceType₂` stand for two different subtypes.

The distance is either a plain number, in metres (S.I.), or a `Unitful` quantity, stored in Mpc.
A measure built from a distance keeps its unit system, and one built from redshifts or scale factors uses the unit system `U`, `ɄnitSys` or `UnitSys` (default `UnitSys`).
`getUnitSystem(d)` returns the unit system of a measure `d`.

`DistanceType(cosmology, z, z0)` is the distance of a source at redshift `z` for an observer at redshift `z0`, computed with `Cosmology.jl` at each call (see the functions `_redshiftTo…Distance`).
It is positive for `z > z0` and negative for `z < z0`.
`DistanceType(cosmology, z)` is `DistanceType(cosmology, z, Redshift(0))`, the distance of a source at `z` for a present-day observer.
For an observer at `z0 ≠ 0`, the luminosity distance is `(1 + z) d_M / (1 + z0)²`, with `d_M` the transverse comoving distance between `z0` and `z` (see `_redshiftToLuminosityDistance`).

Redshifts are obtained from the tabulated inverse conversions of the model, assuming that the distance is measured by a present-day observer (`z0 = 0`).
Conversions between measures go through the redshift: `convert(DistanceType₂, d)`, `DistanceType₂(d)` and `d |> DistanceType₂` are `DistanceType₂(getUnitSystem(d), d.cosmology, Redshift(d))`.

# Constructors
	DistanceType(cosmology, d)
	DistanceType{T}(cosmology, d)
	DistanceType(U, cosmology, z, z0)
	DistanceType(U, cosmology, z)
	DistanceType(U, cosmology, a, a0)
	DistanceType(U, cosmology, a)
	DistanceType(cosmology, z, z0)
	DistanceType(cosmology, z)
	DistanceType(cosmology, a, a0)
	DistanceType(cosmology, a)
	convert(DistanceType, z, cosmology)
	convert(DistanceType{T}, z, cosmology)
	convert(DistanceType, a, cosmology)
	convert(DistanceType{T}, a, cosmology)
- `U` [`AbstractUnitSystem`]: the unit system of the distance, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model; when omitted, the default model is used (see `Cosmos.setDefaultCosmology`)
- `d` [`Real` or `Length`]: the distance; a `Real` is taken in metres
- `z` [`Redshift`]: the redshift of the source
- `z0` [`Redshift`]: the redshift of the observer
- `a`, `a0` [`ScaleFactor`]: the scale factors of the source and of the observer, converted to redshifts
- `T` [`Type{<: Real}`]: the element type; `DistanceType{T}(cosmology, d)` requires `T == eltype(cosmology)`, while `convert(DistanceType{T}, …)` converts the model to `T`

Conversions of a distance `d`:

	Redshift(d)
	Redshift{T}(d)
	ScaleFactor(d)
	ScaleFactor{T}(d)
	convert(Redshift, d)
	convert(Redshift{T}, d)
	convert(ScaleFactor, d)
	convert(ScaleFactor{T}, d)
	DistanceType₂(d)
	DistanceType₂{T}(d)
	convert(DistanceType₂, d)
	convert(DistanceType₂{T}, d)
	DistanceType{T}(d)
	convert(DistanceType{T}, d)

`DistanceType{T}(d)` and `convert(DistanceType{T}, d)` change the element type of the distance and of its model (see [`CosmologicalModel`](@ref)), keeping the unit system.
`convert(T, d)` is not defined, because it would not return a `T`.
Distances of the same type and unit system with different element types promote to the wider element type: `promote(d32, d64)` converts `d32` and its model to `Float64`.

# Exceptions
- `DomainError` from the conversions to redshift if the distance lies outside the tabulated range of the model
- `ArgumentError` from `convert(S, d)` if the unit system of `d` differs from that required by the type `S`

# Example
```julia
cosmo = CosmologyPlanck()
d = DistanceComoving(cosmo, Redshift(1.)) # d = 3371.5 Mpc
Redshift(d) # z ≈ 1
d |> DistanceAngularDiameter # d ≈ 1685.8 Mpc
DistanceComoving(Cosmos.ɄnitSys, cosmo, Redshift(1.)) # d ≈ 1.04e26, in metres
DistanceLuminosity(cosmo, Redshift(1.), Redshift(0.5)) # source at z = 1, observer at z = 0.5
```
"""
abstract type AbstractDistanceMeasure end


@doc """
	AbstractTimeMeasure

Abstract supertype for time measures: [`TimeLookback`](@ref) and [`TimeConformal`](@ref).
A time measure stores a time together with the `CosmologicalModel` used to relate it to redshift.
The constructors and conversions below exist for every subtype; `TimeType` and `TimeType₂` stand for two different subtypes.

The time is either a plain number, in seconds (S.I.), or a `Unitful` quantity, stored in yr.
A measure built from a time keeps its unit system, and one built from redshifts or scale factors uses the unit system `U`, `ɄnitSys` or `UnitSys` (default `UnitSys`).
`getUnitSystem(t)` returns the unit system of a measure `t`.

`TimeType(cosmology, z, z0)` is the time between a source at redshift `z` and an observer at redshift `z0`, computed with `Cosmology.jl` at each call (see `_redshiftToLookbackTime` and `_redshiftToConformalTime`).
It is positive for `z > z0` and negative for `z < z0`.
`TimeType(cosmology, z)` is `TimeType(cosmology, z, Redshift(0))`, the time between a source at `z` and a present-day observer.

Redshifts are obtained from the tabulated inverse conversions of the model, assuming that the time is measured by a present-day observer (`z0 = 0`).
Conversions between measures go through the redshift: `convert(TimeType₂, t)`, `TimeType₂(t)` and `t |> TimeType₂` are `TimeType₂(getUnitSystem(t), t.cosmology, Redshift(t))`.

# Constructors
	TimeType(cosmology, t)
	TimeType{T}(cosmology, t)
	TimeType(U, cosmology, z, z0)
	TimeType(U, cosmology, z)
	TimeType(U, cosmology, a, a0)
	TimeType(U, cosmology, a)
	TimeType(cosmology, z, z0)
	TimeType(cosmology, z)
	TimeType(cosmology, a, a0)
	TimeType(cosmology, a)
	convert(TimeType, z, cosmology)
	convert(TimeType{T}, z, cosmology)
	convert(TimeType, a, cosmology)
	convert(TimeType{T}, a, cosmology)
- `U` [`AbstractUnitSystem`]: the unit system of the time, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model; when omitted, the default model is used (see `Cosmos.setDefaultCosmology`)
- `t` [`Real` or `Time`]: the time; a `Real` is taken in seconds
- `z` [`Redshift`]: the redshift of the source
- `z0` [`Redshift`]: the redshift of the observer
- `a`, `a0` [`ScaleFactor`]: the scale factors of the source and of the observer, converted to redshifts
- `T` [`Type{<: Real}`]: the element type; `TimeType{T}(cosmology, t)` requires `T == eltype(cosmology)`, while `convert(TimeType{T}, …)` converts the model to `T`

Conversions of a time `t`:

	Redshift(t)
	Redshift{T}(t)
	ScaleFactor(t)
	ScaleFactor{T}(t)
	convert(Redshift, t)
	convert(Redshift{T}, t)
	convert(ScaleFactor, t)
	convert(ScaleFactor{T}, t)
	TimeType₂(t)
	TimeType₂{T}(t)
	convert(TimeType₂, t)
	convert(TimeType₂{T}, t)
	TimeType{T}(t)
	convert(TimeType{T}, t)

`TimeType{T}(t)` and `convert(TimeType{T}, t)` change the element type of the time and of its model (see [`CosmologicalModel`](@ref)), keeping the unit system.
`convert(T, t)` is not defined, because it would not return a `T`.
Times of the same type and unit system with different element types promote to the wider element type: `promote(t32, t64)` converts `t32` and its model to `Float64`.

# Exceptions
- `DomainError` from the conversions to redshift if the time lies outside the tabulated range of the model
- `ArgumentError` from `convert(S, t)` if the unit system of `t` differs from that required by the type `S`

# Example
```julia
cosmo = CosmologyPlanck()
t = TimeLookback(cosmo, Redshift(1.)) # t = 7.87e9 yr
Redshift(t) # z ≈ 1
TimeLookback(Cosmos.ɄnitSys, cosmo, Redshift(1.)) # t ≈ 2.48e17, in seconds
```
"""
abstract type AbstractTimeMeasure end


###################################################################################################
#                                 generation of the measure types                                 #
###################################################################################################


@doc """
	_measureFamilies

Description of the two families of measures (distances and times), from which the measure types and all their methods are generated.
Each family has the entries:
- `abstractType` [`Symbol`]: the abstract supertype
- `quantityType` [`Symbol`]: the concrete `Quantity` type of the stored value (`DistanceQuantity` or `TimeQuantity`)
- `dimensionType` [`Symbol`]: the `Unitful` dimension accepted by the constructors (`Length` or `Time`)
- `storageUnit` [`Unitful.FreeUnits`]: the unit of a stored `Unitful` value (Mpc or yr)
- `unitSI` [`Unitful.FreeUnits`]: the S.I. unit of a stored plain number (m or s)
- `kind` [`String`]: `"distance"` or `"time"`, used in the docstrings
- `members` [`Tuple`]: one named tuple `(name, forward, table, description)` per measure, with the name of the type, its forward conversion (one of the functions `_redshiftTo…`), the field of `ConversionsToRedshift` holding its inverse, and the description inserted into its docstring
"""
const _measureFamilies = (
	(
		abstractType = :AbstractDistanceMeasure,
		quantityType = :DistanceQuantity,
		dimensionType = :Length,
		storageUnit = u"Mpc",
		unitSI = u"m",
		kind = "distance",
		members = (
			(name = :DistanceLightTravel, forward = :_redshiftToLightTravelDistance, table = :lightTravel, description = """
				The light-travel distance corresponds to the time light from a given object would take to reach an observer.
				"""),
			(name = :DistanceComoving, forward = :_redshiftToComovingDistance, table = :comoving, description = """
				The comoving distance is the distance between any two points in the reference frame of the Hubble flow.
				It is defined as:

					d_c = R_H ∫ dz / E(z)

				between any two points z1 and z2.
				"""),
			(name = :DistanceLuminosity, forward = :_redshiftToLuminosityDistance, table = :luminosity, description = """
				The luminosity distance is related to the flux (Φ) and the bolometric luminosity (L) as: d_L = sqrt(L / 4πΦ).
				"""),
			(name = :DistanceAngularDiameter, forward = :_redshiftToAngularDiameterDistance, table = :angularDiameter, description = """
				The angular diameter distance is the ratio of an object's transverse length to its angular size.
				It relates to the transverse comoving distance in the following way:

					d_a = d_m / (1 + z)
				"""),
			(name = :DistanceTransverseComoving, forward = :_redshiftToTransverseComovingDistance, table = :transverseComoving, description = """
				For two objects at the same redshift separated by a given angle, the transverse comoving distance depends on the curvature:

					d_m = d_c	if  Ωk=0
					d_m = R_H sinh(sqrt(Ωk) d_c / R_H) / sqrt(Ωk)	if  Ωk>0
					d_m = R_H sin(sqrt(|Ωk|) d_c / R_H) / sqrt(|Ωk|)	if  Ωk<0
				"""),
		),
	),
	(
		abstractType = :AbstractTimeMeasure,
		quantityType = :TimeQuantity,
		dimensionType = :Time,
		storageUnit = u"yr",
		unitSI = u"s",
		kind = "time",
		members = (
			(name = :TimeLookback, forward = :_redshiftToLookbackTime, table = :lookback, description = """
				The lookback time corresponds to the time difference between the universe's age at two redshifts.

					t_l = t_H ∫ dz / E(z) / (1 + z)

				between any two points z1 and z2.
				"""),
			(name = :TimeConformal, forward = :_redshiftToConformalTime, table = :conformal, description = """
				The conformal time is the time in the frame of the Hubble flow.
				It is defined as:

					t_c = ∫ dt / a(t)

				between any two points z1 and z2.
				"""),
		),
	),
)


@doc """
	_toStorage(U, T, x, unit)

Value stored by a measure built from `x` in the unit system `U`, with element type `T`.
For `ɄnitSys`, `x` is a plain number in S.I. units, stored as `T(x)`.
For `UnitSys`, `x` is a `Unitful` quantity, stored in `unit` (Mpc for distances, yr for times).
It serves the inner constructors of the measure types.
"""
@inline _toStorage(::UnitlessSystem, ::Type{T}, x::Real, ::Units) where {T} = T(x)
@inline _toStorage(::UnitfullSystem, ::Type{T}, x::AbstractQuantity, unit::Units) where {T} = T(ustrip(uconvert(unit, x))) * unit


for family ∈ _measureFamilies
	(; abstractType, quantityType, dimensionType, storageUnit, unitSI, kind, members) = family

	for (; name, forward, table, description) ∈ members
		doc = """
			$(name){T, M, V}

		Convenient object to help with $(kind) measures conversions.
		$(description)
		See [`Cosmos.$(abstractType)`](@ref) for the constructors and conversions shared by all $(kind) measures.

		# Fields
		- `cosmology` [`M`]: the cosmological model used as reference
		- `value` [`V`]: the $(kind), a `T` in $(unitSI) or a `$(quantityType){T}` in $(storageUnit)

		# Parameters
		- `T`: the element type, that of the model
		- `M`: the type of the model
		- `V`: the type of the stored value, `T` (unitless) or `$(quantityType){T}` (unitful)

		# Reference
			"Distance measures in cosmology"
			D. Hogg
			arXiv:astro-ph/9905116
		"""

		@eval begin
			struct $(name){T <: Real, M <: CosmologicalModel, V <: Union{T, $(quantityType){T}}} <: $(abstractType)
				cosmology::M
				value::V

				$(name){T}(cosmology::CosmologicalModel{T}, x::Union{Real, $(dimensionType)}) where {T} = begin
					value = _toStorage(getUnitSystem(x), T, x, $(storageUnit))
					return new{T, typeof(cosmology), typeof(value)}(cosmology, value)
				end
			end
			@doc $(doc) $(name)

			$(name)(cosmology::CosmologicalModel{T}, x::Union{Real, $(dimensionType)}) where {T} = $(name){T}(cosmology, x)
			$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel{T}, z::Redshift, z0::Redshift) where {T} = $(name){T}(cosmology, T($(forward)(U, cosmology.cosmology, z.value, z0.value)))
			$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel{T}, z::Redshift) where {T} = $(name)(U, cosmology, z, Redshift(zero(T)))
			$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel, a::ScaleFactor, a0::ScaleFactor) = $(name)(U, cosmology, Redshift(a), Redshift(a0))
			$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel, a::ScaleFactor) = $(name)(U, cosmology, Redshift(a))
			$(name)(cosmology::CosmologicalModel, z::Redshift, z0::Redshift) = $(name)(UnitSys, cosmology, z, z0)
			$(name)(cosmology::CosmologicalModel, z::Redshift) = $(name)(UnitSys, cosmology, z)
			$(name)(cosmology::CosmologicalModel, a::ScaleFactor, a0::ScaleFactor) = $(name)(UnitSys, cosmology, a, a0)
			$(name)(cosmology::CosmologicalModel, a::ScaleFactor) = $(name)(UnitSys, cosmology, a)
			$(name)(x::Union{Real, $(dimensionType)}) = $(name)(defaultCosmology(), x)
			$(name)(U::AbstractUnitSystem, z::Redshift, z0::Redshift) = $(name)(U, defaultCosmology(), z, z0)
			$(name)(U::AbstractUnitSystem, z::Redshift) = $(name)(U, defaultCosmology(), z)
			$(name)(U::AbstractUnitSystem, a::ScaleFactor, a0::ScaleFactor) = $(name)(U, defaultCosmology(), a, a0)
			$(name)(U::AbstractUnitSystem, a::ScaleFactor) = $(name)(U, defaultCosmology(), a)
			$(name)(z::Redshift, z0::Redshift) = $(name)(defaultCosmology(), z, z0)
			$(name)(z::Redshift) = $(name)(defaultCosmology(), z)
			$(name)(a::ScaleFactor, a0::ScaleFactor) = $(name)(defaultCosmology(), a, a0)
			$(name)(a::ScaleFactor) = $(name)(defaultCosmology(), a)

			Base.eltype(::$(name){T}) where {T} = T

			Redshift{Z}(x::$(name)) where {Z} = Redshift{Z}(getfield(x.cosmology.toRedshift, $(QuoteNode(table)))(x.value))
			Redshift(x::$(name)) = Redshift{eltype(x)}(x)
			ScaleFactor{A}(x::$(name)) where {A} = Redshift{A}(x) |> ScaleFactor
			ScaleFactor(x::$(name)) = Redshift{eltype(x)}(x) |> ScaleFactor

			Base.convert(::Type{Redshift{Z}}, x::$(name)) where {Z} = x |> Redshift{Z}
			Base.convert(::Type{Redshift}, x::$(name)) = x |> Redshift
			Base.convert(::Type{ScaleFactor{A}}, x::$(name)) where {A} = x |> ScaleFactor{A}
			Base.convert(::Type{ScaleFactor}, x::$(name)) = x |> ScaleFactor
			Base.convert(::Type{$(name){S}}, z::Redshift, cosmology::CosmologicalModel) where {S} = $(name)(CosmologicalModel{S}(cosmology), convert(Redshift{S}, z))
			Base.convert(::Type{$(name)}, z::Redshift, cosmology::CosmologicalModel) = convert($(name){eltype(cosmology)}, z, cosmology)
			Base.convert(::Type{$(name){S}}, a::ScaleFactor, cosmology::CosmologicalModel) where {S} = $(name)(CosmologicalModel{S}(cosmology), a)
			Base.convert(::Type{$(name)}, a::ScaleFactor, cosmology::CosmologicalModel) = convert($(name){eltype(cosmology)}, a, cosmology)

			$(name){T}(x::$(name)) where {T} = $(name){T}(CosmologicalModel{T}(x.cosmology), T(x.value))

			Base.convert(::Type{S}, x::$(abstractType)) where {T, S <: $(name){T}} = begin
				x isa S && return x
				converted = $(name){T}(x)
				converted isa S || throw(ArgumentError(string("A measure of type ", typeof(x), " cannot be converted to ", S, ", because their unit systems differ.")))
				return converted
			end

			# measures promote only within the same unit system
			Base.promote_rule(::Type{$(name){T₁, M₁, T₁}}, ::Type{$(name){T₂, M₂, T₂}}) where {T₁, M₁, T₂, M₂} = $(name){promote_type(T₁, T₂)}
			Base.promote_rule(::Type{$(name){T₁, M₁, $(quantityType){T₁}}}, ::Type{$(name){T₂, M₂, $(quantityType){T₂}}}) where {T₁, M₁, T₂, M₂} = $(name){promote_type(T₁, T₂)}
		end
	end

	# conversions between the measures of a family, once all of them are defined; they keep the unit system
	for member ∈ members, member₀ ∈ members
		name, name₀ = member.name, member₀.name
		name === name₀ && continue
		@eval begin
			$(name){T}(x::$(name₀)) where {T} = $(name)(getUnitSystem(x), CosmologicalModel{T}(x.cosmology), Redshift{T}(x))
			$(name)(x::$(name₀)) = $(name)(getUnitSystem(x), x.cosmology, Redshift(x))
			Base.convert(::Type{$(name)}, x::$(name₀)) = $(name)(x)
		end
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getUnitSystem(x::AbstractDistanceMeasure)
	getUnitSystem(x::AbstractTimeMeasure)

Unit system of a distance or time measure: `ɄnitSys` if its value is a plain number (S.I.), and `UnitSys` if it is a `Unitful` quantity.
This method extends `UnitToggler.getUnitSystem` to the measure types.

# Input
- `x` [`AbstractDistanceMeasure`, `AbstractTimeMeasure`]: the measure

# Output
- `UnitlessSystem` or `UnitfullSystem`
"""
@inline UnitToggler.getUnitSystem(x::Union{AbstractDistanceMeasure, AbstractTimeMeasure}) = getUnitSystem(x.value)


# ----------------------------------------------------------------------------------------------- #
