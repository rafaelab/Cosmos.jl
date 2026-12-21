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
A distance measure stores a distance, in Mpc, together with the `CosmologicalModel` used to relate it to redshift.
The constructors and conversions below exist for every subtype; `DistanceType` and `DistanceType₂` stand for two different subtypes.

The distance between two redshifts is computed with `Cosmology.jl` at each call (see the functions `_redshiftTo…Distance` for the order of the redshifts).
`DistanceType(cosmology, z)` is `DistanceType(cosmology, Redshift(0), z)`: the comoving, transverse comoving and angular-diameter distances are then positive for `z > 0`, while the luminosity and light-travel distances are negative.

Redshifts are obtained from the tabulated inverse conversions of the model, assuming that the distance is measured from the present (`z = 0`).
Conversions between measures go through the redshift: `convert(DistanceType₂, d)`, `DistanceType₂(d)` and `d |> DistanceType₂` are `DistanceType₂(d.cosmology, Redshift(d))`.

# Constructors
	DistanceType(cosmology, d)
	DistanceType{T}(cosmology, d)
	DistanceType(cosmology, z, z0)
	DistanceType(cosmology, z)
	DistanceType(cosmology, a, a0)
	DistanceType(cosmology, a)
	convert(DistanceType, z, cosmology)
	convert(DistanceType{T}, z, cosmology)
	convert(DistanceType, a, cosmology)
	convert(DistanceType{T}, a, cosmology)
- `cosmology` [`CosmologicalModel`]: the cosmological model; when omitted, the default model is used (see `Cosmos.setDefaultCosmology`)
- `d` [`Length` or `Real`]: the distance; a `Real` is taken in Mpc (`DistanceType{T}(cosmology, d)` accepts only a `Length`)
- `z`, `z0` [`Redshift`]: the redshifts
- `a`, `a0` [`ScaleFactor`]: the scale factors, converted to redshifts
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
	convert(T, d)
	convert(DistanceType{T}, d)

`convert(T, d)` and `convert(DistanceType{T}, d)` change the element type of the distance and of its model.

# Exceptions
- `DomainError` from the conversions to redshift if the distance lies outside the tabulated range of the model

# Example
```julia
cosmo = CosmologyPlanck()
d = DistanceComoving(cosmo, Redshift(1.)) # d = 3371.5 Mpc
Redshift(d) # z ≈ 1
d |> DistanceAngularDiameter # d ≈ 1685.8 Mpc
```

# To do
- Make the signs consistent: `DistanceLuminosity` and `DistanceLightTravel` built from a single redshift are negative, while their inverse tables assume positive distances, so `Redshift(d)` is wrong for these two measures (see `test/knownIssues.jl`).
"""
abstract type AbstractDistanceMeasure end


@doc """
	AbstractTimeMeasure

Abstract supertype for time measures: [`TimeLookback`](@ref) and [`TimeConformal`](@ref).
A time measure stores a time, in yr, together with the `CosmologicalModel` used to relate it to redshift.
The constructors and conversions below exist for every subtype; `TimeType` and `TimeType₂` stand for two different subtypes.

The time between two redshifts is computed with `Cosmology.jl` at each call (see `_redshiftToLookbackTime` and `_redshiftToConformalTime` for the order of the redshifts).
`TimeType(cosmology, z)` is `TimeType(cosmology, z, Redshift(0))`: the lookback time is then positive for `z > 0`, while the conformal time is negative.

Redshifts are obtained from the tabulated inverse conversions of the model, assuming that the time is measured from the present (`z = 0`).
Conversions between measures go through the redshift: `convert(TimeType₂, t)`, `TimeType₂(t)` and `t |> TimeType₂` are `TimeType₂(t.cosmology, Redshift(t))`.

# Constructors
	TimeType(cosmology, t)
	TimeType{T}(cosmology, t)
	TimeType(cosmology, z, z0)
	TimeType(cosmology, z)
	TimeType(cosmology, a, a0)
	TimeType(cosmology, a)
	convert(TimeType, z, cosmology)
	convert(TimeType{T}, z, cosmology)
	convert(TimeType, a, cosmology)
	convert(TimeType{T}, a, cosmology)
- `cosmology` [`CosmologicalModel`]: the cosmological model; when omitted, the default model is used (see `Cosmos.setDefaultCosmology`)
- `t` [`Time` or `Real`]: the time; a `Real` is taken in yr (`TimeType{T}(cosmology, t)` accepts only a `Time`)
- `z`, `z0` [`Redshift`]: the redshifts
- `a`, `a0` [`ScaleFactor`]: the scale factors, converted to redshifts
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
	convert(T, t)
	convert(TimeType{T}, t)

`convert(T, t)` and `convert(TimeType{T}, t)` change the element type of the time and of its model.

# Exceptions
- `DomainError` from the conversions to redshift if the time lies outside the tabulated range of the model

# Example
```julia
cosmo = CosmologyPlanck()
t = TimeLookback(cosmo, Redshift(1.)) # t = 7.87e9 yr
Redshift(t) # z ≈ 1
```

# To do
- Make the signs consistent: `TimeConformal` built from a single redshift is negative, while its inverse table assumes positive times, so `Redshift(t)` is wrong for this measure (see `test/knownIssues.jl`).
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
- `storageUnit` [`Unitful.FreeUnits`]: the unit of the stored value
- `kind` [`String`]: `"distance"` or `"time"`, used in the docstrings
- `zeroFirst` [`Bool`]: whether a single redshift `z` is evaluated as `(0, z)` (distances) or as `(z, 0)` (times)
- `members` [`Tuple`]: one named tuple `(name, forward, table, description)` per measure, with the name of the type, its forward conversion (one of the functions `_redshiftTo…`), the field of `ConversionsToRedshift` holding its inverse, and the description inserted into its docstring
"""
const _measureFamilies = (
	(
		abstractType = :AbstractDistanceMeasure,
		quantityType = :DistanceQuantity,
		dimensionType = :Length,
		storageUnit = u"Mpc",
		kind = "distance",
		zeroFirst = true,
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
		kind = "time",
		zeroFirst = false,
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


for family ∈ _measureFamilies
	(; abstractType, quantityType, dimensionType, storageUnit, kind, zeroFirst, members) = family
	singleRedshift = zeroFirst ? (:(Redshift(zero(T))), :z) : (:z, :(Redshift(zero(T))))

	for (; name, forward, table, description) ∈ members
		doc = """
			$(name){T, M}

		Convenient object to help with $(kind) measures conversions.
		$(description)
		See [`Cosmos.$(abstractType)`](@ref) for the constructors and conversions shared by all $(kind) measures.

		# Fields
		- `cosmology` [`M`]: the cosmological model used as reference
		- `value` [`$(quantityType){T}`]: the $(kind), in $(storageUnit)

		# Reference
			"Distance measures in cosmology"
			D. Hogg
			arXiv:astro-ph/9905116
		"""

		@eval begin
			struct $(name){T <: Real, M <: CosmologicalModel} <: $(abstractType)
				cosmology::M
				value::$(quantityType){T}

				$(name){T}(cosmology::CosmologicalModel{C, T}, x::$(dimensionType)) where {C, T} = begin
					value = T(ustrip(uconvert($(storageUnit), x))) * $(storageUnit)
					return new{T, typeof(cosmology)}(cosmology, value)
				end
			end
			@doc $(doc) $(name)

			$(name)(cosmology::CosmologicalModel{C, T}, x::$(dimensionType)) where {C, T} = $(name){T}(cosmology, x)
			$(name)(cosmology::CosmologicalModel{C, T}, x::Real) where {C, T} = $(name){T}(cosmology, x * $(storageUnit))
			$(name)(cosmology::CosmologicalModel{C, T}, z::Redshift, z0::Redshift) where {C, T} = $(name)(cosmology, T($(forward)(cosmology.cosmology, z.value, z0.value)))
			$(name)(cosmology::CosmologicalModel{C, T}, z::Redshift) where {C, T} = $(name)(cosmology, $(singleRedshift...))
			$(name)(cosmology::CosmologicalModel{C, T}, a::ScaleFactor, a0::ScaleFactor) where {C, T} = $(name)(cosmology, Redshift(a), Redshift(a0))
			$(name)(cosmology::CosmologicalModel{C, T}, a::ScaleFactor) where {C, T} = $(name)(cosmology, Redshift(a))
			$(name)(x::Union{$(dimensionType), Real}) = $(name)(defaultCosmology(), x)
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
			Base.convert(::Type{$(name){S}}, z::Redshift, cosmology::CosmologicalModel) where {S} = $(name)(convert(S, cosmology), convert(S, z))
			Base.convert(::Type{$(name)}, z::Redshift, cosmology::CosmologicalModel) = convert($(name){eltype(cosmology)}, z, cosmology)
			Base.convert(::Type{$(name){S}}, a::ScaleFactor, cosmology::CosmologicalModel) where {S} = $(name)(convert(S, cosmology), a)
			Base.convert(::Type{$(name)}, a::ScaleFactor, cosmology::CosmologicalModel) = convert($(name){eltype(cosmology)}, a, cosmology)
			Base.convert(::Type{$(name){T}}, x::$(name)) where {T} = $(name){T}(convert(T, x.cosmology), T(x.value))
			Base.convert(::Type{T}, x::$(name)) where {T <: Real} = $(name){T}(convert(T, x.cosmology), T(x.value))

			Base.promote_rule(::Type{$(name){T₁}}, ::Type{$(name){T₂}}) where {T₁, T₂} = promote_type(T₁, T₂)
		end
	end

	# conversions between the measures of a family, once all of them are defined
	for member ∈ members, member₀ ∈ members
		name, name₀ = member.name, member₀.name
		name === name₀ && continue
		@eval begin
			$(name){T}(x::$(name₀)) where {T} = $(name)(convert(T, x.cosmology), Redshift{T}(x))
			$(name)(x::$(name₀)) = $(name)(x.cosmology, Redshift(x))
			Base.convert(::Type{$(name){T}}, x::$(name₀)) where {T} = $(name)(convert(T, x.cosmology), Redshift{T}(x))
			Base.convert(::Type{$(name)}, x::$(name₀)) = $(name)(x.cosmology, Redshift(x))
		end
	end
end


# ----------------------------------------------------------------------------------------------- #
