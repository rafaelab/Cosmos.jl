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

`DistanceType(cosmology, z, z0)` is the distance of a source at redshift `z` for an observer at redshift `z0`, integrated with Integrals.jl at each call (see the functions `_redshiftTo…Distance`).
With the last argument `ConversionInterpolation()`, it is instead interpolated in the tables of the model, which is faster and less accurate (see [`Cosmos.AbstractConversionMethod`](@ref)).
It is positive for `z > z0` and negative for `z < z0`.
`DistanceType(cosmology, z)` is `DistanceType(cosmology, z, Redshift(0))`, the distance of a source at `z` for a present-day observer.
For an observer at `z0 ≠ 0`, the luminosity distance is `(1 + z) d_M / (1 + z0)²`, with `d_M` the transverse comoving distance between `z0` and `z` (see `_redshiftToLuminosityDistance`).

Redshifts are obtained from the tabulated inverse conversions of the model, assuming that the distance is measured by a present-day observer (`z0 = 0`); with the last argument `ConversionQuadrature()`, the interpolated redshift is refined with Newton's method.
The light-travel distance is inverted through the table of the lookback time, `t_L = d / c`.
Conversions between measures go through the redshift: `convert(DistanceType₂, d)`, `DistanceType₂(d)` and `d |> DistanceType₂` are `DistanceType₂(getUnitSystem(d), d.cosmology, Redshift(d))`, and `DistanceType₂(d, method)` uses `method` for both steps.

# Constructors
	DistanceType(cosmology, d)
	DistanceType{T}(cosmology, d)
	DistanceType(U, cosmology, z, z0, method; integrator)
	DistanceType(U, cosmology, z, method; integrator)
	DistanceType(U, cosmology, a, a0, method; integrator)
	DistanceType(U, cosmology, a, method; integrator)
	DistanceType(cosmology, z, z0, method; integrator)
	DistanceType(cosmology, z, method; integrator)
	DistanceType(cosmology, a, a0, method; integrator)
	DistanceType(cosmology, a, method; integrator)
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
- `method` [`AbstractConversionMethod`]: [`ConversionQuadrature`](@ref) or [`ConversionInterpolation`](@ref) (default `ConversionQuadrature()`)
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: keyword, the algorithm of Integrals.jl for the integrals of `ConversionQuadrature` and of the tables of a model rebuilt in a wider type (default `QuadGKJL()`; other one-dimensional algorithms are available with `using Integrals`)
- `T` [`Type{<: Real}`]: the element type; `DistanceType{T}(cosmology, d)` requires `T == eltype(cosmology)`, while `convert(DistanceType{T}, …)` converts the model to `T`

Conversions of a distance `d`, where `method` is optional (default `ConversionInterpolation()` for the redshift):

	Redshift(d, method; integrator)
	Redshift{T}(d, method; integrator)
	ScaleFactor(d, method; integrator)
	ScaleFactor{T}(d, method; integrator)
	convert(Redshift, d)
	convert(Redshift{T}, d)
	convert(ScaleFactor, d)
	convert(ScaleFactor{T}, d)
	DistanceType₂(d, method; integrator)
	DistanceType₂{T}(d, method; integrator)
	convert(DistanceType₂, d)
	convert(DistanceType₂{T}, d)
	DistanceType{T}(d; integrator)
	convert(DistanceType{T}, d)

`DistanceType{T}(d)` and `convert(DistanceType{T}, d)` change the element type of the distance and of its model (see [`CosmologicalModel`](@ref)), keeping the unit system.
`convert(T, d)` is not defined, because it would not return a `T`.
Distances of the same type and unit system with different element types promote to the wider element type: `promote(d32, d64)` converts `d32` and its model to `Float64`.

# Exceptions
- `DomainError` from the conversions to redshift if the distance lies outside the tabulated range of the model, and from `ConversionInterpolation` if `z` or `z0` does
- `ArgumentError` from `convert(S, d)` if the unit system of `d` differs from that required by the type `S`

# Example
```julia
cosmo = CosmologyPlanck()
d = DistanceComoving(cosmo, Redshift(1.)) # d = 3371.5 Mpc
Redshift(d) # z ≈ 1
Redshift(d, ConversionQuadrature()) # z = 1, to the accuracy of the integral
d |> DistanceAngularDiameter # d ≈ 1685.8 Mpc
DistanceComoving(cosmo, Redshift(1.), ConversionInterpolation()) # d ≈ 3371.5 Mpc, interpolated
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

`TimeType(cosmology, z, z0)` is the time between a source at redshift `z` and an observer at redshift `z0`, integrated with Integrals.jl at each call (see `_redshiftToLookbackTime` and `_redshiftToConformalTime`).
With the last argument `ConversionInterpolation()`, it is instead interpolated in the tables of the model, which is faster and less accurate (see [`Cosmos.AbstractConversionMethod`](@ref)).
It is positive for `z > z0` and negative for `z < z0`.
`TimeType(cosmology, z)` is `TimeType(cosmology, z, Redshift(0))`, the time between a source at `z` and a present-day observer.

Redshifts are obtained from the tabulated inverse conversions of the model, assuming that the time is measured by a present-day observer (`z0 = 0`); with the last argument `ConversionQuadrature()`, the interpolated redshift is refined with Newton's method.
The conformal time is inverted through the table of the comoving distance, `d_C = c η`.
Conversions between measures go through the redshift: `convert(TimeType₂, t)`, `TimeType₂(t)` and `t |> TimeType₂` are `TimeType₂(getUnitSystem(t), t.cosmology, Redshift(t))`, and `TimeType₂(t, method)` uses `method` for both steps.

# Constructors
	TimeType(cosmology, t)
	TimeType{T}(cosmology, t)
	TimeType(U, cosmology, z, z0, method; integrator)
	TimeType(U, cosmology, z, method; integrator)
	TimeType(U, cosmology, a, a0, method; integrator)
	TimeType(U, cosmology, a, method; integrator)
	TimeType(cosmology, z, z0, method; integrator)
	TimeType(cosmology, z, method; integrator)
	TimeType(cosmology, a, a0, method; integrator)
	TimeType(cosmology, a, method; integrator)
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
- `method` [`AbstractConversionMethod`]: [`ConversionQuadrature`](@ref) or [`ConversionInterpolation`](@ref) (default `ConversionQuadrature()`)
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: keyword, the algorithm of Integrals.jl for the integrals of `ConversionQuadrature` and of the tables of a model rebuilt in a wider type (default `QuadGKJL()`; other one-dimensional algorithms are available with `using Integrals`)
- `T` [`Type{<: Real}`]: the element type; `TimeType{T}(cosmology, t)` requires `T == eltype(cosmology)`, while `convert(TimeType{T}, …)` converts the model to `T`

Conversions of a time `t`, where `method` is optional (default `ConversionInterpolation()` for the redshift):

	Redshift(t, method; integrator)
	Redshift{T}(t, method; integrator)
	ScaleFactor(t, method; integrator)
	ScaleFactor{T}(t, method; integrator)
	convert(Redshift, t)
	convert(Redshift{T}, t)
	convert(ScaleFactor, t)
	convert(ScaleFactor{T}, t)
	TimeType₂(t, method; integrator)
	TimeType₂{T}(t, method; integrator)
	convert(TimeType₂, t)
	convert(TimeType₂{T}, t)
	TimeType{T}(t; integrator)
	convert(TimeType{T}, t)

`TimeType{T}(t)` and `convert(TimeType{T}, t)` change the element type of the time and of its model (see [`CosmologicalModel`](@ref)), keeping the unit system.
`convert(T, t)` is not defined, because it would not return a `T`.
Times of the same type and unit system with different element types promote to the wider element type: `promote(t32, t64)` converts `t32` and its model to `Float64`.

# Exceptions
- `DomainError` from the conversions to redshift if the time lies outside the tabulated range of the model, and from `ConversionInterpolation` if `z` or `z0` does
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
	@measureType Name <: Supertype forward table toTable

Define the measure type `Name` and its methods.
The supertype, `AbstractDistanceMeasure` or `AbstractTimeMeasure`, selects the family of the measure in [`Cosmos._measureFamilies`](@ref), which fixes the type of the stored value, its unit and the dimension accepted by the constructors.
A docstring placed before the call documents the type, whose `struct` is marked with `Base.@__doc__`.

The generated methods are those listed in the docstrings of [`Cosmos.AbstractDistanceMeasure`](@ref) and [`Cosmos.AbstractTimeMeasure`](@ref), except the conversions to the other measures of the family, which are generated by [`Cosmos.@measureConversions`](@ref):
- the inner constructor `Name{T}(cosmology, x)`, from a plain number (S.I.) or a `Unitful` quantity, and `Name(cosmology, x)`
- the constructors from redshifts or scale factors, with or without a unit system and a model (the default model when omitted), and with an optional conversion method
- `eltype`, the conversions to `Redshift` and `ScaleFactor`, and `convert` from a redshift or a scale factor and a model
- the change of element type `Name{T}(x)`, `convert` to a parametric type of the measure, and the promotion rules within a unit system

# Input
- `Name <: Supertype` [`Expr`]: the name of the type and its abstract supertype, a key of `_measureFamilies`
- `forward` [`Symbol`]: the forward conversion, one of the functions `_redshiftTo…` (see [`Cosmos._forwardConversion`](@ref))
- `table` [`QuoteNode`]: the quoted name of the field of `ConversionsToRedshift` used by the conversions to redshift, e.g. `:comoving`
- `toTable` [`Symbol`]: the function that converts the value of the measure into the measure of that table: `identity`, `_lightTravelToLookback` or `_conformalToComoving`

# Exceptions
- `ArgumentError`, when the macro is expanded, if the arguments do not have these forms or if the supertype is not a measure family

# Example
```julia
@measureType DistanceComoving <: AbstractDistanceMeasure _redshiftToComovingDistance :comoving identity
```
"""
macro measureType(declaration, forward, table, toTable)
	Meta.isexpr(declaration, :(<:), 2) || throw(ArgumentError("The declaration of a measure type must have the form `Name <: Supertype`, but it is `$(declaration)`."))
	name, abstractType = declaration.args
	abstractType isa Symbol && haskey(_measureFamilies, abstractType) || throw(ArgumentError("The supertype $(abstractType) of $(name) is not a measure family; use one of $(join(keys(_measureFamilies), ", "))."))
	table isa QuoteNode || throw(ArgumentError("The table of $(name) must be the quoted name of a field of `ConversionsToRedshift`, such as `:comoving`, but it is `$(table)`."))
	(; quantityType, dimensionType, storageUnit) = _measureFamilies[abstractType]

	return esc(quote
		Base.@__doc__ struct $(name){T <: Real, M <: CosmologicalModel, V <: Union{T, $(quantityType){T}}} <: $(abstractType)
			cosmology::M
			value::V

			$(name){T}(cosmology::CosmologicalModel{T}, x::Union{Real, $(dimensionType)}) where {T} = begin
				value = _toStorage(getUnitSystem(x), T, x, $(storageUnit))
				return new{T, typeof(cosmology), typeof(value)}(cosmology, value)
			end
		end

		$(name)(cosmology::CosmologicalModel{T}, x::Union{Real, $(dimensionType)}) where {T} = $(name){T}(cosmology, x)
		$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel{T}, z::Redshift, z0::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = $(name){T}(cosmology, T(_forwardConversion(method, $(forward), U, cosmology, z.value, z0.value, integrator)))
		$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel{T}, z::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = $(name)(U, cosmology, z, Redshift(zero(T)), method; integrator = integrator)
		$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel, a::ScaleFactor, a0::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, cosmology, Redshift(a), Redshift(a0), method; integrator = integrator)
		$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel, a::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, cosmology, Redshift(a), method; integrator = integrator)
		$(name)(cosmology::CosmologicalModel, z::Redshift, z0::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(UnitSys, cosmology, z, z0, method; integrator = integrator)
		$(name)(cosmology::CosmologicalModel, z::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(UnitSys, cosmology, z, method; integrator = integrator)
		$(name)(cosmology::CosmologicalModel, a::ScaleFactor, a0::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(UnitSys, cosmology, a, a0, method; integrator = integrator)
		$(name)(cosmology::CosmologicalModel, a::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(UnitSys, cosmology, a, method; integrator = integrator)
		$(name)(x::Union{Real, $(dimensionType)}) = $(name)(defaultCosmology(), x)
		$(name)(U::AbstractUnitSystem, z::Redshift, z0::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, defaultCosmology(), z, z0, method; integrator = integrator)
		$(name)(U::AbstractUnitSystem, z::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, defaultCosmology(), z, method; integrator = integrator)
		$(name)(U::AbstractUnitSystem, a::ScaleFactor, a0::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, defaultCosmology(), a, a0, method; integrator = integrator)
		$(name)(U::AbstractUnitSystem, a::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, defaultCosmology(), a, method; integrator = integrator)
		$(name)(z::Redshift, z0::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(defaultCosmology(), z, z0, method; integrator = integrator)
		$(name)(z::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(defaultCosmology(), z, method; integrator = integrator)
		$(name)(a::ScaleFactor, a0::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(defaultCosmology(), a, a0, method; integrator = integrator)
		$(name)(a::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(defaultCosmology(), a, method; integrator = integrator)

		Base.eltype(::$(name){T}) where {T} = T

		Redshift{Z}(x::$(name), method::AbstractConversionMethod = ConversionInterpolation(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {Z} = Redshift{Z}(inverseRedshift(method, getfield(x.cosmology, :cosmology), x.cosmology.toRedshift.$(table.value), Val($(table)), $(toTable)(x.value), integrator))
		Redshift(x::$(name), method::AbstractConversionMethod = ConversionInterpolation(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = Redshift{eltype(x)}(x, method; integrator = integrator)
		ScaleFactor{A}(x::$(name), method::AbstractConversionMethod = ConversionInterpolation(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {A} = Redshift{A}(x, method; integrator = integrator) |> ScaleFactor
		ScaleFactor(x::$(name), method::AbstractConversionMethod = ConversionInterpolation(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = Redshift{eltype(x)}(x, method; integrator = integrator) |> ScaleFactor

		Base.convert(::Type{Redshift{Z}}, x::$(name)) where {Z} = x |> Redshift{Z}
		Base.convert(::Type{Redshift}, x::$(name)) = x |> Redshift
		Base.convert(::Type{ScaleFactor{A}}, x::$(name)) where {A} = x |> ScaleFactor{A}
		Base.convert(::Type{ScaleFactor}, x::$(name)) = x |> ScaleFactor
		Base.convert(::Type{$(name){S}}, z::Redshift, cosmology::CosmologicalModel) where {S} = $(name)(CosmologicalModel{S}(cosmology), convert(Redshift{S}, z))
		Base.convert(::Type{$(name)}, z::Redshift, cosmology::CosmologicalModel) = convert($(name){eltype(cosmology)}, z, cosmology)
		Base.convert(::Type{$(name){S}}, a::ScaleFactor, cosmology::CosmologicalModel) where {S} = $(name)(CosmologicalModel{S}(cosmology), a)
		Base.convert(::Type{$(name)}, a::ScaleFactor, cosmology::CosmologicalModel) = convert($(name){eltype(cosmology)}, a, cosmology)

		$(name){T}(x::$(name); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = $(name){T}(CosmologicalModel{T}(x.cosmology; integrator = integrator), T(x.value))

		Base.convert(::Type{S}, x::$(abstractType)) where {T, S <: $(name){T}} = begin
			x isa S && return x
			converted = $(name){T}(x)
			converted isa S || throw(ArgumentError(string("A measure of type ", typeof(x), " cannot be converted to ", S, ", because their unit systems differ.")))
			return converted
		end

		# measures promote only within the same unit system
		Base.promote_rule(::Type{$(name){T₁, M₁, T₁}}, ::Type{$(name){T₂, M₂, T₂}}) where {T₁, M₁, T₂, M₂} = $(name){promote_type(T₁, T₂)}
		Base.promote_rule(::Type{$(name){T₁, M₁, $(quantityType){T₁}}}, ::Type{$(name){T₂, M₂, $(quantityType){T₂}}}) where {T₁, M₁, T₂, M₂} = $(name){promote_type(T₁, T₂)}
	end)
end


@doc """
	_measureFamilies

Properties of the two families of measures, distances and times, keyed by their abstract supertype, read by [`Cosmos.@measureType`](@ref) when it is expanded:
- `quantityType` [`Symbol`]: the concrete `Quantity` type of a stored `Unitful` value (`DistanceQuantity` or `TimeQuantity`)
- `dimensionType` [`Symbol`]: the `Unitful` dimension accepted by the constructors (`Length` or `Time`)
- `storageUnit` [`Unitful.FreeUnits`]: the unit of a stored `Unitful` value (Mpc or yr)
A stored plain number is in S.I. units (m or s).
"""
const _measureFamilies = (
	AbstractDistanceMeasure = (quantityType = :DistanceQuantity, dimensionType = :Length, storageUnit = u"Mpc"),
	AbstractTimeMeasure = (quantityType = :TimeQuantity, dimensionType = :Time, storageUnit = u"yr"),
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


@doc """
	_forwardConversion(method, forward, U, cosmology, z, z0, integrator)

Value of the forward conversion `forward` (one of the functions `_redshiftTo…`) of a measure, in the unit system `U`, for a source at `z` and an observer at `z0`.
With [`ConversionQuadrature`](@ref), it integrates with Integrals.jl, with the algorithm `integrator`, for the background cosmology of the model, and with [`ConversionInterpolation`](@ref), it interpolates the tables of the model (field `fromRedshift`) and ignores `integrator`.
It serves the constructors of the measure types.
"""
@inline _forwardConversion(::ConversionQuadrature, forward::F, U::AbstractUnitSystem, cosmology::CosmologicalModel, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) where {F} = forward(U, getfield(cosmology, :cosmology), z, z0, integrator)
@inline _forwardConversion(::ConversionInterpolation, forward::F, U::AbstractUnitSystem, cosmology::CosmologicalModel, z::Real, z0::Real, ::AbstractIntegralAlgorithm) where {F} = forward(U, getfield(cosmology, :cosmology), cosmology.fromRedshift, z, z0)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	@measureConversions Name₁ Name₂ …

Define the conversions between the measures `Name₁`, `Name₂`, … of one family, already defined by [`Cosmos.@measureType`](@ref), for every ordered pair of distinct types.
For a measure `x` of type `Name₀` and a type `Name ≠ Name₀` of the list, they are:
- `Name{T}(x; integrator)` and `Name{T}(x, method; integrator)`, which also convert the model to the element type `T`
- `Name(x; integrator)` and `Name(x, method; integrator)`
- `convert(Name, x)`
They go through the redshift of `x`, with the conversion method `method` for both steps when it is given, and keep the unit system of `x`.
A measure is not converted to its own type here: `Name{T}(x)` for `x` of type `Name` is generated by `@measureType`, and `convert(Name, x)` is then the identity of `Base`.

# Input
- `Name₁`, `Name₂`, … [`Symbol`]: the names of the measure types of the family

# Exceptions
- `ArgumentError`, when the macro is expanded, if an argument is not a name
"""
macro measureConversions(measures...)
	all(measure -> measure isa Symbol, measures) || throw(ArgumentError("The measures must be given by the names of their types, but they are $(join(measures, ", "))."))
	definitions = Expr(:block)
	for name ∈ measures, name₀ ∈ measures
		name === name₀ && continue
		push!(definitions.args, quote
			$(name){T}(x::$(name₀); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = $(name)(getUnitSystem(x), CosmologicalModel{T}(x.cosmology; integrator = integrator), Redshift{T}(x; integrator = integrator); integrator = integrator)
			$(name){T}(x::$(name₀), method::AbstractConversionMethod; integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = $(name)(getUnitSystem(x), CosmologicalModel{T}(x.cosmology; integrator = integrator), Redshift{T}(x, method; integrator = integrator), method; integrator = integrator)
			$(name)(x::$(name₀); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(getUnitSystem(x), x.cosmology, Redshift(x; integrator = integrator); integrator = integrator)
			$(name)(x::$(name₀), method::AbstractConversionMethod; integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(getUnitSystem(x), x.cosmology, Redshift(x, method; integrator = integrator), method; integrator = integrator)
			Base.convert(::Type{$(name)}, x::$(name₀)) = $(name)(x)
		end)
	end
	return esc(definitions)
end


###################################################################################################
#                                        distance measures                                        #
###################################################################################################


const _docDistanceMeasure = """
See [`Cosmos.AbstractDistanceMeasure`](@ref) for the constructors and conversions shared by all distance measures.

# Fields
- `cosmology` [`M`]: the cosmological model used as reference
- `value` [`V`]: the distance, a `T` in m or a `DistanceQuantity{T}` in Mpc

# Parameters
- `T`: the element type, that of the model
- `M`: the type of the model
- `V`: the type of the stored value, `T` (unitless) or `DistanceQuantity{T}` (unitful)

# Reference
	"Distance measures in cosmology"
	D. Hogg
	arXiv:astro-ph/9905116
"""


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistanceLightTravel{T, M, V}

Convenient object to help with distance measures conversions.
The light-travel distance corresponds to the time light from a given object would take to reach an observer.

$(_docDistanceMeasure)
"""
@measureType(DistanceLightTravel <: AbstractDistanceMeasure, _redshiftToLightTravelDistance, :lookback, _lightTravelToLookback)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistanceComoving{T, M, V}

Convenient object to help with distance measures conversions.
The comoving distance is the distance between any two points in the reference frame of the Hubble flow.
It is defined as:

	d_c = R_H ∫ dz / E(z)

between any two points z1 and z2.

$(_docDistanceMeasure)
"""
@measureType(DistanceComoving <: AbstractDistanceMeasure, _redshiftToComovingDistance, :comoving, identity)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistanceLuminosity{T, M, V}

Convenient object to help with distance measures conversions.
The luminosity distance is related to the flux (Φ) and the bolometric luminosity (L) as: d_L = sqrt(L / 4πΦ).

$(_docDistanceMeasure)
"""
@measureType(DistanceLuminosity <: AbstractDistanceMeasure, _redshiftToLuminosityDistance, :luminosity, identity)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistanceAngularDiameter{T, M, V}

Convenient object to help with distance measures conversions.
The angular diameter distance is the ratio of an object's transverse length to its angular size.
It relates to the transverse comoving distance in the following way:

	d_a = d_m / (1 + z)

$(_docDistanceMeasure)
"""
@measureType(DistanceAngularDiameter <: AbstractDistanceMeasure, _redshiftToAngularDiameterDistance, :angularDiameter, identity)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistanceTransverseComoving{T, M, V}

Convenient object to help with distance measures conversions.
For two objects at the same redshift separated by a given angle, the transverse comoving distance depends on the curvature:

	d_m = d_c	if  Ωk=0
	d_m = R_H sinh(sqrt(Ωk) d_c / R_H) / sqrt(Ωk)	if  Ωk>0
	d_m = R_H sin(sqrt(|Ωk|) d_c / R_H) / sqrt(|Ωk|)	if  Ωk<0

$(_docDistanceMeasure)
"""
@measureType(DistanceTransverseComoving <: AbstractDistanceMeasure, _redshiftToTransverseComovingDistance, :transverseComoving, identity)



# ----------------------------------------------------------------------------------------------- #
#
# conversions between the distance measures, once all of them are defined
@measureConversions DistanceLightTravel DistanceComoving DistanceLuminosity DistanceAngularDiameter DistanceTransverseComoving



###################################################################################################
#                                          time measures                                          #
###################################################################################################


const _docTimeMeasure = """
	See [`Cosmos.AbstractTimeMeasure`](@ref) for the constructors and conversions shared by all time measures.

	# Fields
	- `cosmology` [`M`]: the cosmological model used as reference
	- `value` [`V`]: the time, a `T` in s or a `TimeQuantity{T}` in yr

	# Parameters
	- `T`: the element type, that of the model
	- `M`: the type of the model
	- `V`: the type of the stored value, `T` (unitless) or `TimeQuantity{T}` (unitful)

	# Reference
		"Distance measures in cosmology"
		D. Hogg
		arXiv:astro-ph/9905116
	"""


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	TimeLookback{T, M, V}

Convenient object to help with time measures conversions.
The lookback time corresponds to the time difference between the universe's age at two redshifts.

	t_l = t_H ∫ dz / E(z) / (1 + z)

between any two points z1 and z2.

$(_docTimeMeasure)
"""
@measureType(TimeLookback <: AbstractTimeMeasure, _redshiftToLookbackTime, :lookback, identity)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	TimeConformal{T, M, V}

Convenient object to help with time measures conversions.
The conformal time is the time in the frame of the Hubble flow.
It is defined as:

	t_c = ∫ dt / a(t)

between any two points z1 and z2.

$(_docTimeMeasure)
"""
@measureType(TimeConformal <: AbstractTimeMeasure, _redshiftToConformalTime, :comoving, _conformalToComoving)


# ----------------------------------------------------------------------------------------------- #
#
# conversions between the time measures, once all of them are defined
@measureConversions TimeLookback TimeConformal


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
