export
	getUnitSystem,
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
A distance measure stores a distance together with the `CosmologicalModel` used to relate it to redshift and the redshift of the observer.
The constructors and conversions below exist for every subtype; `DistanceType` and `DistanceType₂` stand for two different subtypes.

The distance is either a plain number, in metres (S.I.), or a `Unitful` quantity, stored in Mpc.
A measure built from a distance keeps its unit system, and one built from redshifts or scale factors uses the unit system `U`, `ɄnitSys` or `UnitSys` (default `UnitSys`).
`getUnitSystem(d)` returns the unit system of a measure `d`.

`DistanceType(cosmology, z, z0)` is the distance of a source at redshift `z` for an observer at redshift `z0`, integrated with Integrals.jl at each call, directly between the two redshifts (see [`Cosmos._convertRedshiftToMeasure`](@ref) and [`Cosmos._mapMeasure`](@ref)); it accepts any redshifts greater than -1.
With the last argument `ConversionInterpolation()`, it is instead interpolated in the tables of the model, which is faster and less accurate (see [`Cosmos.AbstractConversionMethod`](@ref)).
It is positive for `z > z0` and negative for `z < z0`.
`DistanceType(cosmology, z)` is `DistanceType(cosmology, z, Redshift(0))`, the distance of a source at `z` for a present-day observer.
For an observer at `z0 ≠ 0`, the luminosity distance is `(1 + z) d_M / (1 + z0)²`, with `d_M` the transverse comoving distance between `z0` and `z` (see [`Cosmos._mapMeasure`](@ref)).
The measure stores the redshift of the observer in its field `observer`: `z0` for `DistanceType(cosmology, z, z0)`, and `0` for `DistanceType(cosmology, z)` and for a distance given directly.

Redshifts are the roots of the measure on the tables of the model (see [`Cosmos._convertMeasureToRedshift`](@ref)); with the last argument `ConversionQuadrature()`, the root is found again with the integrals.
Not every distance increases with the redshift: the angular-diameter distance has a maximum (at `z ≈ 1.6` for `Ωm ≈ 0.3`), and in strongly closed models the transverse comoving and luminosity distances have one too; the conversion to redshift returns **the smallest redshift with the given distance**, so that an angular-diameter distance computed beyond its maximum converts back to the redshift on the near side (see [`ConversionInterpolation`](@ref)).
Both methods assume a present-day observer, so the conversions to `Redshift` and `ScaleFactor` and between measures are restricted to measures with `observer = 0`, and throw an `ArgumentError` for a measure built from redshifts or scale factors with `z0 ≠ 0`.
Conversions between measures go through the redshift: `DistanceType₂(d)` and `d |> DistanceType₂` are `DistanceType₂(getUnitSystem(d), d.cosmology, Redshift(d))`, and `DistanceType₂(d, method)` uses `method` for both steps.
It is a scalar in broadcasting.

# Constructors
	DistanceType(cosmology, d)
	DistanceType{T}(cosmology, d, observer)
	DistanceType(U, cosmology, z, z0, method; integrator)
	DistanceType(U, cosmology, z, method; integrator)
	DistanceType(U, cosmology, a, a0, method; integrator)
	DistanceType(U, cosmology, a, method; integrator)
	DistanceType(cosmology, z, z0, method; integrator)
	DistanceType(cosmology, z, method; integrator)
	DistanceType(cosmology, a, a0, method; integrator)
	DistanceType(cosmology, a, method; integrator)
- `U` [`AbstractUnitSystem`]: the unit system of the distance, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model; when omitted, the default model is used (see `Cosmos.setDefaultCosmology`)
- `d` [`Real` or `Length`]: the distance; a `Real` is taken in metres
- `observer` [`Real`]: the redshift of the observer, stored in the element type `T`, greater than -1 (default `0`)
- `z` [`Redshift`]: the redshift of the source
- `z0` [`Redshift`]: the redshift of the observer
- `a`, `a0` [`ScaleFactor`]: the scale factors of the source and of the observer, converted to redshifts
- `method` [`AbstractConversionMethod`]: [`ConversionQuadrature`](@ref) or [`ConversionInterpolation`](@ref) (default `ConversionQuadrature()`)
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: keyword, the algorithm of Integrals.jl for the integrals of `ConversionQuadrature` and of the tables of a model rebuilt in another element type (default `QuadGKJL()`; other one-dimensional algorithms are available with `using Integrals`)
- `T` [`Type{<: Real}`]: the element type; `DistanceType{T}(cosmology, d, observer)` requires `T == eltype(cosmology)`, while `DistanceType{T}(d)` and `DistanceType₂{T}(d)` below convert the model to `T`

Conversions of a distance `d`, where `method` is optional (default `ConversionInterpolation()` for the redshift):

	Redshift(d, method; integrator)
	Redshift{T}(d, method; integrator)
	ScaleFactor(d, method; integrator)
	ScaleFactor{T}(d, method; integrator)
	DistanceType₂(d, method; integrator)
	DistanceType₂{T}(d, method; integrator)
	DistanceType{T}(d; integrator)
	DistanceType(d)

`DistanceType{T}(d)` changes the element type of the distance, of the redshift of its observer and of its model (see [`CosmologicalModel`](@ref)), keeping the unit system, and `DistanceType(d)` returns `d` itself.
A measure changes only through these explicit constructors: there are no `convert` methods or promotion rules for measures, because Julia calls `convert` implicitly (e.g. in `push!` into a vector of another measure type), where it would silently change the physical quantity or rebuild the model.
`convert(S, d)` therefore returns `d` if it is already an `S`, and throws a `MethodError` otherwise.

# Exceptions
- `DomainError` from the conversions to redshift if the distance is negative, `NaN`, or above the maximum of its increasing branch or of the tables of the model, and from `ConversionInterpolation` if `z` or `z0` lies outside the tables (`z < 0` or beyond their last redshift)
- `ArgumentError` from the conversions to `Redshift` and `ScaleFactor` and between measures if the observer of `d` is not at `z0 = 0`
- `DomainError` from `DistanceType{T}(cosmology, d, observer)` if `observer`, converted to `T`, is not greater than -1 (including `NaN`)

# Example
```julia
cosmo = CosmologyPlanck()
d = DistanceComoving(cosmo, Redshift(1.)) # d = 3371.5 Mpc
Redshift(d) # z ≈ 1
Redshift(d, ConversionQuadrature()) # z = 1, to the accuracy of the integral
d |> DistanceAngularDiameter # d ≈ 1685.8 Mpc
DistanceComoving(cosmo, Redshift(1.), ConversionInterpolation()) # d ≈ 3371.5 Mpc, interpolated
DistanceComoving(Cosmos.ɄnitSys, cosmo, Redshift(1.)) # d ≈ 1.04e26, in metres
dL = DistanceLuminosity(cosmo, Redshift(1.), Redshift(0.5)) # source at z = 1, observer at z = 0.5
Redshift(dL) # ArgumentError: the observer is not at z0 = 0
```
"""
abstract type AbstractDistanceMeasure end




@doc """
	AbstractTimeMeasure

Abstract supertype for time measures: [`TimeLookback`](@ref) and [`TimeConformal`](@ref).
A time measure stores a time together with the `CosmologicalModel` used to relate it to redshift and the redshift of the observer.
The constructors and conversions below exist for every subtype; `TimeType` and `TimeType₂` stand for two different subtypes.

The time is either a plain number, in seconds (S.I.), or a `Unitful` quantity, stored in Gyr.
A measure built from a time keeps its unit system, and one built from redshifts or scale factors uses the unit system `U`, `ɄnitSys` or `UnitSys` (default `UnitSys`).
`getUnitSystem(t)` returns the unit system of a measure `t`.

`TimeType(cosmology, z, z0)` is the time between a source at redshift `z` and an observer at redshift `z0`, integrated with Integrals.jl at each call, directly between the two redshifts (see [`Cosmos._convertRedshiftToMeasure`](@ref) and [`Cosmos._mapMeasure`](@ref)); it accepts any redshifts greater than -1.
With the last argument `ConversionInterpolation()`, it is instead interpolated in the tables of the model, which is faster and less accurate (see [`Cosmos.AbstractConversionMethod`](@ref)).
It is positive for `z > z0` and negative for `z < z0`.
`TimeType(cosmology, z)` is `TimeType(cosmology, z, Redshift(0))`, the time between a source at `z` and a present-day observer.
The measure stores the redshift of the observer in its field `observer`: `z0` for `TimeType(cosmology, z, z0)`, and `0` for `TimeType(cosmology, z)` and for a time given directly.

Redshifts are the roots of the measure on the tables of the model (see [`Cosmos._convertMeasureToRedshift`](@ref)); with the last argument `ConversionQuadrature()`, the root is found again with the integrals.
Both methods assume a present-day observer, so the conversions to `Redshift` and `ScaleFactor` and between measures are restricted to measures with `observer = 0`, and throw an `ArgumentError` for a measure built from redshifts or scale factors with `z0 ≠ 0`.
Conversions between measures go through the redshift: `TimeType₂(t)` and `t |> TimeType₂` are `TimeType₂(getUnitSystem(t), t.cosmology, Redshift(t))`, and `TimeType₂(t, method)` uses `method` for both steps.
It is a scalar in broadcasting.

# Constructors
	TimeType(cosmology, t)
	TimeType{T}(cosmology, t, observer)
	TimeType(U, cosmology, z, z0, method; integrator)
	TimeType(U, cosmology, z, method; integrator)
	TimeType(U, cosmology, a, a0, method; integrator)
	TimeType(U, cosmology, a, method; integrator)
	TimeType(cosmology, z, z0, method; integrator)
	TimeType(cosmology, z, method; integrator)
	TimeType(cosmology, a, a0, method; integrator)
	TimeType(cosmology, a, method; integrator)
- `U` [`AbstractUnitSystem`]: the unit system of the time, `ɄnitSys` or `UnitSys` (default `UnitSys`)
- `cosmology` [`CosmologicalModel`]: the cosmological model; when omitted, the default model is used (see `Cosmos.setDefaultCosmology`)
- `t` [`Real` or `Time`]: the time; a `Real` is taken in seconds
- `observer` [`Real`]: the redshift of the observer, stored in the element type `T`, greater than -1 (default `0`)
- `z` [`Redshift`]: the redshift of the source
- `z0` [`Redshift`]: the redshift of the observer
- `a`, `a0` [`ScaleFactor`]: the scale factors of the source and of the observer, converted to redshifts
- `method` [`AbstractConversionMethod`]: [`ConversionQuadrature`](@ref) or [`ConversionInterpolation`](@ref) (default `ConversionQuadrature()`)
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: keyword, the algorithm of Integrals.jl for the integrals of `ConversionQuadrature` and of the tables of a model rebuilt in another element type (default `QuadGKJL()`; other one-dimensional algorithms are available with `using Integrals`)
- `T` [`Type{<: Real}`]: the element type; `TimeType{T}(cosmology, t, observer)` requires `T == eltype(cosmology)`, while `TimeType{T}(t)` and `TimeType₂{T}(t)` below convert the model to `T`

Conversions of a time `t`, where `method` is optional (default `ConversionInterpolation()` for the redshift):

	Redshift(t, method; integrator)
	Redshift{T}(t, method; integrator)
	ScaleFactor(t, method; integrator)
	ScaleFactor{T}(t, method; integrator)
	TimeType₂(t, method; integrator)
	TimeType₂{T}(t, method; integrator)
	TimeType{T}(t; integrator)
	TimeType(t)

`TimeType{T}(t)` changes the element type of the time, of the redshift of its observer and of its model (see [`CosmologicalModel`](@ref)), keeping the unit system, and `TimeType(t)` returns `t` itself.
A measure changes only through these explicit constructors: there are no `convert` methods or promotion rules for measures, because Julia calls `convert` implicitly (e.g. in `push!` into a vector of another measure type), where it would silently change the physical quantity or rebuild the model.
`convert(S, t)` therefore returns `t` if it is already an `S`, and throws a `MethodError` otherwise.

# Exceptions
- `DomainError` from the conversions to redshift if the time is negative, `NaN`, or above its value at the last redshift of the tables of the model, and from `ConversionInterpolation` if `z` or `z0` lies outside the tables (`z < 0` or beyond their last redshift)
- `ArgumentError` from the conversions to `Redshift` and `ScaleFactor` and between measures if the observer of `t` is not at `z0 = 0`
- `DomainError` from `TimeType{T}(cosmology, t, observer)` if `observer`, converted to `T`, is not greater than -1 (including `NaN`)

# Example
```julia
cosmo = CosmologyPlanck()
t = TimeLookback(cosmo, Redshift(1.)) # t ≈ 7.95 Gyr
Redshift(t) # z ≈ 1
TimeLookback(Cosmos.ɄnitSys, cosmo, Redshift(1.)) # t ≈ 2.48e17, in seconds
```
"""
abstract type AbstractTimeMeasure end


###################################################################################################
#                                 generation of the measure types                                 #
###################################################################################################


@doc """
	@measureType Name <: Supertype key

Define the measure type `Name` and its methods.
The supertype, `AbstractDistanceMeasure` or `AbstractTimeMeasure`, selects the family of the measure in [`Cosmos._measureFamilies`](@ref), which fixes the type of the stored value, its unit and the dimension accepted by the constructors.
A docstring placed before the call documents the type, whose `struct` is marked with `Base.@__doc__`.

The generated methods are those listed in the docstrings of [`Cosmos.AbstractDistanceMeasure`](@ref) and [`Cosmos.AbstractTimeMeasure`](@ref), except the conversions to the other measures of the family, which are generated by [`Cosmos.@measureConversions`](@ref):
- the inner constructor `Name{T}(cosmology, x, observer = zero(T))`, from a plain number (S.I.) or a `Unitful` quantity and the redshift of the observer, and `Name(cosmology, x)`, for an observer at `z0 = 0`
- the constructors from redshifts or scale factors, with or without a unit system and a model (the default model when omitted), and with an optional conversion method; they store the redshift of the observer, `0` when it is omitted
- `eltype`, and the conversions to `Redshift` and `ScaleFactor`, which require an observer at `z0 = 0` (see [`Cosmos._checkObserver`](@ref))
- the change of element type `Name{T}(x)`, which keeps the redshift of the observer, and the identity `Name(x)`

No `convert` method or promotion rule is generated: a measure changes only through these explicit constructors.

# Input
- `Name <: Supertype` [`Expr`]: the name of the type and its abstract supertype, a key of `_measureFamilies`
- `key` [`QuoteNode`]: the quoted key of the measure in [`Cosmos._mapMeasure`](@ref), e.g. `:comoving`, which selects its integral, scale and map in the conversions from redshifts ([`Cosmos._convertRedshiftToMeasure`](@ref)) and to redshifts ([`Cosmos._convertMeasureToRedshift`](@ref))

# Exceptions
- `ArgumentError`, when the macro is expanded, if the arguments do not have these forms or if the supertype is not a measure family
- `DomainError` from the generated inner constructor if the redshift of the observer, converted to `T`, is not greater than -1 (including `NaN`)

# Example
```julia
@measureType DistanceComoving <: AbstractDistanceMeasure :comoving
```
"""
macro measureType(declaration, key)
	Meta.isexpr(declaration, :(<:), 2) || throw(ArgumentError("The declaration of a measure type must have the form `Name <: Supertype`, but it is `$(declaration)`."))
	name, abstractType = declaration.args
	abstractType isa Symbol && haskey(_measureFamilies, abstractType) || throw(ArgumentError("The supertype $(abstractType) of $(name) is not a measure family; use one of $(join(keys(_measureFamilies), ", "))."))
	key isa QuoteNode && key.value ∈ (:comoving, :transverseComoving, :angularDiameter, :luminosity, :conformal, :lightTravel, :lookback) || throw(ArgumentError("The key of $(name) must be the quoted key of a measure, such as `:comoving`, but it is `$(key)`."))
	(; quantityType, dimensionType, storageUnit) = _measureFamilies[abstractType]

	return esc(quote
		Base.@__doc__ struct $(name){T <: Real, M <: CosmologicalModel, V <: Union{T, $(quantityType){T}}} <: $(abstractType)
			cosmology::M
			value::V
			observer::T

			$(name){T}(cosmology::CosmologicalModel{T}, x::MaybeUnit{$(dimensionType)}, observer::Real = zero(T)) where {T} = begin
				value = _toStorage(getUnitSystem(x), T, x, $(storageUnit))
				observer = T(observer)
				observer > -1 || throw(DomainError(observer, "The redshift of the observer must be greater than -1, but it is z0 = $(observer)."))
				return new{T, typeof(cosmology), typeof(value)}(cosmology, value, observer)
			end
		end

		$(name)(cosmology::CosmologicalModel{T}, x::MaybeUnit{$(dimensionType)}) where {T} = $(name){T}(cosmology, x)
		$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel{T}, z::Redshift, z0::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = $(name){T}(cosmology, T(_convertRedshiftToMeasure(method, Val($(key)), U, cosmology, z.value, z0.value, integrator)), z0.value)
		$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel{T}, z::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = $(name)(U, cosmology, z, Redshift(zero(T)), method; integrator = integrator)
		$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel, a::ScaleFactor, a0::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, cosmology, Redshift(a), Redshift(a0), method; integrator = integrator)
		$(name)(U::AbstractUnitSystem, cosmology::CosmologicalModel, a::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, cosmology, Redshift(a), method; integrator = integrator)
		$(name)(cosmology::CosmologicalModel, z::Redshift, z0::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(UnitSys, cosmology, z, z0, method; integrator = integrator)
		$(name)(cosmology::CosmologicalModel, z::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(UnitSys, cosmology, z, method; integrator = integrator)
		$(name)(cosmology::CosmologicalModel, a::ScaleFactor, a0::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(UnitSys, cosmology, a, a0, method; integrator = integrator)
		$(name)(cosmology::CosmologicalModel, a::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(UnitSys, cosmology, a, method; integrator = integrator)
		$(name)(x::MaybeUnit{$(dimensionType)}) = $(name)(defaultCosmology(), x)
		$(name)(U::AbstractUnitSystem, z::Redshift, z0::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, defaultCosmology(), z, z0, method; integrator = integrator)
		$(name)(U::AbstractUnitSystem, z::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, defaultCosmology(), z, method; integrator = integrator)
		$(name)(U::AbstractUnitSystem, a::ScaleFactor, a0::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, defaultCosmology(), a, a0, method; integrator = integrator)
		$(name)(U::AbstractUnitSystem, a::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(U, defaultCosmology(), a, method; integrator = integrator)
		$(name)(z::Redshift, z0::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(defaultCosmology(), z, z0, method; integrator = integrator)
		$(name)(z::Redshift, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(defaultCosmology(), z, method; integrator = integrator)
		$(name)(a::ScaleFactor, a0::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(defaultCosmology(), a, a0, method; integrator = integrator)
		$(name)(a::ScaleFactor, method::AbstractConversionMethod = ConversionQuadrature(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(defaultCosmology(), a, method; integrator = integrator)

		Base.eltype(::$(name){T}) where {T} = T

		Redshift{Z}(x::$(name), method::AbstractConversionMethod = ConversionInterpolation(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {Z} = begin
			_checkObserver(x)
			return Redshift{Z}(_convertMeasureToRedshift(method, Val($(key)), x.cosmology, x.value, integrator))
		end

		Redshift(x::$(name), method::AbstractConversionMethod = ConversionInterpolation(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = Redshift{eltype(x)}(x, method; integrator = integrator)
		ScaleFactor{A}(x::$(name), method::AbstractConversionMethod = ConversionInterpolation(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {A} = Redshift{A}(x, method; integrator = integrator) |> ScaleFactor
		ScaleFactor(x::$(name), method::AbstractConversionMethod = ConversionInterpolation(); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = Redshift{eltype(x)}(x, method; integrator = integrator) |> ScaleFactor

		$(name)(x::$(name)) = x
		$(name){T}(x::$(name); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = $(name){T}(CosmologicalModel{T}(x.cosmology; integrator = integrator), T(x.value), x.observer)
	end)
end


@doc """
	_measureFamilies

Properties of the two families of measures, distances and times, keyed by their abstract supertype, read by [`Cosmos.@measureType`](@ref) when it is expanded:
- `quantityType` [`Symbol`]: the concrete `Quantity` type of a stored `Unitful` value (`DistanceQuantity` or `TimeQuantity`)
- `dimensionType` [`Symbol`]: the `Unitful` dimension accepted by the constructors (`Length` or `Time`)
- `storageUnit` [`Unitful.FreeUnits`]: the unit of a stored `Unitful` value (Mpc or Gyr)
A stored plain number is in S.I. units (m or s).
"""
const _measureFamilies = (
	AbstractDistanceMeasure = (quantityType = :DistanceQuantity, dimensionType = :Length, storageUnit = u"Mpc"),
	AbstractTimeMeasure = (quantityType = :TimeQuantity, dimensionType = :Time, storageUnit = u"Gyr"),
)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	@measureConversions Name₁ Name₂ …

Define the conversions between the measures `Name₁`, `Name₂`, … of one family, already defined by [`Cosmos.@measureType`](@ref), for every ordered pair of distinct types.
For a measure `x` of type `Name₀` and a type `Name ≠ Name₀` of the list, they are:
- `Name{T}(x; integrator)` and `Name{T}(x, method; integrator)`, which also convert the model to the element type `T`
- `Name(x; integrator)` and `Name(x, method; integrator)`
They go through the redshift of `x`, with the conversion method `method` for both steps when it is given, and keep the unit system of `x`.
They require a measure for an observer at `z0 = 0`, and check it before any conversion (see [`Cosmos._checkObserver`](@ref)).
No `convert` method is generated, so that Julia never changes a measure into another one implicitly.
A measure is not converted to its own type here: `Name{T}(x)` and `Name(x)` for `x` of type `Name` are generated by `@measureType`.

# Input
- `Name₁`, `Name₂`, … [`Symbol`]: the names of the measure types of the family

# Exceptions
- `ArgumentError`, when the macro is expanded, if an argument is not a name
- `ArgumentError` from the generated conversions if the observer of `x` is not at `z0 = 0`
"""
macro measureConversions(measures...)
	all(measure -> measure isa Symbol, measures) || throw(ArgumentError("The measures must be given by the names of their types, but they are $(join(measures, ", "))."))
	definitions = Expr(:block)
	for name ∈ measures, name₀ ∈ measures
		name === name₀ && continue
		push!(definitions.args, quote
			$(name){T}(x::$(name₀); integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = begin
				_checkObserver(x)
				return $(name)(getUnitSystem(x), CosmologicalModel{T}(x.cosmology; integrator = integrator), Redshift{T}(x; integrator = integrator); integrator = integrator)
			end

			$(name){T}(x::$(name₀), method::AbstractConversionMethod; integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T} = begin
				_checkObserver(x)
				return $(name)(getUnitSystem(x), CosmologicalModel{T}(x.cosmology; integrator = integrator), Redshift{T}(x, method; integrator = integrator), method; integrator = integrator)
			end

			$(name)(x::$(name₀); integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(getUnitSystem(x), x.cosmology, Redshift(x; integrator = integrator); integrator = integrator)
			$(name)(x::$(name₀), method::AbstractConversionMethod; integrator::AbstractIntegralAlgorithm = QuadGKJL()) = $(name)(getUnitSystem(x), x.cosmology, Redshift(x, method; integrator = integrator), method; integrator = integrator)
		end)
	end
	return esc(definitions)
end


@doc """
	_checkObserver(x)

Throw an `ArgumentError` unless the measure `x` (a subtype of `AbstractDistanceMeasure` or `AbstractTimeMeasure`) is measured by an observer at `z0 = 0`, its field `observer`.
The inversions on the tables of the model and their refinement with the integrals (see [`Cosmos._convertMeasureToRedshift`](@ref)) assume such an observer, so the redshift of a measure with `z0 ≠ 0` cannot be obtained from them.
It serves the conversions to `Redshift` and `ScaleFactor` generated by [`Cosmos.@measureType`](@ref) and the conversions between measures generated by [`Cosmos.@measureConversions`](@ref), which call it before any computation.

# Exceptions
- `ArgumentError` if `x.observer ≠ 0`
"""
function _checkObserver(x::Union{AbstractDistanceMeasure, AbstractTimeMeasure})
	iszero(x.observer) || throw(ArgumentError("The redshift of a $(nameof(typeof(x))) measured by an observer at z0 = $(x.observer) cannot be obtained: inversions and conversions between measures assume an observer at z0 = 0."))
	return nothing
end


###################################################################################################
#                                        distance measures                                        #
###################################################################################################


const _docDistanceMeasure = """
See [`Cosmos.AbstractDistanceMeasure`](@ref) for the constructors and conversions shared by all distance measures.

# Fields
- `cosmology` [`M`]: the cosmological model used as reference
- `value` [`V`]: the distance, a `T` in m or a `DistanceQuantity{T}` in Mpc
- `observer` [`T`]: the redshift `z0` of the observer; the conversions to redshift and to other measures require `z0 = 0`

# Parameters
- `T`: the element type, that of the model and of the redshift of the observer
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
@measureType(DistanceLightTravel <: AbstractDistanceMeasure, :lightTravel)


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
@measureType(DistanceComoving <: AbstractDistanceMeasure, :comoving)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistanceLuminosity{T, M, V}

Convenient object to help with distance measures conversions.
The luminosity distance is related to the flux (Φ) and the bolometric luminosity (L) as: d_L = sqrt(L / 4πΦ).

$(_docDistanceMeasure)
"""
@measureType(DistanceLuminosity <: AbstractDistanceMeasure, :luminosity)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistanceAngularDiameter{T, M, V}

Convenient object to help with distance measures conversions.
The angular diameter distance is the ratio of an object's transverse length to its angular size.
It relates to the transverse comoving distance in the following way:

	d_a = d_m / (1 + z)

It is not monotonic: it has a maximum (at z ≈ 1.6 for Ωm ≈ 0.3), and the conversion to redshift returns the smallest redshift with the given distance, on the near side of the maximum (see [`ConversionInterpolation`](@ref)).

$(_docDistanceMeasure)
"""
@measureType(DistanceAngularDiameter <: AbstractDistanceMeasure, :angularDiameter)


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
@measureType(DistanceTransverseComoving <: AbstractDistanceMeasure, :transverseComoving)



# ----------------------------------------------------------------------------------------------- #
#
# conversions between the distance measures, once all of them are defined
@measureConversions(DistanceLightTravel, DistanceComoving, DistanceLuminosity, DistanceAngularDiameter, DistanceTransverseComoving)



###################################################################################################
#                                          time measures                                          #
###################################################################################################


const _docTimeMeasure = """
	See [`Cosmos.AbstractTimeMeasure`](@ref) for the constructors and conversions shared by all time measures.

	# Fields
	- `cosmology` [`M`]: the cosmological model used as reference
	- `value` [`V`]: the time, a `T` in s or a `TimeQuantity{T}` in Gyr
	- `observer` [`T`]: the redshift `z0` of the observer; the conversions to redshift and to other measures require `z0 = 0`

	# Parameters
	- `T`: the element type, that of the model and of the redshift of the observer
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
@measureType(TimeLookback <: AbstractTimeMeasure, :lookback)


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
@measureType(TimeConformal <: AbstractTimeMeasure, :conformal)


# ----------------------------------------------------------------------------------------------- #
#
# conversions between the time measures, once all of them are defined
@measureConversions(TimeLookback, TimeConformal)



###################################################################################################
#                                       other methods                                             #
###################################################################################################



Base.broadcastable(x::AbstractDistanceMeasure) = Ref(x)
Base.broadcastable(x::AbstractTimeMeasure) = Ref(x)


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
