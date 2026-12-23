public
	ɄnitSys,
	UnitSys


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	Maybe{T}

Useful alias for type definition.
To prevent conflicts, this is not exported.
"""
const Maybe{T} = Union{Nothing, T}


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistanceQuantity{T <: Real}

Concrete `Unitful` quantity types used to store distances (in Mpc).
Using concrete types (instead of `Length{T}` / `Time{T}`, which leave the unit free) keeps the distance measures type-stable.
"""
const DistanceQuantity{T} = Quantity{T, 𝐋, typeof(u"Mpc")}


@doc """
	TimeQuantity{T <: Real}

Concrete `Unitful` quantity types used to store times (in yr).
Using concrete types (instead of `Length{T}` / `Time{T}`, which leave the unit free) keeps the time measures type-stable.
"""
const TimeQuantity{T} = Quantity{T, 𝐓, typeof(u"yr")}


###################################################################################################
#                                          unit systems                                           #
###################################################################################################


@doc """
	ɄnitSys

The unitless system of UnitToggler.jl, `UnitlessSystem()`.
Functions called with it take and return plain numbers, which are S.I. values: metres, seconds, kilograms, etc.
"""
const ɄnitSys = UnitlessSystem()


@doc """
	UnitSys

The unitful system of UnitToggler.jl, `UnitfullSystem()`.
Functions called with it take and return `Unitful` quantities.
It is the default of the functions whose arguments do not determine the unit system (e.g., the distance between two redshifts).
"""
const UnitSys = UnitfullSystem()


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	toUnitSystem(U, x, unitSI, unit)

Express the `Unitful` quantity `x` (e.g., a quantity computed by the integrals of this package) in the unit system `U`.
For `UnitSys`, `x` is converted to `unit`, usually a unit customary in cosmology (e.g., Mpc or Gyr).
For `ɄnitSys`, `x` is converted to the S.I. unit `unitSI` and stripped.

# Input
- `U` [`AbstractUnitSystem`]: the unit system of the output
- `x` [`AbstractQuantity`]: the quantity
- `unitSI` [`Units`]: the S.I. unit of the quantity, used by `ɄnitSys`
- `unit` [`Units`]: the unit of the output, used by `UnitSys`

# Output
- `Real`: the value in `unitSI`, for `ɄnitSys`
- `AbstractQuantity`: the quantity in `unit`, for `UnitSys`
"""
@inline toUnitSystem(::UnitfullSystem, x::AbstractQuantity, ::Units, unit::Units) = uconvert(unit, x)
@inline toUnitSystem(::UnitlessSystem, x::AbstractQuantity, unitSI::Units, ::Units) = ustrip(unitSI, x)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	_doublePrecision(z)

Redshift `z` converted to at least double precision (`Float64`, or a wider type such as `BigFloat`), to form the limits of the integrals passed to Integrals.jl.
The integrals are computed in the precision of the integration limits, with the relative tolerance `√eps` of that precision (see `Cosmos._integrateScaleFactor`), so the integrals of a `Float32` model would be accurate only to about 10⁻⁵.
With double-precision limits, they are accurate to the rounding of the result to the element type of the model; the parameters of the cosmology are unchanged.
For `Float64` and wider types, `z` is returned unchanged.
"""
@inline _doublePrecision(z::Real) = convert(promote_type(typeof(z), Float64), z)


# ----------------------------------------------------------------------------------------------- #
