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
	_toUnitSystem(U, x, unitSI, unit)

Express the `Unitful` quantity `x` (e.g., a result of `Cosmology.jl`) in the unit system `U`.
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
@inline _toUnitSystem(::UnitfullSystem, x::AbstractQuantity, ::Units, unit::Units) = uconvert(unit, x)
@inline _toUnitSystem(::UnitlessSystem, x::AbstractQuantity, unitSI::Units, ::Units) = ustrip(unitSI, x)


# ----------------------------------------------------------------------------------------------- #
