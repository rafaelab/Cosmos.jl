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


@doc """
	MaybeUnit

Useful alias for type definition.
To prevent conflicts, this is not exported.
"""
const MaybeUnit{T <: Number} = Union{Real, T}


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

Concrete `Unitful` quantity types used to store times (in Gyr, like every time of the package).
Using concrete types (instead of `Length{T}` / `Time{T}`, which leave the unit free) keeps the time measures type-stable.
"""
const TimeQuantity{T} = Quantity{T, 𝐓, typeof(u"Gyr")}


###################################################################################################
#                                          unit systems                                           #
###################################################################################################


@doc """
	ɄnitSys

The unitless system of UnitToggler.jl, `UnitlessSystem()`, identical to `Cosmonstants.ɄnitSys`.
Functions called with it take and return plain numbers, which are S.I. values: metres, seconds, kilograms, etc.
"""
const ɄnitSys = UnitlessSystem()


@doc """
	UnitSys

The unitful system of UnitToggler.jl, `UnitfullSystem()`, identical to `Cosmonstants.UnitSys`.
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
	_toPreferredUnits(U, x)

Express a quantity `x` computed in the unit system `U` in the preferred units of `Unitful` (S.I. by default): `upreferred(x)` for `UnitSys` (e.g. kg m⁻³ for a density), and `x` itself, already a number in S.I. units, for `ɄnitSys`.
It serves the density functions.
"""
@inline _toPreferredUnits(::UnitfullSystem, x::AbstractQuantity) = upreferred(x)
@inline _toPreferredUnits(::UnitlessSystem, x::Real) = x


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	_toStorage(U, T, x, unit)

Value stored by a measure built from `x` in the unit system `U`, with element type `T`.
For `ɄnitSys`, `x` is a plain number in S.I. units, stored as `T(x)`.
For `UnitSys`, `x` is a `Unitful` quantity, stored in `unit` (Mpc for distances, Gyr for times).
It serves the inner constructors of the measure types.
"""
@inline _toStorage(::UnitlessSystem, ::Type{T}, x::Real, ::Units) where {T} = T(x)
@inline _toStorage(::UnitfullSystem, ::Type{T}, x::AbstractQuantity, unit::Units) where {T} = T(ustrip(uconvert(unit, x))) * unit


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	rH_h

Present-day Hubble distance ``c / H_0`` in Mpc.
"""
const rH_h = uconvert(u"Mpc", getUnitSystemModule(UnitSys).c_0 / (100 * u"km/s/Mpc"))


@doc """
	tH_h

Present-day Hubble time ``1 / H_0`` in Gyr.
"""
const tH_h = uconvert(u"Gyr", 1 / (100 * u"km/s/Mpc"))


@doc """
	H0_h

Present-day Hubble constant ``H_0`` in s⁻¹, as a plain number, for `h = 1` (i.e. ``H_0 = 100`` km s⁻¹ Mpc⁻¹).
"""
const H0_h = ustrip(u"s^-1", 100 * u"km/s/Mpc")


# ----------------------------------------------------------------------------------------------- #
