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


# ----------------------------------------------------------------------------------------------- #
