export
	DarkMatterCold,
	DarkMatterWarm,
	DarkMatterHot

public
	AbstractDarkMatter


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	AbstractDarkMatter

Trait for the kind of dark matter of a [`CosmologicalModel`](@ref), a type parameter of the model given by the keyword `darkMatterModel` of its constructors (default `DarkMatterCold()`).
Its subtypes are [`DarkMatterCold`](@ref), [`DarkMatterWarm`](@ref) and [`DarkMatterHot`](@ref).
In the usual classification, cold, warm and hot dark matter were respectively non-relativistic, mildly relativistic and relativistic when they decoupled (hot dark matter is, e.g., light neutrinos).
**The trait does not change the expansion rate**: every background treats all dark matter as pressureless matter, part of `Ωm` (see [`Cosmos.AbstractBackground`](@ref)); this is the standard description of cold dark matter, while the relativistic early phase of warm and hot dark matter is not modelled.
It exists for dispatch, in methods that depend on the kind of dark matter, and it is tested by [`isCold`](@ref), [`isWarm`](@ref) and [`isHot`](@ref), and returned by [`getDarkMatter`](@ref).
"""
abstract type AbstractDarkMatter end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DarkMatterCold()

Cold dark matter, non-relativistic when it decoupled; the default of [`CosmologicalModel`](@ref) (see [`Cosmos.AbstractDarkMatter`](@ref)).
"""
struct DarkMatterCold <: AbstractDarkMatter
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DarkMatterWarm()

Warm dark matter, mildly relativistic when it decoupled (see [`Cosmos.AbstractDarkMatter`](@ref), also for what the trait does not change).
"""
struct DarkMatterWarm <: AbstractDarkMatter
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DarkMatterHot()

Hot dark matter, relativistic when it decoupled, e.g. light neutrinos (see [`Cosmos.AbstractDarkMatter`](@ref), also for what the trait does not change).
"""
struct DarkMatterHot <: AbstractDarkMatter
end


# ----------------------------------------------------------------------------------------------- #
