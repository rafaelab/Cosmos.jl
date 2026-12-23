export
	UniverseGeometryFlat,
	UniverseGeometryOpen,
	UniverseGeometryClosed

public
	AbstractUniverseGeometry


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	AbstractUniverseGeometry

Trait for the spatial geometry of a [`CosmologicalModel`](@ref), a type parameter of the model fixed by the sign of the curvature density parameter ``\Omega_k`` at construction.
Its subtypes are [`UniverseGeometryFlat`](@ref) (``\Omega_k = 0``), [`UniverseGeometryOpen`](@ref) (``\Omega_k > 0``: negative spatial curvature, hyperbolic spatial sections) and [`UniverseGeometryClosed`](@ref) (``\Omega_k < 0``: positive spatial curvature, spherical spatial sections of finite volume).
It is tested by [`isFlat`](@ref), [`isOpen`](@ref) and [`isClosed`](@ref), and returned by [`getGeometry`](@ref).
"""
abstract type AbstractUniverseGeometry end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	UniverseGeometryFlat()

Flat spatial geometry, ``\Omega_k = 0`` (see [`Cosmos.AbstractUniverseGeometry`](@ref)).
"""
struct UniverseGeometryFlat <: AbstractUniverseGeometry
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	UniverseGeometryOpen()

Open spatial geometry, ``\Omega_k > 0``: negative spatial curvature, hyperbolic spatial sections (see [`Cosmos.AbstractUniverseGeometry`](@ref)).
"""
struct UniverseGeometryOpen <: AbstractUniverseGeometry
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	UniverseGeometryClosed()

Closed spatial geometry, ``\Omega_k < 0``: positive spatial curvature, spherical spatial sections of finite volume (see [`Cosmos.AbstractUniverseGeometry`](@ref)).
"""
struct UniverseGeometryClosed <: AbstractUniverseGeometry
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	_geometryFromCurvature(Ωk)

The geometry trait for the curvature density parameter `Ωk`: `UniverseGeometryFlat()` if it is zero, `UniverseGeometryOpen()` if it is positive, and `UniverseGeometryClosed()` if it is negative.
It serves the constructor of [`CosmologicalModel`](@ref), which fixes the geometry as a type parameter.
Its return type depends on the value of `Ωk`, so that it is not type-stable; a model calls it only at construction.
"""
function _geometryFromCurvature(Ωk::Real)
	return iszero(Ωk) ? UniverseGeometryFlat() : Ωk > 0 ? UniverseGeometryOpen() : UniverseGeometryClosed()
end


# ----------------------------------------------------------------------------------------------- #
