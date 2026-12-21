# ----------------------------------------------------------------------------------------------- #
#
@doc """
	_elementType(cosmo)

Element type of a `Cosmology.jl` object, i.e. the type of its parameters.
It is an internal function, instead of a method of `Base.eltype`, because this package does not own `Cosmology.AbstractCosmology`.

# Input
- `cosmo` [`AbstractCosmology`]: the `Cosmology.jl` object

# Output
- `Type{<: Real}`: the type of the dimensionless Hubble parameter `cosmo.h`
"""
@inline _elementType(cosmo::AbstractCosmology) = typeof(cosmo.h)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	_convertCosmology(T, cosmo)

Copy of a `Cosmology.jl` object (`FlatLCDM`, `OpenLCDM`, `ClosedLCDM`, `FlatWCDM`, `OpenWCDM` or `ClosedWCDM`) with its parameters converted to the element type `T`.
It is an internal function, instead of methods of `Base.convert`, because this package does not own the types of `Cosmology.jl`.

# Input
- `T` [`Type{<: Real}`]: the element type of the copy
- `cosmo` [`AbstractCosmology`]: the `Cosmology.jl` object

# Output
- `AbstractCosmology`: the type of `cosmo` with parameter `T` (e.g. `FlatLCDM{T}`)
"""
function _convertCosmology end

for C ∈ (:FlatLCDM, :OpenLCDM, :ClosedLCDM, :FlatWCDM, :OpenWCDM, :ClosedWCDM)
	@eval _convertCosmology(::Type{T}, cosmo::$(C)) where {T <: Real} = begin
		values = Tuple([convert(T, getfield(cosmo, field)) for field ∈ fieldnames(typeof(cosmo))])
		return $(C){T}(values...)
	end
end


# ----------------------------------------------------------------------------------------------- #
