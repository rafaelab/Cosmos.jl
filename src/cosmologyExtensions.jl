# ----------------------------------------------------------------------------------------------- #
#
@doc """
	eltype(cosmo::AbstractCosmology)

Element type of a `Cosmology.jl` object, i.e. the type of its parameters.
This method extends `Base.eltype` to `Cosmology.AbstractCosmology`, a type this package does not own.

# Input
- `cosmo` [`AbstractCosmology`]: the `Cosmology.jl` object

# Output
- `Type{<: Real}`: the type of the dimensionless Hubble parameter `cosmo.h`
"""
@inline Base.eltype(cosmo::AbstractCosmology) = typeof(cosmo.h)


# ----------------------------------------------------------------------------------------------- #
#
for C ∈ (:FlatLCDM, :OpenLCDM, :ClosedLCDM, :FlatWCDM, :OpenWCDM, :ClosedWCDM)
	name = string(C)
	@eval begin
		@doc """
			convert(::Type{T}, cosmo::$($(name)))
			convert(::Type{$($(name)){T}}, cosmo::$($(name)))

		Convert the parameters of a `Cosmology.$($(name))` object to the element type `T`.
		**Both methods return a `$($(name)){T}`**: `convert(T, cosmo)` does not return a `T`, unlike other methods of `Base.convert`.
		These methods extend `Base.convert` to a type this package does not own.
		"""
		Base.convert(::Type{T}, cosmo::$(C){T₀}) where {T <: Real, T₀} = begin
			fields = fieldnames(typeof(cosmo))
			values = Tuple([convert(T, getfield(cosmo, field)) for field ∈ fields])
			return $(C){T}(values...)
		end

		Base.convert(::Type{$(C){T}}, cosmo::$(C){T₀}) where {T, T₀} = begin
			return convert(T, cosmo)
		end

		@doc """
			promote_rule(::Type{$($(name)){T₁}}, ::Type{$($(name)){T₂}})

		Promotion rule for `Cosmology.$($(name))` objects: the element types are promoted.
		This method extends `Base.promote_rule` to a type this package does not own.
		"""
		Base.promote_rule(::Type{$(C){T₁}}, ::Type{$(C){T₂}}) where {T₁, T₂} = begin
			return $(C){promote_type(T₁, T₂)}
		end
	end
end


# ----------------------------------------------------------------------------------------------- #
