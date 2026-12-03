# ----------------------------------------------------------------------------------------------- #
# 
@doc """
Useful alias for type definition.
To prevent conflicts, this is not exported.
"""
const Maybe{T} = Union{Nothing, T}


# ----------------------------------------------------------------------------------------------- #
#
@doc """
Concrete `Unitful` quantity types used to store distances (in Mpc) and times (in yr).
Using concrete types (instead of `Length{T}` / `Time{T}`, which leave the unit free) keeps the distance and time measures type-stable.
"""
const DistanceQuantity{T} = Quantity{T, 𝐋, typeof(u"Mpc")}
const TimeQuantity{T} = Quantity{T, 𝐓, typeof(u"yr")}


# ----------------------------------------------------------------------------------------------- #
# 
for cosmologyType ∈ ("FlatLCDM", "OpenLCDM", "ClosedLCDM", "FlatWCDM", "OpenWCDM", "ClosedWCDM")
	@eval begin
		@doc """
		Useful extensions of `Cosmology.jl`` to enable type conversion related to `$($(Symbol("$(cosmologyType)")))`.
		"""
		function Base.convert(::Type{T}, cosmo::$(Symbol("$(cosmologyType)")){U}) where {T <: Real, U}
			fields = fieldnames(typeof(cosmo))
			values = Tuple([convert(T, getfield(cosmo, field)) for field in fields])
			return $(Symbol("$(cosmologyType)")){T}(values...)
		end

		function Base.convert(::Type{$(Symbol("$(cosmologyType)")){T}}, cosmo::$(Symbol("$(cosmologyType)")){U}) where {T, U}
			return convert(T, cosmo)
		end

		@doc """
		Useful extensions of Cosmology.jl implementing promotion rules.
		"""
		function Base.promote_rule(::Type{$(Symbol("$(cosmologyType)")){T}}, ::Type{$(Symbol("$(cosmologyType)")){U}}) where {T, U}
			return $(Symbol("$(cosmologyType)")){promote_type(T, U)}
		end
	end
end


# ----------------------------------------------------------------------------------------------- #
