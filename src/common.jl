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
# 
for cosmologyType ∈ ("FlatLCDM", "OpenLCDM", "ClosedLCDM", "FlatWCDM", "OpenWCDM", "ClosedWCDM")
	@eval begin
		@doc """
			convert(::Type{$(Symbol("$(cosmologyType)")){T}}, cosmo::$(Symbol("$(cosmologyType)")){U})

		Useful extensions of `Cosmology.jl` to enable type conversion related to `$($(Symbol("$(cosmologyType)")))`.
		"""
		Base.convert(::Type{T}, cosmo::$(Symbol("$(cosmologyType)")){U}) where {T <: Real, U} = begin
			fields = fieldnames(typeof(cosmo))
			values = Tuple([convert(T, getfield(cosmo, field)) for field ∈ fields])
			return $(Symbol("$(cosmologyType)")){T}(values...)
		end

		Base.convert(::Type{$(Symbol("$(cosmologyType)")){T}}, cosmo::$(Symbol("$(cosmologyType)")){U}) where {T, U} = begin
			return convert(T, cosmo)
		end

		@doc """
			promote_rule(::Type{$(Symbol("$(cosmologyType)")){T}}, ::Type{$(Symbol("$(cosmologyType)")){U}})

		Useful extensions of Cosmology.jl implementing promotion rules.
		"""
		Base.promote_rule(::Type{$(Symbol("$(cosmologyType)")){T}}, ::Type{$(Symbol("$(cosmologyType)")){U}}) where {T, U} = begin
			return $(Symbol("$(cosmologyType)")){promote_type(T, U)}
		end
	end
end


# ----------------------------------------------------------------------------------------------- #
