export
	Redshift,
	ScaleFactor

# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	Redshift{T <: Real}

Convenient object to handle redshifts.

# Constructors
- `Redshift(z)` for a number `z > -1`, with element type `typeof(z)`
- `Redshift{T}(z)` with element type `T`, from a number or a `Redshift`
- `Redshift(a)` from a `ScaleFactor`, as `z = 1 / a - 1`

To change the element type, use `Redshift{T}(z)` or `convert(Redshift{T}, z)`.
`convert(T, z)` with `T <: Real` is not defined, because it would not return a `T`; the number is `z.value`.
Redshifts with different element types promote to a common one.

# Exceptions
- `DomainError` if `z ≤ -1`
"""
struct Redshift{T <: Real}
	value::T

	Redshift{T}(z::Real) where {T} = begin
		if z ≤ -1.
			throw(DomainError("Redshift cannot be less than or equal to -1."))
		end
		return new{T}(z)
	end
end

Redshift(z::Real) = Redshift{typeof(z)}(z)

Redshift{T}(z::Redshift) where {T} = convert(Redshift{T}, z)

# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	ScaleFactor{T <: Real}

Convenient object to handle scale factors.

# Constructors
- `ScaleFactor(a)` for a number `a > 0`, with element type `typeof(a)`
- `ScaleFactor{T}(a)` with element type `T`, from a number or a `ScaleFactor`
- `ScaleFactor(z)` from a `Redshift`, as `a = 1 / (1 + z)`

To change the element type, use `ScaleFactor{T}(a)` or `convert(ScaleFactor{T}, a)`.
`convert(T, a)` with `T <: Real` is not defined, because it would not return a `T`; the number is `a.value`.
Scale factors with different element types promote to a common one.

# Exceptions
- `DomainError` if `a ≤ 0`
"""
struct ScaleFactor{T <: Real}
	value::T
	
	ScaleFactor{T}(a::Real) where {T} = begin
		if a ≤ 0.
			throw(DomainError("Scale factor cannot be negative or zero."))
		end
		return new{T}(a)
	end
end

ScaleFactor(a::Real) = ScaleFactor{typeof(a)}(a)

ScaleFactor{T}(a::ScaleFactor) where {T} = convert(ScaleFactor{T}, a)

ScaleFactor(redshift::Redshift) = convert(ScaleFactor{eltype(redshift)}, redshift)

Redshift(scaleFactor::ScaleFactor) = convert(Redshift{eltype(scaleFactor)}, scaleFactor)


# ----------------------------------------------------------------------------------------------- #
#
@inline Base.eltype(::Redshift{Z}) where {Z} = Z
@inline Base.eltype(::ScaleFactor{A}) where {A} = A

@inline Base.convert(::Type{Redshift{Z1}}, z::Redshift{Z2}) where {Z1, Z2} = Redshift{Z1}(Z1(z.value))
@inline Base.convert(::Type{Redshift{Z}}, scaleFactor::ScaleFactor{A}) where {Z, A} = Redshift{Z}(1. / scaleFactor.value - 1.)
@inline Base.convert(::Type{Redshift}, scaleFactor::ScaleFactor{A}) where {A} = convert(Redshift{A}, scaleFactor)
@inline Base.convert(::Type{ScaleFactor{A1}}, a::ScaleFactor{A2}) where {A1, A2} = ScaleFactor{A1}(A1(a.value))
@inline Base.convert(::Type{ScaleFactor{A}}, redshift::Redshift{Z}) where {Z, A} = ScaleFactor{A}(1. / (1. + redshift.value))
@inline Base.convert(::Type{ScaleFactor}, redshift::Redshift{Z}) where {Z} = convert(ScaleFactor{Z}, redshift)

@inline Base.promote_rule(::Type{Redshift{Z1}}, ::Type{Redshift{Z2}}) where {Z1, Z2} = Redshift{promote_type(Z1, Z2)}
@inline Base.promote_rule(::Type{ScaleFactor{A1}}, ::Type{ScaleFactor{A2}}) where {A1, A2} = ScaleFactor{promote_type(A1, A2)}

Base.:(==)(z1::Redshift, z2::Redshift) = z1.value == z2.value
Base.:(==)(a1::ScaleFactor, a2::ScaleFactor) = a1.value == a2.value

Base.:(!=)(z1::Redshift, z2::Redshift) = z1.value ≠ z2.value
Base.:(!=)(a1::ScaleFactor, a2::ScaleFactor) = a1.value ≠ a2.value

Base.isequal(z1::Redshift, z2::Redshift) = z1.value === z2.value
Base.isequal(a1::ScaleFactor, a2::ScaleFactor) = a1.value === a2.value

Base.isless(z1::Redshift, z2::Redshift) = z1.value < z2.value
Base.isless(a1::ScaleFactor, a2::ScaleFactor) = a1.value < a2.value


# ----------------------------------------------------------------------------------------------- #
#