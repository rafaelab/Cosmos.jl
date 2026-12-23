export
	Redshift,
	ScaleFactor

# ----------------------------------------------------------------------------------------------- #
#
@doc """
	Redshift{T <: Real}

Convenient object to handle redshifts.
The number is `z.value`.

# Constructors
	Redshift(z)
	Redshift{T}(z)
	Redshift(a)
	Redshift{T}(a)
- `z` [`Real` or `Redshift`]: the redshift, `z > -1`; `Redshift(z::Real)` stores it in the floating-point type `float(typeof(z))` (e.g. `Float64` for an integer), and `Redshift(z::Redshift)` returns `z` itself
- `a` [`ScaleFactor`]: the scale factor, converted as `z = (1 - a) / a`; `Redshift(a)` has the floating-point type `float(eltype(a))`
- `T` [`Type{<: Real}`]: the element type, to which the value is converted before it is checked

`z = Inf`, the Big Bang, is a valid redshift, although its scale factor `a = 0` is not a valid `ScaleFactor`.
The subtraction `1 - a` is exact for `1/2 ≤ a ≤ 2` (Sterbenz's lemma), so `(1 - a) / a` does not lose the accuracy that `1 / a - 1` loses for `a` close to 1.

To change the element type, use `Redshift{T}(z)` or `convert(Redshift{T}, z)`; `convert(Redshift, a)` and `convert(Redshift{T}, a)` are `Redshift(a)` and `Redshift{T}(a)`.
`convert(T, z)` with `T <: Real` is not defined, because it would not return a `T`; the number is `z.value`.
Redshifts with different element types promote to a common one.
Redshifts compare through their values: `==`, `isequal`, `isless` (hence `<` and sorting) and `hash` are those of `z.value`.
It is a scalar in broadcasting.

# Exceptions
- `DomainError` if the value converted to `T` is not greater than -1 (including `NaN`)
- `InexactError` if the value cannot be represented in `T` (e.g. `Redshift{Int}(0.5)`)
"""
struct Redshift{T <: Real}
	value::T

	Redshift{T}(z::Real) where {T <: Real} = begin
		value = T(z)
		value > -1 || throw(DomainError(z, "A redshift must be greater than -1, but it is z = $(z)."))
		return new{T}(value)
	end
end

Redshift(z::Real) = Redshift{float(typeof(z))}(z)
Redshift(z::Redshift) = z
Redshift{T}(z::Redshift) where {T} = Redshift{T}(z.value)

Base.broadcastable(z::Redshift) = Ref(z)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	ScaleFactor{T <: Real}

Convenient object to handle scale factors.
The number is `a.value`.

# Constructors
	ScaleFactor(a)
	ScaleFactor{T}(a)
	ScaleFactor(z)
	ScaleFactor{T}(z)
- `a` [`Real` or `ScaleFactor`]: the scale factor, positive and finite; `ScaleFactor(a::Real)` stores it in the floating-point type `float(typeof(a))` (e.g. `Float64` for an integer), and `ScaleFactor(a::ScaleFactor)` returns `a` itself
- `z` [`Redshift`]: the redshift, converted as `a = 1 / (1 + z)`; `ScaleFactor(z)` has the floating-point type `float(eltype(z))`
- `T` [`Type{<: Real}`]: the element type, to which the value is converted before it is checked

`a = 0`, the Big Bang, is not a valid scale factor, so `ScaleFactor(Redshift(Inf))` throws a `DomainError`.

To change the element type, use `ScaleFactor{T}(a)` or `convert(ScaleFactor{T}, a)`; `convert(ScaleFactor, z)` and `convert(ScaleFactor{T}, z)` are `ScaleFactor(z)` and `ScaleFactor{T}(z)`.
`convert(T, a)` with `T <: Real` is not defined, because it would not return a `T`; the number is `a.value`.
Scale factors with different element types promote to a common one.
Scale factors compare through their values: `==`, `isequal`, `isless` (hence `<` and sorting) and `hash` are those of `a.value`.
It is a scalar in broadcasting.

# Exceptions
- `DomainError` if the value converted to `T` is not positive and finite (including `NaN`)
- `InexactError` if the value cannot be represented in `T` (e.g. `ScaleFactor{Int}(0.5)`)
"""
struct ScaleFactor{T <: Real}
	value::T

	ScaleFactor{T}(a::Real) where {T <: Real} = begin
		value = T(a)
		0 < value < Inf || throw(DomainError(a, "A scale factor must be positive and finite, but it is a = $(a)."))
		return new{T}(value)
	end
end

ScaleFactor(a::Real) = ScaleFactor{float(typeof(a))}(a)
ScaleFactor(a::ScaleFactor) = a
ScaleFactor{T}(a::ScaleFactor) where {T} = ScaleFactor{T}(a.value)

Base.broadcastable(a::ScaleFactor) = Ref(a)

ScaleFactor(z::Redshift) = ScaleFactor{float(eltype(z))}(z)
ScaleFactor{T}(z::Redshift) where {T} = ScaleFactor{T}(1 / (1 + z.value))

Redshift(a::ScaleFactor) = Redshift{float(eltype(a))}(a)

Redshift{T}(a::ScaleFactor) where {T} = begin
	# 1 - a is exact for 1/2 ≤ a ≤ 2 (Sterbenz's lemma), unlike 1 / a - 1
	return Redshift{T}((1 - a.value) / a.value)
end


# ----------------------------------------------------------------------------------------------- #
#
@inline Base.eltype(::Redshift{Z}) where {Z} = Z
@inline Base.eltype(::ScaleFactor{A}) where {A} = A

Base.convert(::Type{Redshift{Z}}, z::Redshift) where {Z} = Redshift{Z}(z)
Base.convert(::Type{Redshift{Z}}, a::ScaleFactor) where {Z} = Redshift{Z}(a)
Base.convert(::Type{Redshift}, a::ScaleFactor) = Redshift(a)
Base.convert(::Type{ScaleFactor{A}}, a::ScaleFactor) where {A} = ScaleFactor{A}(a)
Base.convert(::Type{ScaleFactor{A}}, z::Redshift) where {A} = ScaleFactor{A}(z)
Base.convert(::Type{ScaleFactor}, z::Redshift) = ScaleFactor(z)

@inline Base.promote_rule(::Type{Redshift{Z1}}, ::Type{Redshift{Z2}}) where {Z1, Z2} = Redshift{promote_type(Z1, Z2)}
@inline Base.promote_rule(::Type{ScaleFactor{A1}}, ::Type{ScaleFactor{A2}}) where {A1, A2} = ScaleFactor{promote_type(A1, A2)}

Base.:(==)(z1::Redshift, z2::Redshift) = z1.value == z2.value
Base.:(==)(a1::ScaleFactor, a2::ScaleFactor) = a1.value == a2.value

Base.isequal(z₁::Redshift, z₂::Redshift) = isequal(z₁.value, z₂.value)
Base.isequal(a₁::ScaleFactor, a₂::ScaleFactor) = isequal(a₁.value, a₂.value)

Base.isless(z₁::Redshift, z₂::Redshift) = isless(z₁.value, z₂.value)
Base.isless(a₁::ScaleFactor, a₂::ScaleFactor) = isless(a₁.value, a₂.value)

Base.hash(z::Redshift, h::UInt) = hash(z.value, hash(Redshift, h))
Base.hash(a::ScaleFactor, h::UInt) = hash(a.value, hash(ScaleFactor, h))


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	_redshiftValue(z)

The redshift of `z`, given as a number, a `Redshift` or a `ScaleFactor`, as a number.
It serves the functions of the expansion and the densities, whose redshift argument accepts the three.
"""
@inline _redshiftValue(z::Real) = z
@inline _redshiftValue(z::Redshift) = z.value
@inline _redshiftValue(a::ScaleFactor) = Redshift(a).value


# ----------------------------------------------------------------------------------------------- #
#
