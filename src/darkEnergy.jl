export
	DarkEnergyLambda,
	DarkEnergyCPL,
	getParametersEquationOfState

public
	AbstractDarkEnergy


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	AbstractDarkEnergy

Abstract supertype of the dark energy of a [`CosmologicalModel`](@ref) with the background [`BackgroundFLRW`](@ref): [`DarkEnergyLambda`](@ref), a cosmological constant, and [`DarkEnergyCPL`](@ref), the Chevallier-Polarski-Linder equation of state.
The dark energy fixes the dependence of its density on the scale factor, ``\rho_\Lambda(a) / \rho_\Lambda(1)``, which follows from the continuity equation, ``\text{d} \ln \rho_\Lambda / \text{d} \ln a = -3 [1 + w(a)]``, for its equation of state ``w(a)`` (see `Cosmos._darkEnergyDensityRatio`).
Its present-day density parameter ``\Omega_\Lambda`` is not part of it: it is a field of the model, fixed by the closure relation of the background (see [`Cosmos._darkEnergyDensityParameter`](@ref)).
"""
abstract type AbstractDarkEnergy end


@doc raw"""
	DarkEnergyLambda()

Dark energy as a cosmological constant, with the equation of state ``w = -1`` and a constant density, ``\rho_\Lambda(a) / \rho_\Lambda(1) = 1``.
It is the default dark energy of [`CosmologicalModel`](@ref), and the only one allowed with the background [`BackgroundDGP`](@ref), which has none (``\Omega_\Lambda = 0``).
It has no parameters: its `eltype` is `Union{}`, as for an empty tuple, so that it does not take part in the promotion of the parameters of a model; for a model that holds it, [`getParametersEquationOfState`](@ref) returns `(-1, 0)`.
"""
struct DarkEnergyLambda <: AbstractDarkEnergy end

@inline Base.eltype(::DarkEnergyLambda) = Union{}


@doc raw"""
	DarkEnergyCPL(w0, wa)
	DarkEnergyCPL{T}(w0, wa)

Dark energy with the Chevallier-Polarski-Linder equation of state,
```math
	w(a) = w_0 + w_a (1 - a) ,
```
whose density follows from the continuity equation, ``\text{d} \ln \rho_\Lambda / \text{d} \ln a = -3 [1 + w(a)]``:
```math
	\frac{\rho_\Lambda(a)}{\rho_\Lambda(1)} = a^{-3 (1 + w_0 + w_a)} \exp[3 w_a (a - 1)] .
```
With ``w_0 = -1`` and ``w_a = 0`` it is a cosmological constant, like [`DarkEnergyLambda`](@ref) (see [`hasCosmologicalConstant`](@ref)).

# Fields
- `w0` [`T`]: the present-day value of the equation of state, ``w_0 = w(1)``
- `wa` [`T`]: the slope of the equation of state, ``w_a = -\text{d} w / \text{d} a``

# Parameters
- `T`: the element type of the parameters

# Constructors
- `w0` [`Real`]: the present-day value of the equation of state
- `wa` [`Real`]: the slope of the equation of state
- `T` [`Type{<: Real}`]: the element type

`DarkEnergyCPL(w0, wa)` uses the floating-point type of the promoted arguments, `float(promote_type(typeof(w0), typeof(wa)))`, and `DarkEnergyCPL{T}(w0, wa)` converts them to `T` before they are checked.
Its `eltype` is `T`, which takes part in the promotion of the parameters of a model built without an explicit element type.
A [`CosmologicalModel`](@ref) converts its dark energy to its own element type.

# Exceptions
- `DomainError` if `w0` or `wa`, converted to `T`, is not finite

# Example
```julia
model = CosmologicalModel(0.69, 0.29; darkEnergyModel = DarkEnergyCPL(-0.9, 0.1)) # w(a) = -0.9 + 0.1 (1 - a)
```

# Reference
	"Accelerating Universes with Scaling Dark Matter"
	M. Chevallier and D. Polarski
	International Journal of Modern Physics D 10 (2001) 213.
	https://arxiv.org/abs/gr-qc/0009008
	https://doi.org/10.1142/S0218271801000822
	"Exploring the Expansion History of the Universe"
	E. Linder
	Physical Review Letters 90 (2003) 091301.
	https://doi.org/10.1103/PhysRevLett.90.091301
"""
struct DarkEnergyCPL{T <: Real} <: AbstractDarkEnergy
	w0::T
	wa::T

	DarkEnergyCPL{T}(w0::Real, wa::Real) where {T <: Real} = begin
		w0 = convert(T, w0)
		wa = convert(T, wa)
		isfinite(w0) || throw(DomainError(w0, "The parameter w0 = $(w0) of the equation of state of dark energy must be finite."))
		isfinite(wa) || throw(DomainError(wa, "The parameter wa = $(wa) of the equation of state of dark energy must be finite."))
		return new{T}(w0, wa)
	end
end

DarkEnergyCPL(w0::Real, wa::Real) = DarkEnergyCPL{float(promote_type(typeof(w0), typeof(wa)))}(w0, wa)

@inline Base.eltype(::DarkEnergyCPL{T}) where {T} = T


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	_convertDarkEnergy(T, darkEnergyModel)

Dark energy with its parameters converted to the element type `T`: `DarkEnergyLambda` unchanged, and `DarkEnergyCPL{T}(w0, wa)`.
It serves the constructors of [`CosmologicalModel`](@ref).
"""
@inline _convertDarkEnergy(::Type{T}, darkEnergyModel::DarkEnergyLambda) where {T <: Real} = darkEnergyModel
@inline _convertDarkEnergy(::Type{T}, darkEnergyModel::DarkEnergyCPL) where {T <: Real} = DarkEnergyCPL{T}(darkEnergyModel.w0, darkEnergyModel.wa)


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	getParametersEquationOfState(model)
	getParametersEquationOfState(T, darkEnergyModel)

Parameters ``(w_0, w_a)`` of the equation of state of the dark energy, ``w(a) = w_0 + w_a (1 - a)``, in the element type `T` of the model that holds it: ``(-1, 0)`` for [`DarkEnergyLambda`](@ref), and the fields of [`DarkEnergyCPL`](@ref), already in `T`.
For a [`CosmologicalModel`](@ref) `model`, they are those of its dark energy, in its element type; they serve [`hasCosmologicalConstant`](@ref).

# Output
- `NTuple{2, T}`: the parameters ``(w_0, w_a)``
"""
@inline getParametersEquationOfState(::Type{T}, ::DarkEnergyLambda) where {T <: Real} = (-one(T), zero(T))
@inline getParametersEquationOfState(::Type{T}, darkEnergyModel::DarkEnergyCPL{T}) where {T <: Real} = (darkEnergyModel.w0, darkEnergyModel.wa)


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_a⁴DarkEnergy(darkEnergyModel, a)

The term ``a^4 \rho_\Lambda(a) / \rho_\Lambda(1)`` of [`Cosmos.computeScaledExpansionRate`](@ref): ``a^4`` for a cosmological constant, and ``a^4`` times [`Cosmos._darkEnergyDensityRatio`](@ref) for the Chevallier-Polarski-Linder equation of state.
At ``a = 1`` it is exactly 1.
"""
function _a⁴DarkEnergy end

# a ^ 4 calls Base's compensated power, which is not inlined
@inline _a⁴DarkEnergy(::DarkEnergyLambda, a::Real) = (a * a) ^ 2
@inline _a⁴DarkEnergy(darkEnergyModel::DarkEnergyCPL, a::Real) = (a * a) ^ 2 * _darkEnergyDensityRatio(darkEnergyModel, a)


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_darkEnergyDensityRatio(darkEnergyModel, a)

Density of dark energy at the scale factor ``a``, relative to its present-day value:
```math
	\frac{\rho_\Lambda(a)}{\rho_\Lambda(1)} =
		\begin{cases}
			1 & \text{cosmological constant} \\
			a^{-3 (1 + w_0 + w_a)} \exp[3 w_a (a - 1)] & w(a) = w_0 + w_a (1 - a)
		\end{cases}
```
The second case follows from the continuity equation, ``\text{d} \ln \rho_\Lambda / \text{d} \ln a = -3 [1 + w(a)]``, for the Chevallier-Polarski-Linder equation of state.
It is the only implementation of this law, shared by the expansion rate (see [`Cosmos._a⁴DarkEnergy`](@ref)) and by [`computeDarkEnergyDensity`](@ref).
"""
@inline _darkEnergyDensityRatio(::DarkEnergyLambda, a::Real) = one(a)
@inline _darkEnergyDensityRatio(darkEnergyModel::DarkEnergyCPL, a::Real) = a ^ (-3 * (1 + darkEnergyModel.w0 + darkEnergyModel.wa)) * exp(3 * darkEnergyModel.wa * (a - 1))


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_darkEnergyDensityParameter(background, darkEnergyModel, Ωm, Ωk, Ωr)

The present-day density parameter of dark energy, ``\Omega_\Lambda``, that the closure relation ``E(a = 1) = 1`` of the background `background` gives for the density parameters `Ωm`, `Ωk` and `Ωr`, in their type.
For [`BackgroundFLRW`](@ref), ``\Omega_\Lambda = 1 - [\Omega_\text{r} + (\Omega_\text{m} + \Omega_k)]``, for any dark energy.
For [`BackgroundDGP`](@ref), there is no dark energy, ``\Omega_\Lambda = 0``: the closure relation fixes the crossover density parameter instead (see [`Cosmos.computeCrossoverRoot`](@ref)).
It serves the constructors of [`CosmologicalModel`](@ref), which validate the other parameters before.
It dispatches on the background, which fixes the closure relation, and on the dark energy, which [`BackgroundDGP`](@ref) does not allow.

# Exceptions
- `ArgumentError` for [`BackgroundDGP`](@ref) if `darkEnergyModel` is not `DarkEnergyLambda()`
- `DomainError` for [`BackgroundDGP`](@ref) if `Ωk ≥ 1` or `Ωm + Ωr + Ωk > 1`, for which the self-accelerating branch does not close the budget
"""
function _darkEnergyDensityParameter end

@inline _darkEnergyDensityParameter(::BackgroundFLRW, ::AbstractDarkEnergy, Ωm::Real, Ωk::Real, Ωr::Real) = 1 - (Ωr + (Ωm + Ωk))

@inline _darkEnergyDensityParameter(::BackgroundDGP, darkEnergyModel::AbstractDarkEnergy, ::Real, ::Real, ::Real) = throw(ArgumentError("The background BackgroundDGP() has no dark energy, but the dark energy $(darkEnergyModel) was given; use DarkEnergyLambda(), the default, for which ΩΛ = 0."))

@inline _darkEnergyDensityParameter(::BackgroundDGP, ::DarkEnergyLambda, Ωm::Real, Ωk::Real, Ωr::Real) = begin
	Ωk < 1 || throw(DomainError(Ωk, "The background BackgroundDGP() needs a curvature density parameter Ωk < 1, but Ωk = $(Ωk)."))
	Ωm + Ωr + Ωk ≤ 1 || throw(DomainError(Ωm + Ωr + Ωk, "The background BackgroundDGP() needs Ωm + Ωr + Ωk ≤ 1 for its self-accelerating branch, but Ωm = $(Ωm), Ωr = $(Ωr) and Ωk = $(Ωk)."))
	return zero(Ωm)
end


# ----------------------------------------------------------------------------------------------- #
