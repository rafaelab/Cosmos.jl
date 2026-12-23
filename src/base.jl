public
	AbstractCosmology,
	AbstractGeometry,
	GeometryFlat,
	GeometryOpen,
	GeometryClosed,
	getGeometry,
	LCDMFlat,
	LCDMOpen,
	LCDMClosed,
	WCDMFlat,
	WCDMOpen,
	WCDMClosed


###################################################################################################
#                                      background cosmologies                                     #
###################################################################################################


@doc raw"""
	AbstractCosmology{T <: Real}

Abstract supertype of the background cosmologies held by a [`CosmologicalModel`](@ref) (its field `cosmology`), with element type `T`, the type of their parameters.
A background cosmology holds the parameters that fix the expansion rate ``E(a) = H(a) / H_0`` of a Friedmann-Lemaître-Robertson-Walker universe, as a function of the scale factor ``a = 1 / (1 + z)``:
```math
E^2(a) = \Omega_\text{r} a^{-4} + \Omega_\text{m} a^{-3} + \Omega_k a^{-2} + \Omega_\Lambda \frac{\rho_\Lambda(a)}{\rho_\Lambda(1)} ,
```
where ``\Omega_\text{r}``, ``\Omega_\text{m}``, ``\Omega_k`` and ``\Omega_\Lambda`` are the present-day density parameters of radiation, matter, curvature and dark energy, and ``\rho_\Lambda`` is the density of dark energy.
The geometry is a trait, [`Cosmos.getGeometry`](@ref), with values [`Cosmos.GeometryFlat`](@ref), [`Cosmos.GeometryOpen`](@ref) and [`Cosmos.GeometryClosed`](@ref).
The concrete types fix both the geometry and the dark energy: a cosmological constant for [`Cosmos.LCDMFlat`](@ref), [`Cosmos.LCDMOpen`](@ref) and [`Cosmos.LCDMClosed`](@ref), and the Chevallier-Polarski-Linder equation of state ``w(a) = w_0 + w_a (1 - a)`` for [`Cosmos.WCDMFlat`](@ref), [`Cosmos.WCDMOpen`](@ref) and [`Cosmos.WCDMClosed`](@ref).
They are immutable, and mirror the six types of Cosmology.jl (`FlatLCDM`, `OpenLCDM`, …), with the density parameters in another order.

# Example
```julia
cosmo = Cosmos.LCDMFlat(0.69, 0.29, 8.8e-5, 0.709912) # h, Ωm, Ωr, ΩΛ
model = CosmologicalModel(cosmo)
```
"""
abstract type AbstractCosmology{T <: Real} end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	AbstractGeometry

Abstract supertype of the geometry traits of the background cosmologies and of the cosmological models ([`Cosmos.GeometryFlat`](@ref), [`Cosmos.GeometryOpen`](@ref) and [`Cosmos.GeometryClosed`](@ref)), returned by [`Cosmos.getGeometry`](@ref).
The geometry is a trait, not a supertype of the cosmologies, so that it is independent of the dark energy (ΛCDM or wCDM).
Functions that depend on the geometry dispatch on `getGeometry(cosmo)` (e.g. [`Cosmos.transverseFromComoving`](@ref)).

# Example
```julia
	model = CosmologicalModel(0.69, 0.29, 0.06)
	Cosmos.getGeometry(model) # Cosmos.GeometryOpen()
	isOpen(model) # true
```
"""
abstract type AbstractGeometry end


@doc raw"""
	GeometryFlat()

Geometry trait of the spatially flat background cosmologies (``\Omega_k = 0``), [`Cosmos.LCDMFlat`](@ref) and [`Cosmos.WCDMFlat`](@ref).
Their transverse comoving distance equals the line-of-sight comoving distance.
"""
struct GeometryFlat <: AbstractGeometry 
end


@doc raw"""
	GeometryOpen()

Geometry trait of the open background cosmologies (``\Omega_k > 0``, negative spatial curvature, hyperbolic spatial sections), [`Cosmos.LCDMOpen`](@ref) and [`Cosmos.WCDMOpen`](@ref).
Their transverse comoving distance is 
```math
	d_M = d_H \sinh(\sqrt{\Omega_k} d_C / d_H) / \sqrt{\Omega_k}
``` 
(see [`Cosmos.transverseFromComoving`](@ref)).
"""
struct GeometryOpen <: AbstractGeometry 
end


@doc raw"""
	GeometryClosed()

Geometry trait of the closed background cosmologies (``\Omega_k < 0``, positive spatial curvature, spherical spatial sections of finite volume), [`Cosmos.LCDMClosed`](@ref) and [`Cosmos.WCDMClosed`](@ref).
Their transverse comoving distance is 
```math
	d_M = d_H \sin(\sqrt{|\Omega_k|} d_C / d_H) / \sqrt{|\Omega_k|}
``` 
(see [`Cosmos.transverseFromComoving`](@ref)), which decreases beyond the equator, 
```math
	\sqrt{|\Omega_k|} d_C / d_H > \pi / 2 .
```
"""
struct GeometryClosed <: AbstractGeometry 
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getGeometry(cosmo)
	getGeometry(model)
	getGeometry(type)

Geometry trait of a background cosmology, of a cosmological model, or of the type of either.
It depends only on the type, so it is known at compile time for a concrete type.
The type, not the sign of `Ωk`, fixes the geometry; the constructors of [`CosmologicalModel`](@ref) from parameters choose the type from the sign of `Ωk` (see `Cosmos._buildCosmology`).

# Input
- `cosmo` [`AbstractCosmology`]: the background cosmology
- `model` [`CosmologicalModel`]: the cosmological model
- `type` [`Type{<: AbstractCosmology}` or `Type{<: CosmologicalModel}`]: the type of a background cosmology or of a cosmological model

# Output
- `GeometryFlat`, `GeometryOpen` or `GeometryClosed`: the geometry trait
"""
function getGeometry 
end

getGeometry(cosmo::AbstractCosmology) = getGeometry(typeof(cosmo))


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	cosmologyTypes

Description of the six concrete background cosmologies, from which the types, their docstrings, their constructors, the methods of [`Cosmos.getGeometry`](@ref) and of [`Cosmos._convertCosmology`](@ref), and the promotion rules of [`CosmologicalModel`](@ref) are generated.
Each entry has:
- `name` [`Symbol`]: the name of the type
- `geometryTrait` [`Symbol`]: the name of its geometry trait, returned by [`Cosmos.getGeometry`](@ref) (e.g. `:GeometryFlat`)
- `fields` [`Tuple`]: the names of its fields, in the order of the arguments of its constructors
- `geometry` [`String`]: the description of the geometry, with its article, inserted into the docstring
- `darkEnergy` [`String`]: the description of the dark energy, inserted into the docstring
- `expansion` [`String`]: the squared expansion rate ``E^2(a)``, in LaTeX, inserted into the docstring
"""
const cosmologyTypes = (
	(
		name = :LCDMFlat, 
		geometryTrait = :GeometryFlat, 
		fields = (:h, :Ωm, :Ωr, :ΩΛ), 
		geometry = raw"a spatially flat (``\Omega_k = 0``)", 
		darkEnergy = raw"a cosmological constant (``w = -1``)", 
		expansion = raw"\Omega_\text{r} a^{-4} + \Omega_\text{m} a^{-3} + \Omega_\Lambda"
	),
	(
		name = :LCDMOpen, 
		geometryTrait = :GeometryOpen, 
		fields = (:h, :Ωm, :Ωk, :Ωr, :ΩΛ), 
		geometry = raw"an open (``\Omega_k > 0``, negative spatial curvature)", 
		darkEnergy = raw"a cosmological constant (``w = -1``)", 
		expansion = raw"\Omega_\text{r} a^{-4} + \Omega_\text{m} a^{-3} + \Omega_k a^{-2} + \Omega_\Lambda"
	),
	(
		name = :LCDMClosed, 
		geometryTrait = :GeometryClosed, 
		fields = (:h, :Ωm, :Ωk, :Ωr, :ΩΛ), 
		geometry = raw"a closed (``\Omega_k < 0``, positive spatial curvature)", 
		darkEnergy = raw"a cosmological constant (``w = -1``)", 
		expansion = raw"\Omega_\text{r} a^{-4} + \Omega_\text{m} a^{-3} + \Omega_k a^{-2} + \Omega_\Lambda"
	),
	(
		name = :WCDMFlat, 
		geometryTrait = :GeometryFlat, 
		fields = (:h, :Ωm, :Ωr, :ΩΛ, :w0, :wa), 
		geometry = raw"a spatially flat (``\Omega_k = 0``)", 
		darkEnergy = raw"dark energy with the Chevallier-Polarski-Linder equation of state ``w(a) = w_0 + w_a (1 - a)`` (see [`CosmologicalModel`](@ref) for its references)", 
		expansion = raw"\Omega_\text{r} a^{-4} + \Omega_\text{m} a^{-3} + \Omega_\Lambda a^{-3 (1 + w_0 + w_a)} \exp[3 w_a (a - 1)]"
	),
	(
		name = :WCDMOpen, 
		geometryTrait = :GeometryOpen, 
		fields = (:h, :Ωm, :Ωk, :Ωr, :ΩΛ, :w0, :wa), 
		geometry = raw"an open (``\Omega_k > 0``, negative spatial curvature)", 
		darkEnergy = raw"dark energy with the Chevallier-Polarski-Linder equation of state ``w(a) = w_0 + w_a (1 - a)`` (see [`CosmologicalModel`](@ref) for its references)", 
		expansion = raw"\Omega_\text{r} a^{-4} + \Omega_\text{m} a^{-3} + \Omega_k a^{-2} + \Omega_\Lambda a^{-3 (1 + w_0 + w_a)} \exp[3 w_a (a - 1)]"
	),
	(
		name = :WCDMClosed, 
		geometryTrait = :GeometryClosed, 
		fields = (:h, :Ωm, :Ωk, :Ωr, :ΩΛ, :w0, :wa), 
		geometry = raw"a closed (``\Omega_k < 0``, positive spatial curvature)", 
		darkEnergy = raw"dark energy with the Chevallier-Polarski-Linder equation of state ``w(a) = w_0 + w_a (1 - a)`` (see [`CosmologicalModel`](@ref) for its references)", 
		expansion = raw"\Omega_\text{r} a^{-4} + \Omega_\text{m} a^{-3} + \Omega_k a^{-2} + \Omega_\Lambda a^{-3 (1 + w_0 + w_a)} \exp[3 w_a (a - 1)]"
	),
)


@doc """
	_cosmologyFieldDescriptions

Description of each field of the background cosmologies, inserted into their docstrings (see [`Cosmos.cosmologyTypes`](@ref)).
All the parameters are dimensionless.
"""
const _cosmologyFieldDescriptions = (
	h = raw"the dimensionless Hubble parameter, with the Hubble constant ``H_0 = 100 h`` km s⁻¹ Mpc⁻¹",
	Ωm = raw"the present-day density parameter of matter, ``\Omega_\text{m}``",
	Ωk = raw"the present-day curvature density parameter, ``\Omega_k``: positive for an open universe and negative for a closed one (not checked: the type, not the sign of `Ωk`, selects the geometry)",
	Ωr = raw"the present-day density parameter of radiation (photons and massless neutrinos), ``\Omega_\text{r}``",
	ΩΛ = raw"the present-day density parameter of dark energy, ``\Omega_\Lambda``",
	w0 = raw"the parameter ``w_0`` of the equation of state of dark energy, its present-day value",
	wa = raw"the parameter ``w_a = -\text{d} w / \text{d} a`` of the equation of state of dark energy",
)


for (; name, geometryTrait, fields, geometry, darkEnergy, expansion) ∈ cosmologyTypes
	arguments = join(fields, ", ")
	fieldList = join(["- `$(field)` [`T`]: $(getfield(_cosmologyFieldDescriptions, field))" for field ∈ fields], "\n")
	doc = """
		$(name)($(arguments))
		$(name){T}($(arguments))

	Background cosmology of $(geometry) Friedmann-Lemaître-Robertson-Walker universe with matter, radiation and $(darkEnergy).
	Its expansion rate ``E(a) = H(a) / H_0``, with the scale factor ``a = 1 / (1 + z)``, is
	```math
	E^2(a) = $(expansion) .
	```
	Its geometry trait is [`Cosmos.$(geometryTrait)`](@ref) (see [`Cosmos.getGeometry`](@ref)).
	See [`Cosmos.AbstractCosmology`](@ref) for the other background cosmologies.

	# Fields
	$(fieldList)

	# Parameters
	- `T`: the element type, a concrete type, that of all the parameters

	# Constructors
	`$(name)($(arguments))` uses the floating-point type of the promoted arguments, `float(promote_type(…))` (e.g. `Float32` for `Float32` and integer arguments, `Float64` for integers only), and `$(name){T}($(arguments))` converts them to `T`.
	The parameters are stored as given, without validation; in particular, `ΩΛ` is not derived from the closure relation ``\\Omega_\\Lambda = 1 - \\Omega_\\text{m} - \\Omega_k - \\Omega_\\text{r}``, which the constructors of [`CosmologicalModel`](@ref) from parameters apply.
	The order of the arguments is that of the fields, unlike the corresponding type of Cosmology.jl, whose constructor takes ``\\Omega_k`` and ``\\Omega_\\Lambda`` before ``\\Omega_\\text{m}``.

	# Exceptions
	- `ArgumentError` from `$(name){T}(…)` if `T` is not a concrete type
	"""

	@eval begin
		struct $(name){T <: Real} <: AbstractCosmology{T}
			$([:($(field)::T) for field ∈ fields]...)

			$(name){T}($(fields...)) where {T <: Real} = begin
				isconcretetype(T) || throw(ArgumentError("The element type $(T) is not a concrete type; use a concrete type such as Float64."))
				return new{T}($(fields...))
			end
		end
		@doc $(doc) $(name)

		$(name)($([:($(field)::Real) for field ∈ fields]...)) = begin
			parameters = map(float, promote($(fields...)))
			return $(name){eltype(parameters)}(parameters...)
		end

		getGeometry(::Type{<: $(name)}) = $(geometryTrait)()
	end
end


###################################################################################################
#                                             helpers                                             #
###################################################################################################


@doc """
	eltype(cosmo)

Element type of a background cosmology, i.e. the type of its parameters.

# Input
- `cosmo` [`AbstractCosmology`]: the background cosmology

# Output
- `Type{<: Real}`: the element type `T` of `cosmo`
"""
@inline Base.eltype(::AbstractCosmology{T}) where {T} = T


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	_convertCosmology(T, cosmo)

Copy of a background cosmology (`LCDMFlat`, `LCDMOpen`, `LCDMClosed`, `WCDMFlat`, `WCDMOpen` or `WCDMClosed`) with its parameters converted to the element type `T`.

# Input
- `T` [`Type{<: Real}`]: the element type of the copy
- `cosmo` [`AbstractCosmology`]: the background cosmology

# Output
- `AbstractCosmology`: the type of `cosmo` with parameter `T` (e.g. `LCDMFlat{T}`)
"""
function _convertCosmology 
end

for (; name, fields) ∈ cosmologyTypes
	@eval _convertCosmology(::Type{T}, cosmo::$(name)) where {T <: Real} = $(name){T}($([:(cosmo.$(field)) for field ∈ fields]...))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_curvatureParameter(cosmo)

Curvature density parameter ``\Omega_k`` of a background cosmology: zero, in its element type, for the flat geometry, whose cosmologies do not store it, and the field `Ωk` otherwise.
The case is chosen by the geometry trait of the cosmology (see [`Cosmos.getGeometry`](@ref)).
"""
@inline _curvatureParameter(cosmo::AbstractCosmology) = _curvatureParameter(getGeometry(cosmo), cosmo)
@inline _curvatureParameter(::GeometryFlat, ::AbstractCosmology{T}) where {T} = zero(T)
@inline _curvatureParameter(::Union{GeometryOpen, GeometryClosed}, cosmo::AbstractCosmology) = cosmo.Ωk


###################################################################################################
#                                          expansion rate                                         #
###################################################################################################


@doc raw"""
	_a²E(cosmo, a)

The scaled expansion rate ``a^2 E(a)``, finite at ``a \to 0`` if there is radiation:
```math
a^2 E(a) = \sqrt{\Omega_\text{r} + \Omega_\text{m} a + \Omega_k a^2 + \Omega_\Lambda a^4 \frac{\rho_\Lambda(a)}{\rho_\Lambda(1)}} ,
```
with ``\Omega_k = 0`` for the flat cosmologies and ``\rho_\Lambda(a) / \rho_\Lambda(1) = 1`` for a cosmological constant (see [`Cosmos._a⁴DarkEnergyRatio`](@ref) for the CPL equation of state).
The integrands of the distances and times are written with it (see [`Cosmos._comovingIntegrand`](@ref)).
The formulas and their order of operations are those of the internal function `a2E` of Cosmology.jl, so that the results agree with it to rounding.
It is computed in the promoted type of `a` and of the parameters, and throws a `DomainError` (from `sqrt`) if ``E^2(a) < 0``, i.e. if no expanding universe reaches the scale factor `a`.
"""
@inline _a²E(cosmo::LCDMFlat, a::Real) = sqrt(cosmo.Ωr + cosmo.Ωm * a + cosmo.ΩΛ * a ^ 4)
@inline _a²E(cosmo::WCDMFlat, a::Real) = sqrt(cosmo.Ωr + cosmo.Ωm * a + cosmo.ΩΛ * _a⁴DarkEnergyRatio(cosmo, a))
@inline _a²E(cosmo::Union{WCDMOpen, WCDMClosed}, a::Real) = sqrt(cosmo.Ωr + (cosmo.Ωm + cosmo.Ωk * a) * a + cosmo.ΩΛ * _a⁴DarkEnergyRatio(cosmo, a))
@inline _a²E(cosmo::Union{LCDMOpen, LCDMClosed}, a::Real) = sqrt(cosmo.Ωr + cosmo.Ωm * a + (cosmo.Ωk + cosmo.ΩΛ * a * a) * a * a)



@doc raw"""
	_a⁴DarkEnergyRatio(cosmo, a)

The term ``a^4 \rho_\Lambda(a) / \rho_\Lambda(1) = a^{1 - 3 (w_0 + w_a)} \exp[3 w_a (a - 1)]`` of [`Cosmos._a²E`](@ref) for the Chevallier-Polarski-Linder equation of state of dark energy, ``w(a) = w_0 + w_a (1 - a)`` (the internal function `ade` of Cosmology.jl).
"""
@inline _a⁴DarkEnergyRatio(cosmo::Union{WCDMFlat, WCDMOpen, WCDMClosed}, a::Real) = a ^ (1 - 3 * (cosmo.w0 + cosmo.wa)) * exp(3 * cosmo.wa * (a - 1))


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_darkEnergyDensityRatio(cosmo, a)

Density of dark energy at the scale factor ``a``, relative to its present-day value:
```math
\frac{\rho_\Lambda(a)}{\rho_\Lambda(1)} =
	\begin{cases}
		1 & \text{cosmological constant} \\
		a^{-3 (1 + w_0 + w_a)} \exp[3 w_a (a - 1)] & w(a) = w_0 + w_a (1 - a)
	\end{cases}
```
The second case follows from the continuity equation, ``\text{d} \ln \rho_\Lambda / \text{d} \ln a = -3 [1 + w(a)]``, for the Chevallier-Polarski-Linder equation of state.
It serves [`computeDarkEnergyDensity`](@ref).
"""
@inline _darkEnergyDensityRatio(::Union{LCDMFlat, LCDMOpen, LCDMClosed}, a::Real) = one(a)
@inline _darkEnergyDensityRatio(cosmo::Union{WCDMFlat, WCDMOpen, WCDMClosed}, a::Real) = a ^ (-3 * (1 + cosmo.w0 + cosmo.wa)) * exp(3 * cosmo.wa * (a - 1))


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_scalingFunctionAt(cosmo, z)

The expansion rate ``E(z) = H(z) / H_0 = a^2 E(a) / a^2`` at the redshift `z`, with ``a = 1 / (1 + z)`` (see [`Cosmos._a²E`](@ref)); the function `E` of Cosmology.jl.
It is computed in the promoted type of `z` and of the parameters.
"""
@inline _scalingFunctionAt(cosmo::AbstractCosmology, z::Real) = begin
	a = 1 / (1 + z)
	return _a²E(cosmo, a) / a ^ 2
end


###################################################################################################
#                                          hubble scales                                          #
###################################################################################################


@doc """
	_hubbleDistanceTimesH
	_hubbleTimeTimesH
	_hubbleConstantTimesH

Present-day Hubble distance ``c / H_0`` in Mpc and Hubble time ``1 / H_0`` in Gyr, as `Unitful` quantities, and Hubble constant ``H_0`` in s⁻¹, as a plain number, for `h = 1` (i.e. ``H_0 = 100`` km s⁻¹ Mpc⁻¹).
They are `Float64`, from the speed of light of Cosmonstants.jl and the units of Unitful.jl and UnitfulAstro.jl; the scales of a cosmology are these divided or multiplied by its `h`.
"""
const _hubbleDistanceTimesH = uconvert(u"Mpc", UnitSys.c_0 / (100. * u"km/s/Mpc"))
const _hubbleTimeTimesH = uconvert(u"Gyr", 1 / (100. * u"km/s/Mpc"))
const _hubbleConstantTimesH = ustrip(u"s^-1", 100. * u"km/s/Mpc")


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_hubbleDistanceToday(cosmo)
	_hubbleDistanceAt(cosmo, z)
	_hubbleTimeToday(cosmo)
	_hubbleTimeAt(cosmo, z)
	_hubbleParameterAt(cosmo, z)

Hubble distance ``d_H(z) = c / H(z)`` (in Mpc), Hubble time ``t_H(z) = 1 / H(z)`` (in Gyr), at present (``H_0 = 100 h`` km s⁻¹ Mpc⁻¹) or at the redshift `z`, and Hubble parameter ``H(z) = H_0 E(z)`` (in km s⁻¹ Mpc⁻¹), as `Unitful` quantities.
They are the functions `hubble_dist0`, `hubble_dist`, `hubble_time0`, `hubble_time` and `H` of Cosmology.jl.
The present-day scales are computed in the promoted type of `h` and `Float64` (see [`Cosmos._hubbleDistanceTimesH`](@ref)).
"""
@inline _hubbleDistanceToday(cosmo::AbstractCosmology) = _hubbleDistanceTimesH / cosmo.h
@inline _hubbleDistanceAt(cosmo::AbstractCosmology, z::Real) = _hubbleDistanceToday(cosmo) / _scalingFunctionAt(cosmo, z)
@inline _hubbleTimeToday(cosmo::AbstractCosmology) = _hubbleTimeTimesH / cosmo.h
@inline _hubbleTimeAt(cosmo::AbstractCosmology, z::Real) = _hubbleTimeToday(cosmo) / _scalingFunctionAt(cosmo, z)
@inline _hubbleParameterAt(cosmo::AbstractCosmology, z::Real) = 100 * cosmo.h * _scalingFunctionAt(cosmo, z) * u"km/s/Mpc"


###################################################################################################
#                                            radiation                                            #
###################################################################################################


@doc raw"""
	_radiationDensityParameter(h, Tcmb, Nν)

Density parameter of the radiation, photons and ``N_\nu`` species of massless neutrinos, for the CMB temperature `Tcmb` (in kelvin) and the dimensionless Hubble parameter `h`:
```math
	\Omega_\text{r} = \Omega_\gamma \left[ 1 + N_\nu \frac{7}{8} \left( \frac{4}{11} \right)^{4/3} \right] ,
	\qquad
	\Omega_\gamma = \frac{\rho_\gamma}{\rho_\text{c}} = \frac{4 \sigma T_\text{cmb}^4 / c^3}{3 H_0^2 / (8 \pi G)} = \frac{32 \pi G \sigma T_\text{cmb}^4}{3 c^3 H_0^2} .
```
The photon energy density is that of a blackbody, ``\rho_\gamma c^2 = 4 \sigma T^4 / c``, and each neutrino species contributes ``7/8`` of it per degree of freedom, at the temperature ``T_\nu = (4/11)^{1/3} T_\text{cmb}`` it has after electron-positron annihilation.
The constants ``G``, ``\sigma`` and ``c`` are the CODATA 2022 values of Cosmonstants.jl.
The result is in at least double precision.

# Input
- `h` [`Real`]: the dimensionless Hubble parameter
- `Tcmb` [`Real`]: the CMB temperature today, in kelvin
- `Nν` [`Real`]: the effective number of species of massless neutrinos

# Exceptions
- `DomainError` if `h` is not finite and positive, or if `Tcmb` or `Nν` is not finite and non-negative
"""
function _radiationDensityParameter(h::Real, Tcmb::Real, Nν::Real)
	if ! isfinite(h) || h ≤ 0
		throw(DomainError(h, "The dimensionless Hubble parameter h = $(h) must be finite and positive."))
	end
	_checkTemperatureAndNeutrinos(Tcmb, Nν)
	
	F = promote_type(float(typeof(h)), float(typeof(Tcmb)), float(typeof(Nν)), Float64)
	H₀ = F(h) * _hubbleConstantTimesH
	Ωγ = 32 * F(π) * ɄnitSys.G * ɄnitSys.σ * F(Tcmb) ^ 4 / (3 * ɄnitSys.c_0 ^ 3 * H₀ ^ 2)
	return Ωγ * (1 + F(Nν) * 7 / 8 * (F(4) / 11) ^ (F(4) / 3))
end


@doc """
	_checkTemperatureAndNeutrinos(Tcmb, Nν)

Throw a `DomainError` if the CMB temperature `Tcmb` (in kelvin) or the effective number of neutrino species `Nν` is not finite and non-negative.
It serves [`Cosmos._radiationDensityParameter`](@ref).
"""
function _checkTemperatureAndNeutrinos(Tcmb::Real, Nν::Real)
	isfinite(Tcmb) && Tcmb ≥ 0 || throw(DomainError(Tcmb, "The CMB temperature Tcmb = $(Tcmb) must be finite and non-negative (in kelvin)."))
	isfinite(Nν) && Nν ≥ 0 || throw(DomainError(Nν, "The effective number of neutrino species Nν = $(Nν) must be finite and non-negative."))
	return nothing
end


###################################################################################################
#                                   construction from parameters                                  #
###################################################################################################


@doc raw"""
	_buildCosmology(h, Ωm, Ωk, Ωr)
	_buildCosmology(h, Ωm, Ωk, Ωr, w0, wa)

Background cosmology with the given parameters and the dark-energy density parameter from the closure relation, ``\Omega_\Lambda = 1 - \Omega_k - \Omega_\text{m} - \Omega_\text{r}``, so that ``E(0) = 1`` up to rounding.
The geometry follows from the sign of `Ωk`: [`Cosmos.LCDMClosed`](@ref) for `Ωk < 0`, [`Cosmos.LCDMOpen`](@ref) for `Ωk > 0`, and [`Cosmos.LCDMFlat`](@ref), without the field `Ωk`, otherwise; with `w0` and `wa`, the corresponding wCDM type, with the Chevallier-Polarski-Linder equation of state of dark energy.
It replaces the function `cosmology` of Cosmology.jl, with the same closure relation and order of operations.
The element type is the promoted floating-point type of the parameters (see the constructors of the types), and the function is type-unstable by design, since the type depends on the sign of `Ωk`.
The parameters are not validated.

# Input
- `h` [`Real`]: the dimensionless Hubble parameter
- `Ωm` [`Real`]: the matter density parameter
- `Ωk` [`Real`]: the curvature density parameter
- `Ωr` [`Real`]: the radiation density parameter
- `w0`, `wa` [`Real`]: the parameters of the equation of state of dark energy, ``w(a) = w_0 + w_a (1 - a)``

# Output
- `AbstractCosmology`: the background cosmology
"""
function _buildCosmology(h::Real, Ωm::Real, Ωk::Real, Ωr::Real)
	ΩΛ = 1 - Ωk - Ωm - Ωr
	Ωk < 0 && return LCDMClosed(h, Ωm, Ωk, Ωr, ΩΛ)
	Ωk > 0 && return LCDMOpen(h, Ωm, Ωk, Ωr, ΩΛ)
	return LCDMFlat(h, Ωm, Ωr, ΩΛ)
end

function _buildCosmology(h::Real, Ωm::Real, Ωk::Real, Ωr::Real, w0::Real, wa::Real)
	ΩΛ = 1 - Ωk - Ωm - Ωr
	Ωk < 0 && return WCDMClosed(h, Ωm, Ωk, Ωr, ΩΛ, w0, wa)
	Ωk > 0 && return WCDMOpen(h, Ωm, Ωk, Ωr, ΩΛ, w0, wa)
	return WCDMFlat(h, Ωm, Ωr, ΩΛ, w0, wa)
end


# ----------------------------------------------------------------------------------------------- #
