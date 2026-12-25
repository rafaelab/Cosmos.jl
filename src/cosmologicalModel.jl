export
	CosmologicalModel,
	CosmologyPlanck,
	getBackground,
	getGeometry,
	isFlat,
	isOpen,
	isClosed,
	getDarkMatter,
	isCold,
	isWarm,
	isHot,
	hasCosmologicalConstant


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	CosmologicalModel(h, Ωm, Ωk = 0; Tcmb = getUnitSystemModule(ɄnitSys).T_CMB, Nν = 3.04, Ωb = nothing, backgroundModel = BackgroundFLRW(), darkEnergyModel = DarkEnergyLambda(), darkMatterModel = DarkMatterCold(), tabulateData = false, tabulationRange = (0, 10_000), integrator = QuadGKJL())
	CosmologicalModel(h, Ωm, Ωk, Ωr; kwargs...)
	CosmologicalModel{T}(h, Ωm, Ωk = 0; kwargs...)
	CosmologicalModel{T}(h, Ωm, Ωk, Ωr; kwargs...)
	CosmologicalModel{T}(h, Ωm, Ωk, Ωr, Tcmb, Nν; kwargs...)
	CosmologicalModel{T}(model; integrator = QuadGKJL())

Cosmological model of a homogeneous and isotropic universe: its parameters, the background that turns them into the expansion rate ``E(a) = H(a) / H_0`` as a function of the scale factor ``a = 1 / (1 + z)`` (see [`Cosmos.AbstractBackground`](@ref)), and, optionally, tables of the dimensionless comoving distance and lookback time (see [`Cosmos.TablesModel`](@ref)).
By default, every distance and time measure is computed from redshifts, and redshifts from measures, with the integrals of the expansion rate, evaluated once per conversion (see `Cosmos._convertRedshiftToMeasure` and `Cosmos._convertMeasureToRedshift`).
With the keyword `tabulateData = true`, the model is built with the tables, over the redshifts of the keyword `tabulationRange` (by default ``0 \le z \le 10^4``, at fixed redshift samples, see `Cosmos._redshiftSamples`), and every conversion interpolates them instead, in both directions: faster, less accurate, and only within the tables.
It also stores the baryon density parameter, and the CMB temperature and the number of neutrino species from which the radiation density parameter was computed, when they are known.
It is a mutable struct with constant fields: immutable in practice, but the distance and time measures, which store their model, hold a reference to it instead of a copy of all its fields and tables.
It is a scalar in broadcasting.

Three traits, type parameters of the model and hence known at compile time, describe it:
- the background `B`, given by the keyword `backgroundModel` and returned by [`getBackground`](@ref): [`BackgroundFLRW`](@ref), general relativity (the default), or [`BackgroundDGP`](@ref), the self-accelerating braneworld of Dvali, Gabadadze and Porrati;
- the geometry `G`, flat, open or closed, fixed by the sign of `Ωk` (see [`Cosmos.AbstractUniverseGeometry`](@ref)), returned by [`getGeometry`](@ref) and tested by [`isFlat`](@ref), [`isOpen`](@ref) and [`isClosed`](@ref);
- the kind of dark matter `D`, given by the keyword `darkMatterModel`, returned by [`getDarkMatter`](@ref) and tested by [`isCold`](@ref), [`isWarm`](@ref) and [`isHot`](@ref); it does not change the expansion rate, which treats all dark matter as pressureless matter (see [`Cosmos.AbstractDarkMatter`](@ref)).

The dark energy `darkEnergyModel` is a cosmological constant, [`DarkEnergyLambda`](@ref) (the default), or dark energy with the Chevallier-Polarski-Linder equation of state ``w(a) = w_0 + w_a (1 - a)``, [`DarkEnergyCPL`](@ref); [`getParametersEquationOfState`](@ref) returns its parameters ``(w_0, w_a)`` and [`hasCosmologicalConstant`](@ref) tests it.
There is no argument `ΩΛ`: the closure relation ``E(a = 1) = 1`` of the background fixes it (see [`Cosmos._darkEnergyDensityParameter`](@ref)), as ``\Omega_\Lambda = 1 - [\Omega_\text{r} + (\Omega_\text{m} + \Omega_k)]`` for [`BackgroundFLRW`](@ref), with ``E(0) = 1`` exactly, and as ``\Omega_\Lambda = 0`` for [`BackgroundDGP`](@ref), which has no dark energy.

In `CosmologicalModel(h, Ωm)` and `CosmologicalModel(h, Ωm, Ωk)`, the radiation density parameter follows from the keywords `Tcmb` and `Nν`, for photons and massless neutrinos (see [`Cosmos.computeRadiationDensityParameter`](@ref)), and both are stored in the model.
`CosmologicalModel(h, Ωm, Ωk, Ωr)` does not accept `Tcmb` and `Nν`, and the model stores `nothing` for them; its other keywords are those of `CosmologicalModel(h, Ωm)`, and `kwargs...` stands for them.
The integrals of the tables are computed with Integrals.jl, with the algorithm given by the keyword `integrator`, which is not stored in the model and is not used without tables.
The constructor evaluates ``E`` only to build the tables, with `tabulateData = true`, which need ``E^2 > 0`` only over their range (``0 \le z \le 10^4`` by default), so that models that recollapse in the future (e.g. `CosmologicalModel(0.7, 2.0, -1.0, 0.0)`), with ``\Omega_\Lambda < 0``, or without a Big Bang (de Sitter, `CosmologicalModel(0.7, 0, 0, 0)`) can be built; [`computeAgeOfUniverse`](@ref) throws for the latter, whose age diverges.

The element type `T` is that of all the parameters.
`CosmologicalModel(h, Ωm, …)` uses the floating-point type of the promoted parameters, including `w0` and `wa` of a `DarkEnergyCPL` (through `eltype(darkEnergyModel)`); the radiation density parameter computed from `Tcmb` and `Nν` does not enter it.
`CosmologicalModel{T}(h, Ωm, …)` converts the parameters to `T` before they are checked.
Every constructor ends in `CosmologicalModel{T}(h, Ωm, Ωk, Ωr, Tcmb, Nν)`, which takes the CMB temperature (in kelvin) and the number of neutrino species from which `Ωr` was computed, or `nothing` for both; it does not check that they are consistent with `Ωr`.
It validates the parameters, derives `ΩΛ` from the closure relation of the background (see [`Cosmos._darkEnergyDensityParameter`](@ref)), builds the tables, with `tabulateData = true`, from a named tuple of the parameters of the expansion rate (see [`Cosmos._buildTables`](@ref)), so that they are complete before the model and all fields are constant, and fixes the geometry from the sign of `Ωk` (see [`Cosmos._geometryFromCurvature`](@ref)).
Construction is therefore not type-stable: its return type depends on the sign of `Ωk`, the price of deciding [`isFlat`](@ref), [`isOpen`](@ref) and [`isClosed`](@ref) at compile time.

`CosmologicalModel{T}(model)` rebuilds the model in `T`, recomputing its tables, if it has them, over the range of redshifts of its tables converted to `T`, and keeps its traits, its dark energy, `Ωb`, `Tcmb` and `Nν`; it returns `model` itself if its element type is already `T`.
`ΩΛ` is derived again in `T`, which keeps ``E(0) = 1`` exact for [`BackgroundFLRW`](@ref).
The element type of a model changes only through this constructor: `convert(M, model)` returns `model` if it is already an `M`, and throws a `MethodError` otherwise.

# Fields
- `h` [`T`]: the dimensionless Hubble parameter, with the Hubble constant ``H_0 = 100 h`` km s⁻¹ Mpc⁻¹
- `Ωm` [`T`]: the present-day density parameter of matter, ``\Omega_\text{m}``
- `Ωk` [`T`]: the present-day curvature density parameter, ``\Omega_k``: positive for an open universe and negative for a closed one
- `Ωr` [`T`]: the present-day density parameter of radiation (photons and massless neutrinos), ``\Omega_\text{r}``
- `ΩΛ` [`T`]: the present-day density parameter of dark energy, ``\Omega_\Lambda``, from the closure relation of the background
- `darkEnergyModel` [`W`]: the dark energy, with its parameters (if any) in `T`
- `Ωb` [`Maybe{T}`]: the baryon density parameter, or `nothing` if it was not given
- `Tcmb` [`Maybe{T}`]: the CMB temperature at present time, in kelvin, from which `Ωr` was computed, or `nothing` if `Ωr` was given
- `Nν` [`Maybe{T}`]: the effective number of neutrino species from which `Ωr` was computed, or `nothing` if `Ωr` was given
- `tables` [`Maybe{TablesModel{T}}`]: the tables of the dimensionless comoving distance and lookback time, and the increasing branch of each measure (see [`Cosmos.TablesModel`](@ref)), or `nothing` if the model was built without `tabulateData`

# Parameters
- `T`: element type, a concrete type, that of all the parameters
- `B`: the background, `BackgroundFLRW` or `BackgroundDGP` (see [`Cosmos.AbstractBackground`](@ref))
- `G`: the spatial geometry, `UniverseGeometryFlat`, `UniverseGeometryOpen` or `UniverseGeometryClosed`, fixed by the sign of `Ωk` (see [`Cosmos.AbstractUniverseGeometry`](@ref))
- `D`: the kind of dark matter, `DarkMatterCold`, `DarkMatterWarm` or `DarkMatterHot` (see [`Cosmos.AbstractDarkMatter`](@ref))
- `W`: the type of the dark energy, `DarkEnergyLambda` or `DarkEnergyCPL{T}` (see [`Cosmos.AbstractDarkEnergy`](@ref))

# Constructors
- `model` [`CosmologicalModel`]: a model to convert to the element type `T`
- `T` [`Type{<: Real}`]: the element type, a concrete type
- `h` [`Real`]: the dimensionless Hubble parameter, finite and positive
- `Ωm` [`Real`]: the matter density parameter, finite and non-negative
- `Ωk` [`Real`]: the curvature density parameter, finite (default `0`)
- `Ωr` [`Real`]: the radiation density parameter, finite and non-negative (when omitted, it is computed from the keywords `Tcmb` and `Nν`)

# Keywords
- `Ωb` [`Real` or `Nothing`]: baryon density parameter, finite, non-negative and not greater than `Ωm` (default `nothing`, i.e. unknown, in which case [`computeBaryonDensity`](@ref) throws)
- `Tcmb` [`Real` or `Temperature`]: CMB temperature at present time, in kelvin if a `Real` (default `getUnitSystemModule(ɄnitSys).T_CMB`, 2.7255 K, of Cosmonstants.jl); only in `CosmologicalModel(h, Ωm)` and `CosmologicalModel(h, Ωm, Ωk)`
- `Nν` [`Real`]: effective number of neutrino species (default `3.04`); only in `CosmologicalModel(h, Ωm)` and `CosmologicalModel(h, Ωm, Ωk)`
- `backgroundModel` [`AbstractBackground`]: the background, `BackgroundFLRW()` or `BackgroundDGP()` (default `BackgroundFLRW()`)
- `darkEnergyModel` [`AbstractDarkEnergy`]: the dark energy, `DarkEnergyLambda()` or `DarkEnergyCPL(w0, wa)`, with its parameters converted to `T` (default `DarkEnergyLambda()`, the only one allowed with `BackgroundDGP()`)
- `darkMatterModel` [`AbstractDarkMatter`]: the kind of dark matter, `DarkMatterCold()`, `DarkMatterWarm()` or `DarkMatterHot()`, which does not change the expansion rate (default `DarkMatterCold()`)
- `tabulateData` [`Bool`]: whether to build the tables, from which every conversion between redshifts and measures is then interpolated instead of integrated (default `false`)
- `tabulationRange` [`Tuple{Real, Real}`]: the range of redshifts `(zMin, zMax)` of the tables, converted to `T`, with ``-1 < z_\text{min} \le 0 < z_\text{max} < \infty``; used only with `tabulateData = true` (default `(0, 10_000)`)
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl for the integrals of the tables, used only with `tabulateData = true` (default `QuadGKJL()`); `CosmologicalModel{T}(model)` uses it for the tables of a tabulated model unless the model is already in `T`

# Exceptions
- `ArgumentError` from `CosmologicalModel{T}` if `T` is not a concrete type
- `DomainError` if, converted to `T`, `h` is not finite and positive, `Ωm` or `Ωr` is not finite and non-negative, `Ωk` is not finite, or `w0` or `wa` of a `DarkEnergyCPL` is not finite
- `DomainError` from `CosmologicalModel(h, Ωm)` and `CosmologicalModel(h, Ωm, Ωk)` if `Tcmb` or `Nν` is not finite and non-negative
- `DomainError` if `Ωb`, converted to `T`, is not finite and non-negative, and `ArgumentError` if it exceeds `Ωm`, since baryons are part of the matter
- `ArgumentError` with `BackgroundDGP()` if `darkEnergyModel` is not `DarkEnergyLambda()`, and `DomainError` if `Ωk ≥ 1` or `Ωm + Ωr + Ωk > 1` (see [`Cosmos._darkEnergyDensityParameter`](@ref))
- `DomainError` with `tabulateData = true` if `tabulationRange`, converted to `T`, does not satisfy ``-1 < z_\text{min} \le 0 < z_\text{max} < \infty`` (including `NaN`)
- `DomainError` (from `sqrt`) if ``E^2 < 0`` at a redshift of the tables
- `ErrorException` if an integral of the tables does not converge (see `Cosmos._integrate`)

# Example
```julia
h = 0.69
Ωm = 0.29
Ωk = 0.06

model1 = CosmologicalModel(h, Ωm) # flat ΛCDM, with Ωr from Tcmb and Nν
model2 = CosmologicalModel(h, Ωm, Ωk; Tcmb = 2.7255u"K", Nν = 3.04) # open ΛCDM
model3 = CosmologicalModel(h, Ωm, -Ωk, model1.Ωr) # closed ΛCDM, with Ωr given: Tcmb and Nν are nothing
model4 = CosmologicalModel(h, Ωm; darkEnergyModel = DarkEnergyCPL(-0.9, 0.1)) # flat, with w(a) = -0.9 + 0.1 (1 - a)
model5 = CosmologicalModel(h, Ωm; backgroundModel = BackgroundDGP()) # flat DGP braneworld, without dark energy
model6 = CosmologicalModel{Float32}(model1) # the same model in single precision
model7 = CosmologicalModel(h, Ωm; darkMatterModel = DarkMatterWarm()) # the expansion of model1, with the trait DarkMatterWarm
model8 = CosmologicalModel(h, Ωm; tabulateData = true, tabulationRange = (-0.5, 1e5)) # model1 with tables for -0.5 ≤ z ≤ 10⁵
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
mutable struct CosmologicalModel{T <: Real, B <: AbstractBackground, G <: AbstractUniverseGeometry, D <: AbstractDarkMatter, W <: AbstractDarkEnergy}
	const h::T
	const Ωm::T
	const Ωk::T
	const Ωr::T
	const ΩΛ::T
	const darkEnergyModel::W
	const Ωb::Maybe{T}
	const Tcmb::Maybe{T}
	const Nν::Maybe{T}
	const tables::Maybe{TablesModel{T}}

	CosmologicalModel{T}(h::Real, Ωm::Real, Ωk::Real, Ωr::Real, Tcmb::Maybe{Real}, Nν::Maybe{Real}; Ωb::Maybe{Real} = nothing, backgroundModel::AbstractBackground = BackgroundFLRW(), darkEnergyModel::AbstractDarkEnergy = DarkEnergyLambda(), darkMatterModel::AbstractDarkMatter = DarkMatterCold(), tabulateData::Bool = false, tabulationRange::Tuple{Real, Real} = (0, 10_000), integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T <: Real} = begin
		isconcretetype(T) || throw(ArgumentError("The element type $(T) is not a concrete type; use a concrete type such as Float64."))
		h = convert(T, h)
		Ωm = convert(T, Ωm)
		Ωk = convert(T, Ωk)
		Ωr = convert(T, Ωr)
		Ωb = convert(Maybe{T}, Ωb)

		isfinite(h) && h > 0 || throw(DomainError(h, "The dimensionless Hubble parameter h = $(h) must be finite and positive."))
		isfinite(Ωm) && Ωm ≥ 0 || throw(DomainError(Ωm, "The matter density parameter Ωm = $(Ωm) must be finite and non-negative."))
		isfinite(Ωr) && Ωr ≥ 0 || throw(DomainError(Ωr, "The radiation density parameter Ωr = $(Ωr) must be finite and non-negative."))
		isfinite(Ωk) || throw(DomainError(Ωk, "The curvature density parameter Ωk = $(Ωk) must be finite."))
		isnothing(Ωb) || (isfinite(Ωb) && Ωb ≥ 0) || throw(DomainError(Ωb, "The baryon density parameter Ωb = $(Ωb) must be finite and non-negative."))
		isnothing(Ωb) || Ωb ≤ Ωm || throw(ArgumentError("The baryon density parameter Ωb = $(Ωb) must not exceed the matter density parameter Ωm = $(Ωm), since baryons are part of the matter."))

		ΩΛ = _darkEnergyDensityParameter(backgroundModel, darkEnergyModel, Ωm, Ωk, Ωr)
		darkEnergyModel = _convertDarkEnergy(T, darkEnergyModel)
		tables = nothing
		if tabulateData
			zMin = T(first(tabulationRange))
			zMax = T(last(tabulationRange))
			-1 < zMin ≤ 0 < zMax && isfinite(zMax) || throw(DomainError(tabulationRange, "The range of redshifts of the tables must satisfy -1 < zMin ≤ 0 < zMax < ∞, but it is zMin = $(zMin) and zMax = $(zMax) in $(T)."))
			tables = _buildTables(T, (backgroundModel = backgroundModel, Ωm = Ωm, Ωk = Ωk, Ωr = Ωr, ΩΛ = ΩΛ, darkEnergyModel = darkEnergyModel), zMin, zMax, integrator)
		end
		G = typeof(_geometryFromCurvature(Ωk))

		return new{T, typeof(backgroundModel), G, typeof(darkMatterModel), typeof(darkEnergyModel)}(h, Ωm, Ωk, Ωr, ΩΛ, darkEnergyModel, Ωb, Tcmb, Nν, tables)
	end
end

CosmologicalModel(h::Real, Ωm::Real, Ωk::Real = 0; darkEnergyModel::AbstractDarkEnergy = DarkEnergyLambda(), kwargs...) = begin
	T = float(promote_type(typeof(h), typeof(Ωm), typeof(Ωk), eltype(darkEnergyModel)))
	return CosmologicalModel{T}(h, Ωm, Ωk; darkEnergyModel = darkEnergyModel, kwargs...)
end

CosmologicalModel(h::Real, Ωm::Real, Ωk::Real, Ωr::Real; darkEnergyModel::AbstractDarkEnergy = DarkEnergyLambda(), kwargs...) = begin
	T = float(promote_type(typeof(h), typeof(Ωm), typeof(Ωk), typeof(Ωr), eltype(darkEnergyModel)))
	return CosmologicalModel{T}(h, Ωm, Ωk, Ωr; darkEnergyModel = darkEnergyModel, kwargs...)
end

CosmologicalModel{T}(h::Real, Ωm::Real, Ωk::Real = 0; Tcmb::MaybeUnit{Temperature} = getUnitSystemModule(ɄnitSys).T_CMB, Nν::Real = 3.04, kwargs...) where {T <: Real} = begin
	TcmbKelvin = unitifyQuantity(ɄnitSys, Tcmb, u"K")
	return CosmologicalModel{T}(h, Ωm, Ωk, computeRadiationDensityParameter(h, TcmbKelvin, Nν), TcmbKelvin, Nν; kwargs...)
end

CosmologicalModel{T}(h::Real, Ωm::Real, Ωk::Real, Ωr::Real; kwargs...) where {T <: Real} = begin
	return CosmologicalModel{T}(h, Ωm, Ωk, Ωr, nothing, nothing; kwargs...)
end

CosmologicalModel{T}(model::CosmologicalModel{T}; kwargs...) where {T <: Real} = begin
	return model
end

CosmologicalModel{T}(model::CosmologicalModel; integrator::AbstractIntegralAlgorithm = QuadGKJL()) where {T <: Real} = begin
	tables = model.tables
	tabulation = isnothing(tables) ? (; ) : (tabulateData = true, tabulationRange = (tables.zMin, tables.zMax))
	return CosmologicalModel{T}(model.h, model.Ωm, model.Ωk, model.Ωr, model.Tcmb, model.Nν; Ωb = model.Ωb, backgroundModel = getBackground(model), darkEnergyModel = model.darkEnergyModel, darkMatterModel = getDarkMatter(model), integrator = integrator, tabulation...)
end



# ----------------------------------------------------------------------------------------------- #
#
Base.broadcastable(model::CosmologicalModel) = Ref(model)

@inline Base.eltype(::CosmologicalModel{T}) where {T} = T



# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getParametersEquationOfState(model)

Return the parameters of the equation of state of the dark energy of a `CosmologicalModel`, ``(w_0, w_a)``, with ``w(a) = w_0 + w_a (1 - a)`` (see [`Cosmos.AbstractDarkEnergy`](@ref)).
"""
@inline getParametersEquationOfState(model::CosmologicalModel{T}) where {T} = getParametersEquationOfState(T, model.darkEnergyModel)


@doc raw"""
	computeRadiationDensityParameter(h, Tcmb, Nν)

Density parameter of the radiation, photons and ``N_\nu`` species of massless neutrinos, for the CMB temperature `Tcmb` (in kelvin) and the dimensionless Hubble parameter `h`:
```math
	\Omega_\text{r} = \Omega_\gamma \left[ 1 + N_\nu \frac{7}{8} \left( \frac{4}{11} \right)^{4/3} \right] ,
	\qquad
	\Omega_\gamma = \frac{\rho_\gamma}{\rho_\text{c}} = \frac{4 \sigma T_\text{cmb}^4 / c^3}{3 H_0^2 / (8 \pi G)} = \frac{32 \pi G \sigma T_\text{cmb}^4}{3 c^3 H_0^2} .
```
The photon energy density is that of a blackbody, ``\rho_\gamma c^2 = 4 \sigma T^4 / c``, and each neutrino species contributes ``7/8`` of it per degree of freedom, at the temperature ``T_\nu = (4/11)^{1/3} T_\text{cmb}`` it has after electron-positron annihilation.
The constants ``G``, ``\sigma`` and ``c`` are the CODATA 2022 values of Cosmonstants.jl.
The result is in at least double precision.
It serves the constructors of [`CosmologicalModel`](@ref) without the argument `Ωr`.

# Input
- `h` [`Real`]: the dimensionless Hubble parameter
- `Tcmb` [`Real`]: the CMB temperature today, in kelvin
- `Nν` [`Real`]: the effective number of species of massless neutrinos

# Exceptions
- `DomainError` if `h` is not finite and positive, or if `Tcmb` or `Nν` is not finite and non-negative
"""
function computeRadiationDensityParameter(h::Real, Tcmb::Real, Nν::Real)
	if ! isfinite(h) || h ≤ 0
		throw(DomainError(h, "The dimensionless Hubble parameter h = $(h) must be finite and positive."))
	end
	checkTemperatureAndNeutrinos(Tcmb, Nν)

	F = promote_type(float(typeof(h)), float(typeof(Tcmb)), float(typeof(Nν)), Float64)
	H₀ = F(h) * H0_h
	constants = getUnitSystemModule(ɄnitSys)
	Ωγ = 32 * F(π) * constants.G * constants.σ * F(Tcmb) ^ 4 / (3 * constants.c_0 ^ 3 * H₀ ^ 2)
	return Ωγ * (1 + F(Nν) * 7 / 8 * (F(4) / 11) ^ (F(4) / 3))
end


@doc """
	checkTemperatureAndNeutrinos(Tcmb, Nν)

Throw a `DomainError` if the CMB temperature `Tcmb` (in kelvin) or the effective number of neutrino species `Nν` is not finite and non-negative.
It serves [`Cosmos.computeRadiationDensityParameter`](@ref).
"""
function checkTemperatureAndNeutrinos(Tcmb::Real, Nν::Real)
	isfinite(Tcmb) && Tcmb ≥ 0 || throw(DomainError(Tcmb, "The CMB temperature Tcmb = $(Tcmb) must be finite and non-negative (in kelvin)."))
	isfinite(Nν) && Nν ≥ 0 || throw(DomainError(Nν, "The effective number of neutrino species Nν = $(Nν) must be finite and non-negative."))
	return nothing
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	CosmologyPlanck(; tabulateData = false, tabulationRange = (0, 10_000), integrator = QuadGKJL())

Flat ΛCDM model with the cosmological parameters of Planck 2018 (Planck 2018 VI, Table 2, column TT,TE,EE+lowE+lensing): ``H_0 = 67.36 \pm 0.54`` km s⁻¹ Mpc⁻¹, ``\Omega_\text{m} = 0.3153 \pm 0.0073`` and ``\Omega_\text{b} h^2 = 0.02237 \pm 0.00015``.
The model takes the central values, `h = 0.6736`, `Ωm = 0.3153` and `Ωb = 0.02237 / h²`; the uncertainties are not propagated.
The radiation density parameter follows from `Tcmb = 2.7255` K and `Nν = 3.04`, the defaults of [`CosmologicalModel`](@ref) (see `Cosmos.computeRadiationDensityParameter`), and `ΩΛ` from the closure relation.
The model is in `Float64`; `CosmologicalModel{Float32}(CosmologyPlanck())` is the single route to the same model in single precision (its tables, if any, are recomputed in `Float32`).
It is the default model of the package (see `Cosmos.defaultCosmology`), without tables.

# Keywords
- `tabulateData` [`Bool`]: whether to build the tables of the model, from which every conversion between redshifts and measures is then interpolated instead of integrated (default `false`; see [`CosmologicalModel`](@ref))
- `tabulationRange` [`Tuple{Real, Real}`]: the range of redshifts `(zMin, zMax)` of the tables, with ``-1 < z_\text{min} \le 0 < z_\text{max} < \infty``; used only with `tabulateData = true` (default `(0, 10_000)`)
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl for the integrals of the tables, used only with `tabulateData = true` (default `QuadGKJL()`)

# Output
- `CosmologicalModel{Float64}`: the model

# Exceptions
- `DomainError` with `tabulateData = true` if `tabulationRange` is not a valid range of redshifts (see [`CosmologicalModel`](@ref))

# Reference
	"Planck 2018 results. VI. Cosmological parameters"
	Planck Collaboration
	Astronomy and Astrophysics 641 (2020) A6
	arXiv:1807.06209
	doi:10.1051/0004-6361/201833910
	bibkey: planck2020a
"""
function CosmologyPlanck(; tabulateData::Bool = false, tabulationRange::Tuple{Real, Real} = (0, 10_000), integrator::AbstractIntegralAlgorithm = QuadGKJL())
	h = 0.6736
	return CosmologicalModel(h, 0.3153; Ωb = 0.02237 / h ^ 2, tabulateData = tabulateData, tabulationRange = tabulationRange, integrator = integrator)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getBackground(model)

The background of a `CosmologicalModel`, its type parameter `B`: `BackgroundFLRW()` or `BackgroundDGP()` (see [`Cosmos.AbstractBackground`](@ref)).
It is known at compile time, and fixes the expansion rate of the model (see [`Cosmos.computeScaledExpansionRate`](@ref)).

# Input
- `model` [`CosmologicalModel`]: the cosmological model

# Output
- `AbstractBackground`: the background
"""
@inline getBackground(::CosmologicalModel{T, B}) where {T, B} = B()


@doc """
	getGeometry(model)

The spatial geometry of a `CosmologicalModel`, its type parameter `G`: `UniverseGeometryFlat()`, `UniverseGeometryOpen()` or `UniverseGeometryClosed()` (see [`Cosmos.AbstractUniverseGeometry`](@ref)).
It is fixed by the sign of `Ωk` at construction, and hence known at compile time.

# Input
- `model` [`CosmologicalModel`]: the cosmological model

# Output
- `AbstractUniverseGeometry`: the geometry
"""
@inline getGeometry(::CosmologicalModel{T, B, G}) where {T, B, G} = G()


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	isFlat(model)

Determine whether a `CosmologicalModel` has a flat geometry, i.e. whether its curvature density parameter `Ωk` is zero (see [`getGeometry`](@ref)), decided at compile time from its type parameter `G`.

# Input
- `model` [`CosmologicalModel`]: the cosmological model

# Output
- `Bool`
"""
@inline isFlat(::CosmologicalModel) = false
@inline isFlat(::CosmologicalModel{T, B, UniverseGeometryFlat}) where {T <: Real, B <: AbstractBackground} = true


@doc """
	isOpen(model)

Determine whether a `CosmologicalModel` has an open geometry (negative spatial curvature), i.e. whether its curvature density parameter `Ωk` is positive (see [`getGeometry`](@ref)), decided at compile time from its type parameter `G`.

# Input
- `model` [`CosmologicalModel`]: the cosmological model

# Output
- `Bool`
"""
@inline isOpen(::CosmologicalModel) = false
@inline isOpen(::CosmologicalModel{T, B, UniverseGeometryOpen}) where {T <: Real, B <: AbstractBackground} = true


@doc """
	isClosed(model)

Determine whether a `CosmologicalModel` has a closed geometry (positive spatial curvature), i.e. whether its curvature density parameter `Ωk` is negative (see [`getGeometry`](@ref)), decided at compile time from its type parameter `G`.

# Input
- `model` [`CosmologicalModel`]: the cosmological model

# Output
- `Bool`
"""
@inline isClosed(::CosmologicalModel) = false
@inline isClosed(::CosmologicalModel{T, B, UniverseGeometryClosed}) where {T <: Real, B <: AbstractBackground} = true


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getDarkMatter(model)

The kind of dark matter of a `CosmologicalModel`, its type parameter `D`: `DarkMatterCold()`, `DarkMatterWarm()` or `DarkMatterHot()` (see [`Cosmos.AbstractDarkMatter`](@ref)).
It does not change the expansion rate of the model.

# Input
- `model` [`CosmologicalModel`]: the cosmological model

# Output
- `AbstractDarkMatter`: the dark matter
"""
@inline getDarkMatter(::CosmologicalModel{T, B, G, D}) where {T, B, G, D} = D()


@doc """
	isCold(model)

Determine whether a `CosmologicalModel` has cold dark matter, `DarkMatterCold` (see [`getDarkMatter`](@ref)), decided at compile time from its type parameter `D`.

# Input
- `model` [`CosmologicalModel`]: the cosmological model

# Output
- `Bool`
"""
@inline isCold(::CosmologicalModel) = false
@inline isCold(::CosmologicalModel{T, B, G, DarkMatterCold}) where {T <: Real, B <: AbstractBackground, G <: AbstractUniverseGeometry} = true


@doc """
	isWarm(model)

Determine whether a `CosmologicalModel` has warm dark matter, `DarkMatterWarm` (see [`getDarkMatter`](@ref)), decided at compile time from its type parameter `D`.

# Input
- `model` [`CosmologicalModel`]: the cosmological model

# Output
- `Bool`
"""
@inline isWarm(::CosmologicalModel) = false
@inline isWarm(::CosmologicalModel{T, B, G, DarkMatterWarm}) where {T <: Real, B <: AbstractBackground, G <: AbstractUniverseGeometry} = true


@doc """
	isHot(model)

Determine whether a `CosmologicalModel` has hot dark matter, `DarkMatterHot` (see [`getDarkMatter`](@ref)), decided at compile time from its type parameter `D`.

# Input
- `model` [`CosmologicalModel`]: the cosmological model

# Output
- `Bool`
"""
@inline isHot(::CosmologicalModel) = false
@inline isHot(::CosmologicalModel{T, B, G, DarkMatterHot}) where {T <: Real, B <: AbstractBackground, G <: AbstractUniverseGeometry} = true


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	hasCosmologicalConstant(model)

Determine whether the dark energy of a `CosmologicalModel` is a cosmological constant, i.e. whether its equation of state has `w0 == -1` and `wa == 0`.
The test is on the values, not on the type: it is `true` for [`DarkEnergyLambda`](@ref), and also for a [`DarkEnergyCPL`](@ref) with `w0 = -1` and `wa = 0`, whose density is constant too.
It does not test `ΩΛ`: it is also `true` for a model with `ΩΛ = 0`, such as a model with the background [`BackgroundDGP`](@ref), whose dark energy is `DarkEnergyLambda()`.

# Input
- `model` [`CosmologicalModel`]: the cosmological model

# Output
- `Bool`
"""
@inline hasCosmologicalConstant(model::CosmologicalModel) = begin
	w0, wa = getParametersEquationOfState(model)
	return w0 == -1 && iszero(wa)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	computeScaledExpansionRate(model, a)
	computeScaledExpansionRate(expansion, a)
	computeScaledExpansionRate(background, model, a)

The scaled expansion rate ``a^2 E(a)`` of the model `model` with the background `background` (by default that of the model, see [`getBackground`](@ref)), finite at ``a \to 0`` if there is radiation.
While a model is built, `expansion`, the named tuple of its background (`backgroundModel`) and of the parameters of its expansion rate (`Ωm`, `Ωk`, `Ωr`, `ΩΛ` and `darkEnergyModel`), takes its place (see [`CosmologicalModel`](@ref)).
For [`BackgroundFLRW`](@ref),
```math
	a^2 E(a) = \sqrt{\Omega_\text{r} + (\Omega_\text{m} + \Omega_k a) a + \Omega_\Lambda a^4 \frac{\rho_\Lambda(a)}{\rho_\Lambda(1)}} ,
```
with the density of dark energy relative to its present-day value from [`Cosmos._darkEnergyDensityRatio`](@ref) (see [`Cosmos._a⁴DarkEnergy`](@ref)); at ``a = 1`` the sum is grouped as ``[\Omega_\text{r} + (\Omega_\text{m} + \Omega_k)] + \Omega_\Lambda``, the grouping of the closure relation, so that ``E(0) = 1`` exactly under the condition stated in [`BackgroundFLRW`](@ref).
For [`BackgroundDGP`](@ref),
```math
	a^2 E(a) = \sqrt{\left[ \sqrt{\Omega_{r_c}} \, a^2 + \sqrt{\Omega_{r_c} a^4 + \Omega_\text{m} a + \Omega_\text{r}} \right]^2 + \Omega_k a^2} ,
```
with ``\sqrt{\Omega_{r_c}}`` from the closure relation (see [`Cosmos.computeCrossoverRoot`](@ref)).
The integrands of the distances, times and ages are written with it (see [`Cosmos._χ`](@ref), [`Cosmos._τ`](@ref) and [`Cosmos._α`](@ref)).
It is computed in the promoted type of `a` and of the parameters, and throws a `DomainError` (from `sqrt`) if ``E^2(a) < 0``, i.e. if no expanding universe reaches the scale factor `a`.
"""
@inline computeScaledExpansionRate(model::CosmologicalModel, a::Real) = computeScaledExpansionRate(getBackground(model), model, a)

@inline computeScaledExpansionRate(expansion::NamedTuple, a::Real) = computeScaledExpansionRate(expansion.backgroundModel, expansion, a)

@inline computeScaledExpansionRate(::BackgroundFLRW, model, a::Real) = sqrt(model.Ωr + (model.Ωm + model.Ωk * a) * a + model.ΩΛ * _a⁴DarkEnergy(model.darkEnergyModel, a))

@inline computeScaledExpansionRate(::BackgroundDGP, model, a::Real) = begin
	a² = a * a
	sqrtΩrc = computeCrossoverRoot(model.Ωm, model.Ωk, model.Ωr)
	return sqrt((sqrtΩrc * a² + sqrt(sqrtΩrc ^ 2 * a² ^ 2 + model.Ωm * a + model.Ωr)) ^ 2 + model.Ωk * a²)
end


@doc raw"""
	computeCrossoverRoot(Ωm, Ωk, Ωr)

The square root of the crossover density parameter of [`BackgroundDGP`](@ref), from its closure relation:
```math
	\sqrt{\Omega_{r_c}} = \frac{1 - \Omega_k - \Omega_\text{m} - \Omega_\text{r}}{2 \sqrt{1 - \Omega_k}} .
```
It serves [`Cosmos.computeScaledExpansionRate`](@ref), which computes it at each call from the parameters of the model.
"""
@inline computeCrossoverRoot(Ωm::Real, Ωk::Real, Ωr::Real) = (1 - Ωk - Ωm - Ωr) / (2 * sqrt(1 - Ωk))


# ----------------------------------------------------------------------------------------------- #
