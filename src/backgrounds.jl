export
	BackgroundFLRW,
	BackgroundDGP

public
	AbstractBackground


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	AbstractBackground

Trait for the background of a [`CosmologicalModel`](@ref): the law that fixes the expansion rate ``E(a) = H(a) / H_0`` of a homogeneous and isotropic universe from the parameters of the model, as a function of the scale factor ``a = 1 / (1 + z)``.
It is a type parameter of the model, given by the keyword `backgroundModel` of its constructors (default `BackgroundFLRW()`), and returned by [`getBackground`](@ref).
The parameters themselves (`h`, `Ωm`, `Ωk`, `Ωr`, `ΩΛ` and the dark energy) are fields of the model.
Its subtypes are [`BackgroundFLRW`](@ref), general relativity, and [`BackgroundDGP`](@ref), the self-accelerating braneworld of Dvali, Gabadadze and Porrati.
Each background defines the scaled expansion rate ``a^2 E(a)`` (see [`Cosmos.computeScaledExpansionRate`](@ref)) and the closure relation that fixes `ΩΛ` (see [`Cosmos._darkEnergyDensityParameter`](@ref)).
"""
abstract type AbstractBackground end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	BackgroundFLRW()

Friedmann-Lemaître-Robertson-Walker background of general relativity, with matter, radiation, spatial curvature and dark energy (see [`Cosmos.AbstractBackground`](@ref)).
Its expansion rate is
```math
	E^2(a) = \Omega_\text{r} a^{-4} + \Omega_\text{m} a^{-3} + \Omega_k a^{-2} + \Omega_\Lambda \frac{\rho_\Lambda(a)}{\rho_\Lambda(1)} ,
```
where the density of dark energy relative to its present-day value is fixed by the dark energy of the model, [`DarkEnergyLambda`](@ref) or [`DarkEnergyCPL`](@ref) (see [`Cosmos.AbstractDarkEnergy`](@ref)).
It is the default background of [`CosmologicalModel`](@ref).

There is no argument `ΩΛ`: dark energy closes the budget, ``E(a = 1) = 1``, with
```math
	\Omega_\Lambda = 1 - [\Omega_\text{r} + (\Omega_\text{m} + \Omega_k)] ,
```
computed in `T` with the grouping in which [`Cosmos.computeScaledExpansionRate`](@ref) evaluates ``E^2(a = 1)``.
Hence, if the computed sum ``s = \Omega_\text{r} + (\Omega_\text{m} + \Omega_k)`` satisfies ``0 \le s \le 2`` (i.e. ``-1 \le \Omega_\Lambda \le 1``), then ``E(0) = 1`` exactly in binary floating-point arithmetic with round-to-nearest-even.
Proof: `1 - s` is exact for ``1/2 \le s \le 2`` (Sterbenz's lemma), so that `s + (1 - s)` is exactly 1.
For ``0 \le s < 1/2``, ``1 - s`` lies in ``(1/2, 1]``, where the floating-point numbers of `T` are ``\varepsilon / 2`` apart (``\varepsilon`` = `eps(T)`), so its rounding error is at most ``\varepsilon / 4``; the exact sum ``s + \text{fl}(1 - s)`` then lies within ``\varepsilon / 4`` of 1 and rounds to 1 (a tie at ``1 - \varepsilon / 4`` rounds to the even neighbour, 1).
The dark-energy term is exactly ``\Omega_\Lambda`` at ``a = 1``.
Consequently, [`getHubbleConstant`](@ref) is exactly `100 h` km s⁻¹ Mpc⁻¹.
"""
struct BackgroundFLRW <: AbstractBackground
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	BackgroundDGP()

Self-accelerating branch of the Dvali-Gabadadze-Porrati braneworld, in which gravity leaks into a fifth dimension beyond the crossover scale ``r_c``, and the expansion accelerates without dark energy (see [`Cosmos.AbstractBackground`](@ref)).
The Friedmann equation on the brane is (Deffayet 2001)
```math
	H^2 + \frac{k c^2}{a^2} - \frac{c}{r_c} \sqrt{H^2 + \frac{k c^2}{a^2}} = \frac{8 \pi G}{3} \rho ,
```
where ``\rho`` is the density of matter and radiation.
With the crossover density parameter ``\Omega_{r_c} = c^2 / (4 r_c^2 H_0^2)``, its expanding solution is
```math
	E^2(a) = \left[ \sqrt{\Omega_{r_c}} + \sqrt{\Omega_{r_c} + \Omega_\text{m} a^{-3} + \Omega_\text{r} a^{-4}} \right]^2 + \Omega_k a^{-2} .
```
The closure relation ``E(a = 1) = 1`` fixes ``\Omega_{r_c}``:
```math
	\sqrt{\Omega_{r_c}} = \frac{1 - \Omega_k - \Omega_\text{m} - \Omega_\text{r}}{2 \sqrt{1 - \Omega_k}} ,
```
which requires ``\Omega_k < 1`` and ``\Omega_\text{m} + \Omega_\text{r} + \Omega_k \le 1``; for ``\Omega_\text{m} + \Omega_\text{r} + \Omega_k = 1``, ``\Omega_{r_c} = 0`` and the background is that of [`BackgroundFLRW`](@ref) without dark energy.
A model with this background has no dark energy: its dark energy is [`DarkEnergyLambda`](@ref) with `ΩΛ = 0`, and any other dark energy is rejected.
Unlike for [`BackgroundFLRW`](@ref), ``E(0) = 1`` holds only up to rounding.

# Reference
	"Cosmology on a Brane in Minkowski Bulk"
	C. Deffayet
	Physics Letters B 502 (2001) 199
	arXiv:hep-th/0010186
	doi:10.1016/S0370-2693(01)00160-5
	"Accelerated Universe from Gravity Leaking to Extra Dimensions"
	C. Deffayet, G. Dvali and G. Gabadadze
	Physical Review D 65 (2002) 044023
	arXiv:astro-ph/0105068
	doi:10.1103/PhysRevD.65.044023
"""
struct BackgroundDGP <: AbstractBackground
end


###################################################################################################
#                                         expansion rate                                          #
###################################################################################################


@doc raw"""
	_scalingFunctionAt(model, z)

The expansion rate ``E(z) = H(z) / H_0 = a^2 E(a) / a^2`` of the model `model` at the redshift `z`, with ``a = 1 / (1 + z)`` (see [`Cosmos.computeScaledExpansionRate`](@ref)); the function `E` of Cosmology.jl.
The scale factor is computed in the wider of the element type of the parameters of the model (that of `Ωk`, so that `model` may also be the named tuple of [`Cosmos.computeScaledExpansionRate`](@ref)) and the type of `z` (`promote_type`), so that a redshift narrower than the model (e.g. a `Float32` redshift in a `Float64` model) does not reduce the precision.
For `z = 0` of a type not wider than that of the model, ``a = 1``, and ``E = 1`` exactly for [`BackgroundFLRW`](@ref), under the condition stated there.
"""
@inline _scalingFunctionAt(model, z::Real) = begin
	a = 1 / (1 + convert(promote_type(typeof(model.Ωk), typeof(z)), z))
	return computeScaledExpansionRate(model, a) / a ^ 2
end


# ----------------------------------------------------------------------------------------------- #
