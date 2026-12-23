###################################################################################################
#                              integrals of the background cosmology                              #
###################################################################################################


@doc raw"""
	_integrateScaleFactor(integrand, cosmo, a, a0, integrator)

Integral over the scale factor
```math
	\int\limits_{a}^{a_0} f(x) \, \text{d} x
```
of the integrand `f(x) = integrand(x, cosmo)`, computed by `solve` of Integrals.jl with the algorithm `integrator` (e.g. `QuadGKJL()`, the adaptive Gauss-Kronrod rule of QuadGK.jl).
The limits are converted to their promoted floating-point type `F`; the integral is negative for ``a > a_0``.
The relative tolerance is ``\sqrt{\varepsilon}`` of `F`, without absolute tolerance, which is the default of QuadGK.jl for these limits; the callers pass limits in at least double precision (see [`Cosmos._scaleFactorDouble`](@ref)), so that the tolerance is at most ``\sqrt{\varepsilon_\text{Float64}} \approx 1.5 \times 10^{-8}``.
The tolerance is the target of the error estimate of the algorithm (QuadGK.jl stops subdividing when its estimate falls below it), which is not a guaranteed bound on the error.
The problem is out of place, with an `IntegralFunction{false}` and the cosmology as its parameter, which keeps the result inferred and avoids the cost of the generic constructor of `IntegralProblem`.

# Input
- `integrand` [`Function`]: the integrand `f(x, cosmo)` (see [`Cosmos._comovingIntegrand`](@ref))
- `cosmo` [`AbstractCosmology`]: the background cosmology, the parameter of the integrand
- `a`, `a0` [`Real`]: the limits of the integral
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Real`: the integral, in the promoted type of the limits and of the integrand

# Exceptions
- `DomainError` (from `sqrt`) if ``E^2 < 0`` at a node of the algorithm between `a` and `a0`, where no expanding universe reaches the scale factor
- `ErrorException` if the return code of Integrals.jl is not successful
"""
function _integrateScaleFactor(integrand::I, cosmo::AbstractCosmology, a::Real, a0::Real, integrator::AbstractIntegralAlgorithm) where {I}
	F = float(promote_type(typeof(a), typeof(a0)))
	problem = IntegralProblem{false}(IntegralFunction{false}(integrand, nothing), (F(a), F(a0)), cosmo)
	solution = solve(problem, integrator; reltol = sqrt(eps(F)), abstol = zero(F))
	if ! SciMLBase.successful_retcode(solution)
		throw(ErrorException("The integral from a = $(a) to a = $(a0) with the algorithm $(integrator) of Integrals.jl failed, with return code $(solution.retcode)."))
	end
	return solution.u
end


@doc raw"""
	_scaleFactorDouble(z)

Scale factor ``a = 1 / (1 + z)`` of the redshift `z`, converted to at least double precision (see [`Cosmos._doublePrecision`](@ref)) before the division.
It forms the limits of the integrals, whose relative tolerance is ``\sqrt{\varepsilon}`` of their type (see [`Cosmos._integrateScaleFactor`](@ref)).
"""
@inline _scaleFactorDouble(z::Real) = 1 / (1 + _doublePrecision(z))


@doc raw"""
	_comovingIntegrand(a, cosmo)
	_lookbackIntegrand(a, cosmo)

Integrands over the scale factor of the comoving distance, ``1 / [a^2 E(a)]``, in units of the present-day Hubble distance, and of the lookback time and the age, ``a / [a^2 E(a)] = 1 / [a E(a)]``, in units of the present-day Hubble time (see [`Cosmos._a²E`](@ref)).
They are the integrands of the internal functions `Z` and `T` of Cosmology.jl, in the form `f(u, p)` of an `IntegralFunction` of Integrals.jl, with the cosmology as the parameter `p`.
"""
@inline _comovingIntegrand(a::Real, cosmo::AbstractCosmology) = 1 / _a²E(cosmo, a)
@inline _lookbackIntegrand(a::Real, cosmo::AbstractCosmology) = a / _a²E(cosmo, a)


###################################################################################################
#                               measures of the background cosmology                              #
###################################################################################################


@doc raw"""
	_comovingDistance(cosmo, z, z0, integrator)
	_transverseComovingDistance(cosmo, z, z0, integrator)
	_angularDiameterDistance(cosmo, z, z0, integrator)

Line-of-sight comoving distance, transverse comoving distance and angular-diameter distance of a source at the redshift `z` for an observer at `z0`:
```math
d_C = d_H \int_{z_0}^{z} \frac{\text{d} z'}{E(z')} = d_H \int_{a}^{a_0} \frac{\text{d} a'}{a'^2 E(a')} ,
\qquad
d_M = S_k(d_C) ,
\qquad
d_A = \frac{d_M}{1 + z} ,
```
with ``a = 1 / (1 + z)``, ``a_0 = 1 / (1 + z_0)``, the present-day Hubble distance ``d_H = c / H_0``, and the function ``S_k`` of the geometry (see [`Cosmos.transverseFromComoving`](@ref)).
They are positive for `z > z0`.
The source is the first redshift, unlike the two-redshift functions of Cosmology.jl, which take the observer first.
The integral is computed by [`Cosmos._integrateScaleFactor`](@ref) with the integrand [`Cosmos._comovingIntegrand`](@ref), between scale factors in at least double precision (see [`Cosmos._scaleFactorDouble`](@ref)), with the relative tolerance ``\sqrt{\varepsilon}`` of their type; the factor ``1 + z`` of ``d_A`` is also computed in at least double precision.
Since the scale factors are rounded before the integration, the width ``a_0 - a`` of the interval, and hence the distance, has a relative error of about ``\varepsilon / |z - z_0|`` when the redshifts are close (e.g. about ``10^{-8}`` at ``z = 10^{-8}`` and ``10^{-10}`` at ``z = 10^{-6}`` for ``z_0 = 0`` in `Float64`), as in Cosmology.jl.
The integrand requires ``E^2 > 0`` between the redshifts; otherwise `sqrt` throws a `DomainError`.

# Input
- `cosmo` [`AbstractCosmology`]: the background cosmology
- `z` [`Real`]: the redshift of the source
- `z0` [`Real`]: the redshift of the observer
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Length`: the distance, in Mpc
"""
@inline _comovingDistance(cosmo::AbstractCosmology, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin
	return _hubbleDistanceToday(cosmo) * _integrateScaleFactor(_comovingIntegrand, cosmo, _scaleFactorDouble(z), _scaleFactorDouble(z0), integrator)
end

@inline _transverseComovingDistance(cosmo::AbstractCosmology, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin
	return transverseFromComoving(cosmo, _comovingDistance(cosmo, z, z0, integrator), _hubbleDistanceToday(cosmo))
end

@inline _angularDiameterDistance(cosmo::AbstractCosmology, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) = begin
	return _transverseComovingDistance(cosmo, z, z0, integrator) / (1 + _doublePrecision(z))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_ageAt(cosmo, z, integrator)

Age of the Universe at the redshift `z`, the time elapsed since ``a = 0``:
```math
	t(z) = t_H \int_0^{a} \frac{\text{d} a'}{a' E(a')} ,
```
with ``a = 1 / (1 + z)`` and the present-day Hubble time ``t_H = 1 / H_0``; the function `age` of Cosmology.jl.
The integral is computed by [`Cosmos._integrateScaleFactor`](@ref) with the integrand [`Cosmos._comovingIntegrand`](@ref), with ``a`` in at least double precision (see [`Cosmos._scaleFactorDouble`](@ref)) and the relative tolerance ``\sqrt{\varepsilon}`` of its type.
It is finite if ``a E(a)`` diverges fast enough as ``a \to 0``, e.g. with matter or radiation; otherwise (e.g. dark energy alone) the integral diverges and the value returned by the algorithm is not meaningful.
The integrand requires ``E^2 > 0`` on ``(0, a]``; otherwise `sqrt` throws a `DomainError`.

# Input
- `cosmo` [`AbstractCosmology`]: the background cosmology
- `z` [`Real`]: the redshift
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Time`: the age, in Gyr
"""
@inline _ageAt(cosmo::AbstractCosmology, z::Real, integrator::AbstractIntegralAlgorithm) = begin
	a = _scaleFactorDouble(z)
	return _hubbleTimeToday(cosmo) * _integrateScaleFactor(_lookbackIntegrand, cosmo, zero(a), a, integrator)
end


###################################################################################################
#                                         comoving volume                                         #
###################################################################################################


@doc raw"""
	_comovingVolume(cosmo, z, integrator)

Full-sky comoving volume within the redshift `z`, for a present-day observer:
```math
V_C = \frac{4 \pi}{3} d_C^3 \, W\left( \Omega_k \frac{d_C^2}{d_H^2} \right) ,
```
with the comoving distance ``d_C`` (see [`Cosmos._comovingDistance`](@ref)), the present-day Hubble distance ``d_H`` and the factor ``W`` of the curvature (see [`Cosmos._comovingVolumeFactor`](@ref)).
Written in terms of ``d_C`` instead of the transverse comoving distance, it is valid beyond the equator of a closed universe, unlike the expression with ``\arcsin`` of Cosmology.jl, and the series of ``W`` avoids the cancellation of that expression at small redshifts.
The relative error is then about 3 times that of ``d_C`` (see [`Cosmos._comovingDistance`](@ref)), which grows as ``\varepsilon / z`` at small redshifts.

# Input
- `cosmo` [`AbstractCosmology`]: the background cosmology
- `z` [`Real`]: the redshift
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Volume`: the volume, in Mpc³
"""
@inline _comovingVolume(cosmo::AbstractCosmology, z::Real, integrator::AbstractIntegralAlgorithm) = begin
	dC = _comovingDistance(cosmo, z, zero(z), integrator)
	χ = dC / _hubbleDistanceToday(cosmo)
	return 4π / 3 * dC ^ 3 * _comovingVolumeFactor(_curvatureParameter(cosmo) * χ ^ 2)
end


@doc raw"""
	_comovingVolumeFactor(v)

Ratio ``W(v)`` of the comoving volume of a curved universe to that of a flat one with the same comoving distance ``\chi = d_C / d_H``, as a function of ``v = \Omega_k \chi^2``.
The full-sky comoving volume within the comoving distance ``d_C`` is
```math
	V_C = 4 \pi d_H^3 \int_0^\chi S_k^2(\chi') \, \text{d} \chi'
		= \frac{4 \pi}{3} d_C^3 \, W(\Omega_k \chi^2) ,
```
with ``S_k`` the transverse comoving distance in units of ``d_H`` (see [`Cosmos.transverseFromComoving`](@ref)), and, with ``y = \sqrt{|v|}``,
```math
	W(v) =
		\begin{cases}
			\dfrac{3 [\sinh(2 y) - 2 y]}{4 y^3} & v > 0 \\
			1 & v = 0 \\
			\dfrac{3 [2 y - \sin(2 y)]}{4 y^3} & v < 0
		\end{cases}
		= \sum_{k = 1}^\infty \frac{3 \cdot 2^{2 k - 1} v^{k - 1}}{(2 k + 1)!} = 1 + \frac{v}{5} + \frac{2 v^2}{105} + \dots
```
The function is entire in ``v``, and the series is used for ``|v| < 1``, where the closed forms lose accuracy by cancellation (relative error ``\sim \varepsilon / |v|``); it is summed until a term is below ``\varepsilon`` relative to the sum (at most 12 terms in `Float64`, for ``v \to -1``).
For ``|v| \ge 1`` the closed forms lose at most a factor of about 3 to cancellation.
This form, in terms of ``\chi``, is also valid beyond the equator of a closed universe (``y > \pi / 2``), where ``d_M`` decreases and the expressions in terms of ``d_M`` (Hogg 1999, eq. 29) would need the other branch of ``\arcsin``.

# Input
- `v` [`Real`]: the argument ``\Omega_k (d_C / d_H)^2``

# Output
- `Real`: ``W(v)``, in the floating-point type of `v`
"""
@inline _comovingVolumeFactor(v::Real) = begin
	abs(v) < 1 || return _comovingVolumeFactorClosedForm(v)
	term = one(float(v))
	total = term
	k = 1
	while abs(term) > eps(typeof(term)) * abs(total)
		k += 1
		term *= 4v / ((2k) * (2k + 1))
		total += term
	end
	return total
end


@doc raw"""
	_comovingVolumeFactorClosedForm(v)

The closed forms of [`Cosmos._comovingVolumeFactor`](@ref), for ``|v| \ge 1``.
"""
@inline _comovingVolumeFactorClosedForm(v::Real) = begin
	y = sqrt(abs(v))
	if v > 0
		return 3 * (sinh(2 * y) - 2 * y) / (4 * y ^ 3)
	else
		return 3 * (2 * y - sin(2 * y)) / (4 * y ^ 3)
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_comovingVolumeElement(cosmo, z, integrator)

Comoving volume element per unit redshift and per unit solid angle at the redshift `z`, for a present-day observer:
```math
	\frac{\text{d} V_C}{\text{d} z \, \text{d} \Omega} = \frac{d_H d_M^2}{E(z)} = \frac{d_H (1 + z)^2 d_A^2}{E(z)} ,
```
with the present-day Hubble distance ``d_H``, the transverse comoving distance ``d_M`` (see [`Cosmos._comovingDistance`](@ref)) and the angular-diameter distance ``d_A``; it equals the function `comoving_volume_element` of Cosmology.jl.
The redshift is converted to at least double precision (see [`Cosmos._doublePrecision`](@ref)), also for ``E(z)``.

# Input
- `cosmo` [`AbstractCosmology`]: the background cosmology
- `z` [`Real`]: the redshift
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Volume`: the volume element per unit redshift and per steradian, in Mpc³
"""
@inline _comovingVolumeElement(cosmo::AbstractCosmology, z::Real, integrator::AbstractIntegralAlgorithm) = begin
	zDouble = _doublePrecision(z)
	return _hubbleDistanceToday(cosmo) * _transverseComovingDistance(cosmo, zDouble, zero(zDouble), integrator) ^ 2 / _scalingFunctionAt(cosmo, zDouble)
end


# ----------------------------------------------------------------------------------------------- #
