###################################################################################################
#                            dimensionless integrals of the background                            #
###################################################################################################


@doc raw"""
	_χ(model, z, z0, integrator)

Dimensionless line-of-sight comoving distance between an observer at the redshift `z0` and a source at the redshift `z`:
```math
	\chi(z_0, z) = \int_{z_0}^{z} \frac{\text{d} z'}{E(z')} ,
```
the comoving distance in units of the present-day Hubble distance ``d_H = c / H_0`` (see [`Cosmos._mapMeasure`](@ref)), and the conformal time in units of the present-day Hubble time ``t_H = 1 / H_0``.
It is positive for `z > z0` and negative for `z < z0`.

The integration variable is ``u = 1 - a = z / (1 + z)`` for ``z \le 1`` and ``s = \sqrt{a} = 1 / \sqrt{1 + z}`` for ``z \ge 1`` (see [`Cosmos.integrateBetweenRedshifts`](@ref) for the reasons), with ``\text{d} z / E = \text{d} u / (a^2 E) = 2 s \, \text{d} s / (a^2 E)`` and the scaled expansion rate ``a^2 E`` of [`Cosmos.computeScaledExpansionRate`](@ref):
```math
	\chi(z_0, z) = \int_{u(z_0)}^{u(z)} \frac{\text{d} u}{(a^2 E)(1 - u)} \quad (z_0, z \le 1) ,
	\qquad
	\chi(z_0, z) = \int_{s(z)}^{s(z_0)} \frac{2 s \, \text{d} s}{(a^2 E)(s^2)} \quad (z_0, z \ge 1) ,
```
and the sum of the two integrals, split at ``z = 1``, for redshifts on both sides.
For ``z \le 1``, ``a \ge 1/2`` and the integrand over ``u`` is smooth.
Over ``s``, it tends to ``2 / \sqrt{\Omega_\text{m}}`` in the matter era and to ``2 s / \sqrt{\Omega_\text{r}}`` in the radiation era, so that it is smooth up to ``z = \infty`` (``s = 0``) with matter or radiation.
Without either, it diverges at ``s = 0``, as ``2 / (\sqrt{\Omega_k} \, s)`` in the Milne universe and ``2 / (\sqrt{\Omega_\Lambda} \, s^3)`` in the de Sitter universe, so that ``\chi(0, \infty)`` diverges, which the convergence check of [`Cosmos._integrate`](@ref) reports with an `ErrorException`.
The limits are computed from the redshifts in their floating-point type (see [`Cosmos._oneMinusScaleFactor`](@ref) and [`Cosmos._squareRootScaleFactor`](@ref)), and each integral by [`Cosmos._integrate`](@ref), with the relative tolerance ``\varepsilon^{2/3}`` of that type and a convergence check.

The tolerance is the target of the error estimate of the algorithm, not a guaranteed bound (see [`Cosmos._integrate`](@ref)).
With `QuadGKJL()`, the relative errors of ``\chi(0, z)`` measured against 256-bit references (QuadGK.jl in `BigFloat`), at 121 redshifts logarithmically spaced from ``10^{-8}`` to ``10^4``, in flat, open (``\Omega_k = 0.1``) and closed (``\Omega_k = -0.1``) ΛCDM, Einstein-de Sitter, Milne and a flat w₀wₐCDM model (``w_0 = -0.9``, ``w_a = 0.1``), were at most `4.0 × 10⁻¹⁶`.
For observers at ``z_0 > 0``, at 77 pairs of redshifts up to ``10^4`` (every seventh pair of consecutive redshift samples of the tables of [`CosmologicalModel`](@ref), and seven wider pairs), in the flat and open ΛCDM, Milne and w₀wₐCDM models, they were at most `1.6 × 10⁻¹⁵` for redshifts up to 1, and `2.4 × 10⁻¹⁴` for close redshifts above ``z = 1``, where the width of the interval is limited by the rounding of its limits (see [`Cosmos.integrateBetweenRedshifts`](@ref)).
These are observations, not guaranteed bounds.

# Input
- `model` [`CosmologicalModel` or `NamedTuple`]: the cosmological model, or the named tuple of the parameters of its expansion rate while it is built (see [`Cosmos.computeScaledExpansionRate`](@ref))
- `z` [`Real`]: the redshift of the source
- `z0` [`Real`]: the redshift of the observer
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Real`: ``\chi(z_0, z)``, in the promoted type of the limits and of the integrand

# Exceptions
- `DomainError` (from `sqrt`) if ``E^2 < 0`` at a node between the redshifts, where no expanding universe reaches the scale factor
- `DomainError` from QuadGK.jl if the integrand is not finite at a node, e.g. where ``E = 0``
- `ErrorException` if an integral does not converge, e.g. if it diverges, as ``\chi(0, \infty)`` without matter and radiation (see [`Cosmos._integrate`](@ref))
"""
function _χ(model, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm)
	return integrateBetweenRedshifts((u, m) -> 1 / computeScaledExpansionRate(m, 1 - u), (s, m) -> 2s / computeScaledExpansionRate(m, s ^ 2), model, z, z0, integrator)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_τ(model, z, z0, integrator)

Dimensionless lookback time between an observer at the redshift `z0` and a source at the redshift `z`, the time light takes from the source to the observer:
```math
	\tau(z_0, z) = \int_{z_0}^{z} \frac{\text{d} z'}{(1 + z') E(z')} ,
```
the lookback time in units of the present-day Hubble time ``t_H = 1 / H_0`` (see [`Cosmos._mapMeasure`](@ref)), and the light-travel distance in units of the present-day Hubble distance ``d_H = c / H_0``.
It is positive for `z > z0` and negative for `z < z0`.

The integration variables, the limits, the precision and the convergence check are those of [`Cosmos._χ`](@ref), and the integrands are those of ``\chi`` times ``a = 1 - u = s^2 = 1 / (1 + z)``:
```math
	\tau(z_0, z) = \int_{u(z_0)}^{u(z)} \frac{(1 - u) \, \text{d} u}{(a^2 E)(1 - u)} \quad (z_0, z \le 1) ,
	\qquad
	\tau(z_0, z) = \int_{s(z)}^{s(z_0)} \frac{2 s^3 \, \text{d} s}{(a^2 E)(s^2)} \quad (z_0, z \ge 1) .
```
Over ``s``, the integrand tends to ``2 s^2 / \sqrt{\Omega_\text{m}}`` in the matter era, ``2 s^3 / \sqrt{\Omega_\text{r}}`` in the radiation era and ``2 s / \sqrt{\Omega_k}`` in the Milne universe, so that ``\tau(0, \infty)`` is finite with matter, radiation or curvature; with dark energy alone (de Sitter), it tends to ``2 / (\sqrt{\Omega_\Lambda} \, s)`` and ``\tau(0, \infty)`` diverges logarithmically.

With `QuadGKJL()`, the relative errors of ``\tau(0, z)`` measured against 256-bit references, at the redshifts and in the models listed in [`Cosmos._χ`](@ref), were at most `3.4 × 10⁻¹⁶` for ``z \le 10`` and `1.0 × 10⁻¹⁴` above (closed ΛCDM, ``z \approx 2000``); for the observers at ``z_0 > 0`` listed there, at most `1.6 × 10⁻¹⁵` for redshifts up to 1 and `2.5 × 10⁻¹⁴` for close redshifts above ``z = 1``.
These are observations, not guaranteed bounds.

# Input
- `model` [`CosmologicalModel` or `NamedTuple`]: the cosmological model, or the named tuple of the parameters of its expansion rate while it is built (see [`Cosmos.computeScaledExpansionRate`](@ref))
- `z` [`Real`]: the redshift of the source
- `z0` [`Real`]: the redshift of the observer
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Real`: ``\tau(z_0, z)``, in the promoted type of the limits and of the integrand

# Exceptions
- `DomainError` (from `sqrt`) if ``E^2 < 0`` at a node between the redshifts, where no expanding universe reaches the scale factor
- `DomainError` from QuadGK.jl if the integrand is not finite at a node, e.g. where ``E = 0``
- `ErrorException` if an integral does not converge, e.g. if it diverges, as ``\tau(0, \infty)`` with dark energy alone (see [`Cosmos._integrate`](@ref))
"""
function _τ(model, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm)
	return integrateBetweenRedshifts((u, m) -> (1 - u) / computeScaledExpansionRate(m, 1 - u), (s, m) -> 2 * s ^ 3 / computeScaledExpansionRate(m, s ^ 2), model, z, z0, integrator)
end


@doc raw"""
	integrateBetweenRedshifts(integrandU, integrandS, model, z, z0, integrator)

Integral over the redshift from `z0` to `z`, computed over ``u = 1 - a = z / (1 + z)`` for ``z \le 1`` and over ``s = \sqrt{a} = 1 / \sqrt{1 + z}`` for ``z \ge 1``, with the integrands `integrandU(u, model)` and `integrandS(s, model)` of the same integral in these variables, by [`Cosmos._integrate`](@ref).
It serves [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref).
If both redshifts lie on the same side of ``z = 1``, it is a single integral between them, never a difference of two integrals; otherwise, it is the sum of the integrals from ``u(z_0)`` to ``u = 1/2`` and from ``s = \sqrt{1/2}`` to ``s(z)`` (or the reverse), which have the same sign, so that the sum does not cancel.

Each variable is accurate where the other is not.
The limits ``u = z / (1 + z)`` are computed without cancellation (see [`Cosmos._oneMinusScaleFactor`](@ref)): for `z0 = 0`, ``u(z_0) = 0`` exactly and the width of the interval has the relative accuracy of ``u(z)``, also at small redshifts, whereas the width ``a_0 - a`` of two rounded scale factors close to 1 has an absolute error of about ``\varepsilon``, i.e. a relative error of about ``\varepsilon / z`` (`7.2 × 10⁻⁹` was measured for the comoving distance at ``z = 10^{-8}`` in `Float64` with the scale factor as the integration variable).
But ``a = 1 - u`` has an absolute error of up to about ``\varepsilon / 4``, i.e. a relative error of about ``\varepsilon / (4 a)``, which grows at high redshifts, where the integrand of a model without radiation is moreover singular at ``u = 1``.
The variable ``s``, conversely, has the relative accuracy of ``a`` at every redshift, ``s = 0`` exactly at ``z = \infty``, and the integrands over ``s`` are smooth in the matter and radiation eras, but its limits close to ``s = 1`` would have the cancellation of the scale factors at small redshifts.
The split point ``z = 1`` is ``u = 1/2`` exactly and ``s = \sqrt{1/2}`` correctly rounded; on the interval of ``u``, ``a = 1 - u \ge 1/2`` (``z \le 1``) is rounded to at most ``\varepsilon / 4`` for ``a \le 1``, a relative error of at most ``\varepsilon / 2``, as for ``a > 1``.
For close redshifts above ``z = 1``, the width of the interval of ``s`` has the relative error of two rounded values of ``s``, of order ``\varepsilon (1 + z) / |z - z_0|``, as with the scale factors.
For negative redshifts, ``u < 0`` and ``a = 1 - u > 1``, and the interval of ``u`` grows as ``1 / (1 + z_0)`` when ``z_0 \to -1``: the relative errors measured for ``\chi(z_0, 1/2)`` in flat ΛCDM grew from `8.8 × 10⁻¹⁶` at ``z_0 = -0.9`` to `5.3 × 10⁻¹⁴` at ``z_0 = -0.999`` and `1.0 × 10⁻¹²` at ``z_0 = -0.9999``, and the integral did not converge at ``z_0 = -1 + 10^{-8}``.

# Input
- `integrandU`, `integrandS` [`Function`]: the integrands `f(u, model)` and `g(s, model)`
- `model` [`CosmologicalModel` or `NamedTuple`]: the cosmological model, or the named tuple of the parameters of its expansion rate while it is built (see [`Cosmos.computeScaledExpansionRate`](@ref))
- `z` [`Real`]: the upper limit, the redshift of the source
- `z0` [`Real`]: the lower limit, the redshift of the observer
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Real`: the integral, in the promoted type of the limits and of the integrands

# Exceptions
- the exceptions of [`Cosmos._integrate`](@ref) and of the integrands
"""
function integrateBetweenRedshifts(integrandU::IU, integrandS::IS, model, z::Real, z0::Real, integrator::AbstractIntegralAlgorithm) where {IU, IS}
	z ≤ 1 && z0 ≤ 1 && return _integrate(integrandU, model, _oneMinusScaleFactor(z0), _oneMinusScaleFactor(z), integrator)
	z ≥ 1 && z0 ≥ 1 && return _integrate(integrandS, model, _squareRootScaleFactor(z), _squareRootScaleFactor(z0), integrator)
	return _integrate(integrandU, model, _oneMinusScaleFactor(min(z0, 1)), _oneMinusScaleFactor(min(z, 1)), integrator) + _integrate(integrandS, model, _squareRootScaleFactor(max(z, 1)), _squareRootScaleFactor(max(z0, 1)), integrator)
end


@doc raw"""
	_oneMinusScaleFactor(z)

The integration variable ``u = 1 - a = z / (1 + z)`` of [`Cosmos.integrateBetweenRedshifts`](@ref) at the redshift `z`, computed as `inv(1 + inv(z))`.
It is exactly 0 at ``z = 0`` (where `inv(z)` is `Inf`), exactly 1/2 at ``z = 1`` and exactly 1 at ``z = \infty``, and it is negative for ``-1 < z < 0`` (``a > 1``).
Each of its three operations is rounded once, so that, to first order in the unit roundoff ``\varepsilon / 2``, its relative error is at most ``(2 + 1 / |1 + z|) \, \varepsilon / 2``: at most ``3 \varepsilon / 2`` for ``z \ge 0``, while for ``-1 < z < 0`` the rounding of `inv(z)` is amplified by ``1 / (1 + z)``, the condition number of ``z / (1 + z)`` itself.
The expression ``1 - 1 / (1 + z)`` would instead have an absolute error of about ``\varepsilon``, i.e. a relative error of about ``\varepsilon / z`` at small redshifts.
"""
@inline _oneMinusScaleFactor(z::Real) = begin
	# z / (1 + z) without the cancellation of 1 - 1 / (1 + z) at small z, and exact at z = 0 and z = Inf
	return inv(1 + inv(z))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	_α(model, z, integrator)

Dimensionless age of the Universe at the redshift `z`, the time elapsed since the Big Bang, ``a = 0``:
```math
	\alpha(z) = \int_0^{a(z)} \frac{\text{d} a}{a E(a)} = \int_0^{s(z)} \frac{2 s^3 \, \text{d} s}{(a^2 E)(s^2)} ,
```
with ``a(z) = 1 / (1 + z)`` and ``s(z) = \sqrt{a(z)}``, the age in units of the present-day Hubble time ``t_H = 1 / H_0`` (see [`Cosmos._ageAt`](@ref)).

The integration variable is ``s = \sqrt{a}``, as for the high redshifts of [`Cosmos._τ`](@ref), whose integrand it shares, with ``\text{d} a / (a E) = a \, \text{d} a / (a^2 E) = 2 s^3 \, \text{d} s / (a^2 E)`` and the scaled expansion rate ``a^2 E`` of [`Cosmos.computeScaledExpansionRate`](@ref).
In the matter era, ``a^2 E \approx \sqrt{\Omega_\text{m} a}``, so that the integrand over ``a``, ``a / (a^2 E) \approx \sqrt{a / \Omega_\text{m}}``, has an unbounded derivative at ``a = 0``, which slows the convergence of a Gauss-Kronrod rule; over ``s`` it becomes the polynomial ``2 s^2 / \sqrt{\Omega_\text{m}}``, and ``2 s^3 / \sqrt{\Omega_\text{r}}`` with radiation.
The limits are the end points themselves, ``s = 0`` and ``s(z)`` (see [`Cosmos._squareRootScaleFactor`](@ref)), with ``s = 0`` and ``\alpha = 0`` at ``z = \infty``.
The integral is computed by [`Cosmos._integrate`](@ref), with the relative tolerance ``\varepsilon^{2/3}`` of the floating-point type of the limit ``s(z)`` and a convergence check.
It is finite if ``a^2 E`` vanishes slowly enough as ``a \to 0``, e.g. with matter, radiation or curvature; with dark energy alone (de Sitter), ``a^2 E = \sqrt{\Omega_\Lambda} \, a^2`` and the integral diverges logarithmically at ``s = 0``, which the convergence check reports with an `ErrorException`.

With `QuadGKJL()`, the relative errors of ``\alpha(z)`` measured against 256-bit references, at ``z = 0`` and at the redshifts and in the models listed in [`Cosmos._χ`](@ref), were at most `6.3 × 10⁻¹⁵`; for Einstein-de Sitter, whose integrand over ``s`` is a polynomial, at most `4.9 × 10⁻¹⁶` (`6.2 × 10⁻¹⁰` with the scale factor as the integration variable).
These are observations, not guaranteed bounds.

# Input
- `model` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`]: the redshift
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Real`: ``\alpha(z)``, in the promoted type of the limits and of the integrand

# Exceptions
- `DomainError` (from `sqrt`) if ``E^2 < 0`` at a node of ``(0, a(z))``, where no expanding universe reaches the scale factor
- `ErrorException` if the integral does not converge, e.g. if it diverges (see [`Cosmos._integrate`](@ref))
"""
function _α(model::CosmologicalModel, z::Real, integrator::AbstractIntegralAlgorithm)
	sMax = _squareRootScaleFactor(z)
	return _integrate((s, m) -> 2 * s ^ 3 / computeScaledExpansionRate(m, s ^ 2), model, zero(sMax), sMax, integrator)
end


@doc raw"""
	_squareRootScaleFactor(z)

The integration variable ``s = \sqrt{a} = 1 / \sqrt{1 + z}`` of [`Cosmos.integrateBetweenRedshifts`](@ref) and [`Cosmos._α`](@ref) at the redshift `z`, computed as `sqrt(inv(1 + z))`.
It is exactly 1 at ``z = 0`` and 0 at ``z = \infty``, and correctly rounded at ``z = 1`` (``\sqrt{1/2}``).
To first order in the unit roundoff ``\varepsilon / 2``, the rounding of ``1 + z`` and of its inverse, halved by the square root, and that of the square root give a relative error of at most ``\varepsilon`` for every ``z > -1``.
"""
@inline _squareRootScaleFactor(z::Real) = sqrt(inv(1 + z))


@doc raw"""
	_integrate(integrand, model, x₁, x₂, integrator)

Integral
```math
	\int_{x_1}^{x_2} f(x) \, \text{d} x
```
of the integrand `f(x) = integrand(x, model)`, computed by `solve` of Integrals.jl with the algorithm `integrator` (e.g. `QuadGKJL()`, the adaptive Gauss-Kronrod rule of QuadGK.jl), and checked for convergence.
It serves [`Cosmos.integrateBetweenRedshifts`](@ref) and [`Cosmos._α`](@ref).
The limits are converted to their promoted floating-point type `F`; the integral is negative for ``x_1 > x_2``.
The problem is out of place, with an `IntegralFunction{false}` and the model as its parameter, which keeps the result inferred and avoids the cost of the generic constructor of `IntegralProblem`.

The relative tolerance is ``\varepsilon^{2/3}`` of `F`, the floating-point type of the limits, about `3.7 × 10⁻¹¹` for `Float64` and `2.4 × 10⁻⁵` for `Float32`, without absolute tolerance.
It is the target of the error estimate of the algorithm, not a guaranteed bound: QuadGK.jl stops subdividing when the sum of the estimates of its segments, each the difference between the results of the Kronrod rule and of the embedded Gauss rule, falls below it.
On the smooth integrands of the callers, the errors measured are usually far below the tolerance, but the estimate can also fall below the error while a feature of the integrand, such as the equality of matter and radiation in the integrand of the age, is not yet resolved.
With the default ``\sqrt{\varepsilon}`` of QuadGK.jl (about `1.5 × 10⁻⁸`), relative errors up to `4.6 × 10⁻⁸` were measured for the age (flat ΛCDM, ``z = 0.16``), above the tolerance itself and hence above the estimate, `1.5 × 10⁻¹⁰` for the lookback time (``z = 10^4``) and `2.9 × 10⁻¹⁴` for the comoving distance (``z = 40``), in the models and at the redshifts listed in [`Cosmos._χ`](@ref), with the same integration variables; with ``\varepsilon^{2/3}``, the errors are listed in [`Cosmos._α`](@ref), [`Cosmos._χ`](@ref) and [`Cosmos._τ`](@ref).
With the default `QuadGKJL()` in flat ΛCDM, the tighter tolerance costs no evaluation of the integrand for ``\chi`` and ``\tau`` at ``z \le 1`` (a single segment of 15 nodes for both tolerances) and for the tables of [`CosmologicalModel`](@ref) (one segment per pair of consecutive samples), up to 2.5 times as many evaluations at higher redshifts (150 instead of 60 for ``\tau`` at ``z = 10^4``), and up to 1.9 times as many for the age (195 instead of 105 at ``z \le 0.5``).

Integrals.jl 5.6.1 reports the return code `Success` for every integral of QuadGK.jl, converged or not, so the return code is not checked.
Instead, when the solution carries an error estimate (`solution.resid` is a number other than `NaN`), the estimate must be finite and satisfy `resid ≤ reltol * abs(value)`; otherwise an `ErrorException` is thrown.
When the algorithm gives no estimate (`nothing`, e.g. a fixed quadrature rule, or `NaN`), the check is skipped.
With `abstol = 0`, the check is QuadGK.jl's own stopping criterion, so that an integral on which QuadGK.jl converged passes (up to the rounding of its final re-summation of the segments, which could only matter for an estimate within a few ulps of the tolerance), and one on which it stopped before converging fails.
QuadGK.jl stops before converging when the segment with the largest error estimate can no longer be bisected in floating-point arithmetic (Integrals.jl passes no limit on the number of evaluations), e.g. for an integral that diverges at an end point, such as the age of a universe without a Big Bang (see [`Cosmos._α`](@ref)).
Since Integrals.jl maps the interval affinely onto ``[-1, 1]``, a segment next to an end point can no longer be bisected once it is narrower than about ``30 \varepsilon`` times the width of the interval (for the default `QuadGKJL()`, whose outermost node lies at 0.0085 half-widths from the end of a segment), so that such a divergence is detected after about 50 bisections.

# Input
- `integrand` [`Function`]: the integrand `f(x, model)`
- `model` [`CosmologicalModel` or `NamedTuple`]: the cosmological model, or the named tuple of the parameters of its expansion rate while it is built (see [`Cosmos.computeScaledExpansionRate`](@ref)), the parameter of the integrand
- `x₁`, `x₂` [`Real`]: the limits of the integral
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Real`: the integral, in the promoted type of the limits and of the integrand

# Exceptions
- `ErrorException` if the error estimate is not finite or exceeds `reltol * abs(value)`, i.e. if the integral did not converge; the message gives the limits, the value and the estimate
- `DomainError` from QuadGK.jl if the integrand is not finite at a node, and from the integrand itself (e.g. `sqrt` of a negative ``E^2``)
"""
function _integrate(integrand::I, model, x₁::Real, x₂::Real, integrator::AbstractIntegralAlgorithm) where {I}
	F = float(promote_type(typeof(x₁), typeof(x₂)))
	reltol = cbrt(eps(F)) ^ 2
	problem = IntegralProblem{false}(IntegralFunction{false}(integrand, nothing), (F(x₁), F(x₂)), model)
	solution = solve(problem, integrator; reltol = reltol, abstol = zero(F))
	value = solution.u
	resid = solution.resid
	isnothing(resid) || isnan(resid) || (isfinite(resid) && resid ≤ reltol * abs(value)) || throw(ErrorException("The integral from $(x₁) to $(x₂) (in the integration variable) did not converge: its value is $(value), with the error estimate $(resid), above the relative tolerance $(reltol) of the algorithm $(integrator) of Integrals.jl. The integral may diverge, e.g. the age of a universe without a Big Bang, such as de Sitter."))
	return value
end


###################################################################################################
#                               measures of the background cosmology                              #
###################################################################################################


@doc raw"""
	_ageAt(cosmo, z, integrator)

Age of the Universe at the redshift `z`, the time elapsed since ``a = 0``:
```math
	t(z) = t_H \alpha(z) = t_H \int_0^{a} \frac{\text{d} a'}{a' E(a')} ,
```
with ``a = 1 / (1 + z)`` and the present-day Hubble time ``t_H = 1 / H_0``; the function `age` of Cosmology.jl.
It is a thin wrapper of [`Cosmos._α`](@ref), which integrates over ``s = \sqrt{a}``, with a convergence check (see there for the integration variable and the accuracy).
The age is finite with matter, radiation or curvature; with dark energy alone (de Sitter), the integral diverges and an `ErrorException` is thrown.

# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`]: the redshift
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Time`: the age, in Gyr

# Exceptions
- `DomainError` (from `sqrt`) if ``E^2 < 0`` on ``(0, a]``
- `ErrorException` if the integral does not converge, e.g. if it diverges (see [`Cosmos._integrate`](@ref))
"""
function _ageAt(cosmo::CosmologicalModel, z::Real, integrator::AbstractIntegralAlgorithm)
	return _hubbleTimeToday(cosmo) * _α(cosmo, z, integrator)
end


###################################################################################################
#                                         comoving volume                                         #
###################################################################################################


@doc raw"""
	_comovingVolume(cosmo, z, integrator)

Full-sky comoving volume within the redshift `z`, for a present-day observer:
```math
	V_C = \frac{4 \pi}{3} d_H^3 \chi^3 \, W(\Omega_k \chi^2) ,
```
with the present-day Hubble distance ``d_H``, the dimensionless comoving distance ``\chi = \chi(0, z)`` (see [`Cosmos._χ`](@ref)), so that ``d_H \chi`` is the comoving distance, and the factor ``W`` of the curvature (see [`Cosmos._comovingVolumeFactor`](@ref)).
Written in terms of ``\chi`` instead of the transverse comoving distance, it is valid beyond the equator of a closed universe, unlike the expression with ``\arcsin`` of Cosmology.jl, and the series of ``W`` avoids the cancellation of that expression at small redshifts.
The relative error is then about 3 times that of ``\chi`` (see [`Cosmos._χ`](@ref)).

# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`]: the redshift
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Volume`: the volume, in Mpc³

# Exceptions
- `DomainError` (from `sqrt`) if ``E^2 < 0`` between 0 and `z`
- `ErrorException` if the integral does not converge (see [`Cosmos._integrate`](@ref))
"""
function _comovingVolume(cosmo::CosmologicalModel, z::Real, integrator::AbstractIntegralAlgorithm)
	χ = _χ(cosmo, z, zero(z), integrator)
	return 4 * (π * χ ^ 3) / 3 * _comovingVolumeFactor(cosmo.Ωk * χ ^ 2) * _hubbleDistanceToday(cosmo) ^ 3
end


@doc raw"""
	_comovingVolumeFactor(v)

Ratio ``W(v)`` of the comoving volume of a curved universe to that of a flat one with the same comoving distance ``\chi = d_C / d_H``, as a function of ``v = \Omega_k \chi^2``.
The full-sky comoving volume within the comoving distance ``d_C`` is
```math
	V_C = 4 \pi d_H^3 \int_0^\chi S_k^2(\chi') \, \text{d} \chi'
		= \frac{4 \pi}{3} d_C^3 \, W(\Omega_k \chi^2) ,
```
with ``S_k(\chi) = \chi \, S(\Omega_k \chi^2)`` the transverse comoving distance in units of ``d_H`` (see [`Cosmos._transverseFactor`](@ref)), and, with ``y = \sqrt{|v|}``,
```math
	W(v) =
		\begin{cases}
			\dfrac{3 [\sinh(2 y) - 2 y]}{4 y^3} & v > 0 \\
			1 & v = 0 \\
			\dfrac{3 [2 y - \sin(2 y)]}{4 y^3} & v < 0
		\end{cases}
		= \sum_{k = 1}^\infty \frac{3 \cdot 2^{2 k - 1} v^{k - 1}}{(2 k + 1)!} = 1 + \frac{v}{5} + \frac{2 v^2}{105} + \dots
```
It is the Stumpff function ``6 c_3(-4 v)``, with ``c_n(x) = \sum_{k = 0}^\infty (-x)^k / (2 k + n)!``, of the same family as the ratios ``d_M / d_C = c_1(-v)`` and ``\text{d} d_M / \text{d} d_C = c_0(-v)`` (see [`Cosmos._transverseFactor`](@ref) and `Cosmos._transverseDerivative`).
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
	\frac{\text{d} V_C}{\text{d} z \, \text{d} \Omega} = \frac{d_H d_M^2}{E(z)} = \frac{d_H^3 \, [\chi \, S(\Omega_k \chi^2)]^2}{E(z)} ,
```
with the present-day Hubble distance ``d_H``, the transverse comoving distance ``d_M = d_H \chi \, S(\Omega_k \chi^2)`` (see [`Cosmos._mapMeasure`](@ref)), the dimensionless comoving distance ``\chi = \chi(0, z)`` (see [`Cosmos._χ`](@ref)) and the ratio ``S`` of the curvature (see [`Cosmos._transverseFactor`](@ref)); it equals the function `comoving_volume_element` of Cosmology.jl.

# Input
- `cosmo` [`CosmologicalModel`]: the cosmological model
- `z` [`Real`]: the redshift
- `integrator` [`SciMLBase.AbstractIntegralAlgorithm`]: the algorithm of Integrals.jl

# Output
- `Volume`: the volume element per unit redshift and per steradian, in Mpc³

# Exceptions
- `DomainError` (from `sqrt`) if ``E^2 < 0`` between 0 and `z`
- `ErrorException` if the integral does not converge (see [`Cosmos._integrate`](@ref))
"""
function _comovingVolumeElement(cosmo::CosmologicalModel, z::Real, integrator::AbstractIntegralAlgorithm)
	χ = _χ(cosmo, z, zero(z), integrator)
	return _hubbleDistanceToday(cosmo) ^ 3 * (χ * _transverseFactor(cosmo.Ωk * χ ^ 2)) ^ 2 / _scalingFunctionAt(cosmo, z)
end


# ----------------------------------------------------------------------------------------------- #
