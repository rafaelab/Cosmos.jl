# Change log


## Unreleased


## 1.4.1 - 2026-12-09

### Fixed
- The package failed to load (`UndefVarError: cosmologyType not defined`) because of the signature lines added to the docstrings of the generated `convert` and `promote_rule` methods in `src/common.jl`. Those lines now insert the type name while the methods are generated, e.g. `convert(::Type{FlatLCDM{T}}, cosmo::FlatLCDM{U})`.
- `DistanceTransverseComoving` works. The type was defined as `DistanceComovingTransverse` (unexported, and the exported name did not exist), looked up the wrong table, and called the nonexistent `Cosmology.transverse_comoving_dist` (now `Cosmology.comoving_transverse_dist`).
- Constructors of distance and time measures from `ScaleFactor` (e.g. `DistanceComoving(cosmo, ScaleFactor(0.5))`, `TimeLookback(ScaleFactor(0.5), ScaleFactor(1.))`) no longer throw; they give the same result as the corresponding `Redshift` constructors.
- `convert(TimeConformal, t::TimeLookback)` (and the reverse, including `|>`) no longer throws a `MethodError`; `convert(TimeConformal{T}, t::TimeLookback)` works for any `T`.
- Density functions (`computeCriticalDensity`, `computeMatterDensity`, …) no longer throw: they referred to an undefined `G` instead of `NewtonianConstantOfGravitation`.
- `ScaleFactor(0.)` throws a `DomainError`, as its error message already stated (it was accepted and gave z = Inf).

### Removed
- `calculateDensityPhotons` from the exports: it was exported but never defined.


## 1.4.0 - 2026-12-02

### Fixed
- `DistanceAngularDiameter` returned `-d_C` instead of `d_M / (1 + z)`: its wrapper passed the two redshifts to `Cosmology.angular_diameter_dist` in swapped order. It now follows the same (observer, source) order as the comoving and transverse distances, e.g. `DistanceAngularDiameter(CosmologyPlanck(), Redshift(1.))` gives 1685.75 Mpc (was −3371.5 Mpc). The sign conventions of all other measures are unchanged.
- The inverse of the angular-diameter distance is only tabulated up to its maximum (z ≈ 1.6 for Planck-like models), where it is single-valued. It returns the lower of the two possible redshifts; distances above the maximum throw a `DomainError`.
- Observable-to-redshift conversions were inaccurate for 10 < z < 100 (no samples in that range; e.g. a z = 30 round trip returned 44.35). The default redshift grid is now uniform in `log(1 + z)` (−0.9 ≤ z ≤ 10⁴), refined logarithmically around z = 0; round-trip relative errors are ≤ 2 × 10⁻⁵ for 10⁻⁵ ≤ z ≤ 3000.
- The `z` keyword of `CosmologicalModel` (custom redshift samples) is no longer mutated (it was filtered and sorted in place).
- Docstrings: critical-density formula had an extra factor of 3; `E(z)` formula was missing an `=`; `hubbleTime` and `ageOfUniverse` were described as the Hubble distance; density functions were all described as "density of matter".

### Changed
- **Breaking:** distance and time measures (`DistanceComoving`, `DistanceLuminosity`, `TimeLookback`, …) are now immutable and concretely typed, with a second type parameter for the cosmology (`DistanceComoving{T, M}`); values are stored as `Quantity{T}` in Mpc (distances) or yr (times). `DistanceComoving{Float64}` is therefore no longer a concrete type.
- **Breaking:** `CosmologicalModel.wEOSΛ` is now an `NTuple{2, T}` instead of an `SVector{2, T}`.
- **Breaking:** `CosmologicalModel.fromRedshift` and `.toRedshift` are now concrete structs (`ConversionsFromRedshift`, `ConversionsToRedshift`) instead of `NamedTuple`s. Field access (e.g. `.comoving`) is unchanged; `NamedTuple` operations such as `keys` are no longer available.
- `setDefaultCosmology` only accepts a `CosmologicalModel`; the default model is stored in a `Ref{CosmologicalModel}` (was `Ref{Any}`). The default-cosmology functions moved to `src/defaultCosmology.jl`.
- Inputs outside the tabulated range of an inverse conversion throw a `DomainError` with an explanatory message (was a `BoundsError`).
- `show` for `CosmologicalModel` prints a short header (`CosmologicalModel{C, T}`) instead of the full type.
- Minimum Julia version is 1.10; compat is now `julia = "1.10"`, i.e. all 1.x releases from 1.10 on.
- `Printf` compat relaxed to `"1"`.

### Performance
- `Redshift(d)` for a distance or time measure is type-stable and allocation-free (was inferred as `Any`, 368 bytes per call).
- The inverse tables need two integrals per sample (comoving distance, accumulated between consecutive samples, and lookback time) instead of five; transverse, luminosity and angular-diameter distances are derived from the comoving distance. Construction no longer uses `Threads.@threads`; building a model takes ≈ 0.6 ms on a single thread with 2.4× more samples than before.

### Removed
- `StaticArrays` dependency.

### Tests
- Numerical comparisons use two-sided `isapprox` with explicit tolerances (several checks were one-sided and could not fail). The CosmoCalc comparisons now assert the package's sign convention, include ages and comoving volumes, and derive the open-model luminosity references from the quoted angular-diameter distances (two transcribed values were inconsistent).
- New tests: round trips, angular-diameter edge cases, Etherington relation for flat/open/closed/wCDM models, Einstein–de Sitter analytic case, low-redshift limit, out-of-range inputs, element types (`Float32`), type inference and allocations, non-mutation of custom samples, display.
- Known open issues are recorded with `@test_broken` in `test/knownIssues.jl`.

### Infrastructure and documentation
- CI tests Julia 1.10, 1.11, 1.12 and the latest release, using `julia-actions/cache`, `julia-buildpkg` and `julia-runtest`. On Julia 1.10, which does not support `[sources]`, the unregistered Cosmonstants.jl is added by URL before testing.
- `docs/Project.toml` points to the local package through `[sources]`, so `julia --project=docs -e 'using Pkg; Pkg.instantiate()'` is enough to set up the documentation environment (Julia ≥ 1.11).
- Installation instructions (README and `docs/src/installation.md`) describe installing from the repositories, including the extra step on Julia 1.10.
- `.editorconfig`: `indent_style = tab` (was the invalid value `tabs`).
- README: references to `NamedTuple` tables updated.

### Known issues
- `DistanceTransverseComoving` is exported but the type is named `DistanceComovingTransverse`, which itself fails (wrong table key and a call to the nonexistent `Cosmology.transverse_comoving_dist`).
- Constructors of distance and time measures from `ScaleFactor` throw.
- Density functions throw (`G` is undefined); their redshift scaling `Ω_i ρ_c(z)` is also incorrect for z ≠ 0.
- For luminosity distance, light-travel distance and conformal time, the inverse tables interpret the sign differently from the forward conversions, so `Redshift(...)` of these measures (and conversions from them to other measures) return wrong values.
- `comovingElement` has an extra factor `1 / E(z)`.
- The two-redshift luminosity distance `dL(z_A) − dL(z_B)` is not a physical luminosity distance.
- `Tcmb` and `Nν` are stored but do not affect `Ωr`.
- `CosmologyPlanck()` uses `h = 0.69`, `Ωm = 0.29` (not the Planck 2018 values), and `Ωb = 0.023` matches Planck's `Ωb h²` rather than `Ωb`.
