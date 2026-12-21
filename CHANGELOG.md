# Change log


##  2.0.0 - 2026-12-22

### Changed
- **Breaking:** `CosmologicalModel` stores only `cosmology`, `Ωb`, `Tcmb`, `Nν` and `toRedshift`, in this order, and has three type parameters, `CosmologicalModel{T, C, I}` (was `{C, T, FF, TF}`): the element type, the type of the Cosmology.jl object and the type of the inverse interpolations. The `fromRedshift` field is removed, together with the internal types `RedshiftConversion` and `ConversionsFromRedshift` and the function `conversionsFromRedshift`: distance and time measures compute their forward conversions directly from `cosmology`. Apart from the changes of convention and API listed below, all forward and inverse values are unchanged (compared bit by bit with 1.4.1).
- **Breaking:** `wEOSΛ` is a property read from `cosmology`, like `h`, `Ωm`, `ΩΛ`, `Ωr` and `Ωk`, instead of a field; `model.wEOSΛ` returns the same value as before.
- **Breaking:** the element type `T` of a `CosmologicalModel` always equals that of its `Cosmology.jl` object. `CosmologicalModel(h, Ωm[, Ωk[, Ωr]])` uses the floating-point type of the promoted parameters and converts the cosmology to it (was `typeof(h)`, while the cosmology was always `Float64`): `CosmologicalModel(0.7f0, 0.3f0)` is a `CosmologicalModel{Float32, FlatLCDM{Float32}, …}` (was `CosmologicalModel{FlatLCDM{Float64}, Float32, …}`), and `CosmologicalModel(0.7f0, 0.3)` is `Float64` (was `Float32`). `CosmologicalModel{T, C}(cosmo)` throws an `ArgumentError` if `T` differs from the element type of `cosmo` (it built an inconsistent model) or if `T` is abstract, so `CosmologyPlanck(; T = Real)` and `CosmologicalModel{Real}(model)` throw (in 1.4.1, `CosmologyPlanck(; T = Real)` and `convert(Real, model)` built a model whose distance and time measures from redshifts threw a `MethodError`). `CosmologicalModel{T, C}(cosmo)` with an abstract `C` returns a `CosmologicalModel{T, typeof(cosmo)}` (in 1.4.1, `CosmologicalModel{C, T}(cosmo)` returned a `CosmologicalModel{C, T}`, whose `Ωk` was zero for open and closed cosmologies). `CosmologicalModel{T}(cosmo)` converts a Cosmology.jl object to the element type `T`.
- **Breaking:** distance and time measures from two redshifts or scale factors, `DistanceX(cosmo, z, z0)` and `TimeX(cosmo, z, z0)`, take the source first and the observer second, for all measures. They are positive for `z > z0`, negative for `z < z0`, and zero for `z = z0`. `DistanceX(cosmo, z)` is `DistanceX(cosmo, z, Redshift(0))`, so every measure from a single redshift is positive. Compared with 1.4.1: the luminosity distance, the light-travel distance and the conformal time from a single redshift change sign (they were negative; the magnitudes are unchanged, up to rounding for the conformal time); the comoving, transverse comoving and angular-diameter distances and the conformal time from two redshifts swap their arguments (the new `M(cosmo, z, z0)` equals the old `M(cosmo, z0, z)`); the light-travel distance and the lookback time from two redshifts are unchanged.
- **Breaking:** the luminosity distance for an observer at `z0 ≠ 0` is `(1 + z) d_M / (1 + z0)²`, with `d_M` the transverse comoving distance between `z0` and `z`, i.e. `(1 + z_rel)² d_A` with `1 + z_rel = (1 + z) / (1 + z0)` (was the difference `d_L(z) − d_L(z0)` of the luminosity distances from a present-day observer, which is not a luminosity distance). Values for `z0 = 0` are unchanged.
- **Breaking:** a plain number given to a measure is an S.I. value: `DistanceComoving(cosmo, 600.)` is 600 m (was 600 Mpc) and `TimeLookback(cosmo, 1e9)` is 10⁹ s (was 10⁹ yr). Such a measure stores a plain number (in metres or seconds) instead of a `Quantity`, and so does a measure built with the unit system `Cosmos.ɄnitSys` (see Added). The measures therefore have a third type parameter, `DistanceComoving{T, M, V}`, with `V` either `T` or the `Quantity{T}` in Mpc (distances) or yr (times). Conversions keep the unit system of the measure. `DistanceX{T}(cosmology, d)` accepts a number too (was only a `Length`).
- **Breaking:** `convert(T, x)` with `T <: Real` is removed for `CosmologicalModel`, the distance and time measures, `Redshift` and `ScaleFactor`: it did not return a `T` (e.g. `convert(Float32, model)` returned a `CosmologicalModel` with element type `Float32`). Use `CosmologicalModel{T}(model)`, `DistanceComoving{T}(d)`, `Redshift{T}(z)`, `ScaleFactor{T}(a)`, or `convert` to the parametric type (`convert(DistanceComoving{T}, d)`).
- **Breaking:** Cosmos.jl no longer defines methods of `Base.eltype`, `Base.convert` and `Base.promote_rule` for the types of Cosmology.jl (`FlatLCDM`, `OpenLCDM`, …), which it does not own (type piracy): `eltype(cosmo)`, `convert(FlatLCDM{Float32}, cosmo)` and `promote` of Cosmology.jl objects behave as without Cosmos.jl. The package uses the internal functions `_elementType` and `_convertCosmology` instead.
- **Breaking:** Julia 1.11 or newer is required (was 1.10), and Cosmonstants.jl 1.5 (was 1.2 or 1.3). New dependency: UnitToggler.jl 0.2 (not registered; fetched through `[sources]`, like Cosmonstants.jl).

### Added
- Unit systems, from UnitToggler.jl: the constructors of all measures, the background functions (`hubbleParameter`, `hubbleConstant`, `hubbleDistance`, `hubbleTime`, `ageOfUniverse`, `comovingVolume`, `comovingVolumeElement`, `comovingElement`) and the density functions (`computeCriticalDensity`, …) accept a unit system as first argument. With `Cosmos.ɄnitSys` they return plain numbers in S.I. units (e.g. `DistanceComoving(Cosmos.ɄnitSys, cosmo, Redshift(1.))` stores about 1.04 × 10²⁶ m); without a unit system, or with `Cosmos.UnitSys`, they return the same `Unitful` quantities as before, in customary units (Mpc, yr, Gyr, km s⁻¹ Mpc⁻¹, Gpc³). `ɄnitSys` and `UnitSys` are public, and `getUnitSystem(d)` gives the unit system of a measure.
- The `Tcmb` keyword of `CosmologicalModel` accepts a temperature quantity (e.g. `2.7255u"K"`); a number is in kelvin.
- `CosmologicalModel{T}(model)` and `DistanceX{T}(d)` change the element type of a model or a measure (the measure's model is converted too); `Redshift{T}(z)` and `ScaleFactor{T}(a)` accept a `Redshift` or a `ScaleFactor`.
- `ConversionsToRedshift` stores the redshift samples of its tables (`redshiftSamples`).

### Fixed
- `CosmologicalModel(h, Ωm, …)` with integer parameters, e.g. `CosmologicalModel(1, 1)`, works (threw an `InexactError`).
- `Redshift(d)`, and conversions to other measures, for the luminosity distance, the light-travel distance and the conformal time from a redshift: the luminosity distance threw a `DomainError`, and the others returned wrong redshifts (e.g. −0.40 and −0.70 instead of 1 for `z = 1` with `CosmologyPlanck()`), because the forward values were negative while the inverse tables are built from positive values. This was a known issue of 1.4.0 and 1.4.1.
- `promote` of two models, or of two measures of the same type and unit system, with different element types (e.g. `Float32` and `Float64`) gives the wider type (threw an `ErrorException`). Models and measures with different types of cosmology, or measures in different unit systems, do not promote.
- Changing the element type of a model keeps its custom redshift samples (they were replaced by the default ones), and returns the model itself if the element type is unchanged (it was rebuilt).

### Performance
- The luminosity distance, the light-travel distance and the lookback time from a single redshift compute one integral instead of two, which makes them about 1.6 to 1.8 times faster (e.g. 320 ns down to 178 ns for the luminosity distance, measured with BenchmarkTools on one machine). The other conversions take the same time.

### Code organisation
- `src/helper.jl` is split into `src/interpolation.jl` (`UnitInterpolation`) and `src/redshiftConversions.jl` (forward conversions and inverse tables); `src/cosmology.jl` is renamed `src/background.jl`; the helpers for the types of Cosmology.jl are gathered in `src/cosmologyExtensions.jl`.
- The forward conversions (`_redshiftToComovingDistance`, …) take the unit system as first argument and the redshifts in the order (source, observer); the unit conversions at the boundary with Cosmology.jl are done by `_toUnitSystem` (forward conversions), `_toStorage` (stored values of the measures) and `_toPreferredUnits` (densities).
- The distance and time measures are generated by one `@eval` loop over a table of measure families (`_measureFamilies`), instead of two macros and four loops. The `Redshift` and `ScaleFactor` methods of the background functions (`hubbleParameter`, `ageOfUniverse`, …) are generated by one loop instead of being written out.
- Each name is exported from the file that defines it (some were exported twice); unused imports and commented-out code are removed. The unused Unitful names `LengthUnits`, `TemperatureUnits` and `TimeUnits` are no longer imported, so `Cosmos.LengthUnits` and the like are undefined (use `Unitful.LengthUnits`).

### Documentation
- The constructors and conversions shared by all measures are documented once, in `AbstractDistanceMeasure` and `AbstractTimeMeasure`, instead of in a docstring per generated `convert` method (147 docstrings down to 74). Each internal forward-conversion helper (`_redshiftToComovingDistance`, …) has its own docstring. The API page is split into sections by topic, and the internals have their own page (`internals.md`).
- README, `docs/src/installation.md` and `docs/src/index.md`: Julia 1.11, the unit systems, and the convention (source, observer) for measures from two redshifts. The README no longer states that measures from redshifts reuse cached tables: only the conversions to redshifts use the tables. The API page has a section on unit systems, and the internal helpers of `src/cosmologyExtensions.jl` and `src/densities.jl` moved to the internals page.
- The docstrings of `AbstractDistanceMeasure` and `AbstractTimeMeasure` describe the unit systems, the convention (source, observer) and the rules of conversion and promotion; those of `Redshift` and `ScaleFactor` list their constructors. `examples/custom-cosmology.jl` no longer labels the mass densities (in kg m⁻³) as "1/m^3".
- Docstrings: `isCold` and `isWarm` test whether the type of the cosmology is ΛCDM or wCDM (dark energy as a cosmological constant or with the CPL equation of state), not the nature of dark matter; the transverse comoving distance of closed cosmologies uses `sin` (the docstring of `DistanceTransverseComoving` gave `sinh` for every curved cosmology; the code was right); the formulas in the docstrings of the measure types are code blocks, so their subscripts are no longer rendered as emphasis; the example of `CosmologicalModel` stated that `CosmologicalModel(h, Ωm)` assumes `Ωr = 0`, while Cosmology.jl computes `Ωr` from its default `Tcmb` and `Neff`, and called a model with `Ωk = 0` non-flat; the signature of `hubbleConstant` listed a spurious `z`; "Members" headers are now "Fields".

### Tests
- Test files mirror the source files (`redshift.jl`, `cosmologicalModel.jl`, `defaultCosmology.jl`, `background.jl`, `densities.jl`, `distanceTime.jl`), plus `models.jl` and `comparisonCosmoCalc.jl` (was `comparison-CosmoCal.jl`). `knownIssues.jl` is removed, since the issues it recorded are fixed and tested.
- New tests: fields and derived properties of `CosmologicalModel` (including type inference of `wEOSΛ` and `Ωk`), consistency between the element types of a model and of its cosmology (including the rejection of abstract element types), `Redshift` and `ScaleFactor` arguments of all background functions, conversions between `Redshift` and `ScaleFactor`.
- New tests for the unit systems and the conventions: signs of all measures (positive, negative and zero, antisymmetry and additivity in the two redshifts), round trips of all measures in both unit systems, luminosity distance for an observer at `z0 ≠ 0`, agreement between the unitless values and the S.I. values of the quantities for measures, background and density functions, type inference and absence of allocations in the unitless path, conversion and promotion of models, measures, redshifts and scale factors, absence of methods of `Base` for the types of Cosmology.jl, and `Tcmb` as a quantity. The comparisons with CosmoCalc expect positive luminosity and light-travel distances.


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
