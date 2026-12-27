# Change log




---
## 2.0.2

### Dependencies
- Requires UnitToggler 0.4 (was 0.3) and Cosmonstants 1.5.2 (was 1.5.1). UnitToggler no longer defines `ɄnitSys` and `UnitSys`; `Cosmos.ɄnitSys` and `Cosmos.UnitSys` are unchanged, and are identical to the constants of the same names of Cosmonstants. No value changes.
- Constants are read as properties of the unit system again (`U.G` instead of `getUnitSystemModule(U).G`), which Cosmonstants 1.5.2 restores.

### Documentation
- The README gives the unit in which times are stored (Gyr, not yr) and the current values of its examples in S.I. units, and converts between measures with `d |> DistanceLuminosity` instead of `convert`, which has no such method; the home page of the documentation states the default units.


---
## 2.0.1 - 2026-12-24

### Dependencies
- Requires UnitToggler 0.3 (was 0.2) and Cosmonstants 1.5.1 (was 1.5). Constants are read with `getUnitSystemModule(U).G` instead of `U.G`, since unit systems no longer forward their properties to the module of constants; no value changes.

### Conversions
- **Breaking:** `AbstractConversionMethod`, `ConversionQuadrature` and `ConversionInterpolation` are removed, and so is the `method` argument of the constructors of the measures, of the conversions between measures and of `Redshift(x)` and `ScaleFactor(x)`. The field `tables` of the model (`Maybe{TablesModel}`) selects integrals or interpolation by dispatch: a model without tables integrates, and a model with tables interpolates, in both directions.
- **Breaking:** the default model, `CosmologyPlanck()`, is built without tables, so `Redshift(d)` and the conversions between measures integrate (slower, and they allocate), and work at any `z > -1`. Tables must be requested with `tabulateData = true`.

### Cosmological model
- New keyword `tabulateData` (default `false`) of `CosmologicalModel` and `CosmologyPlanck` to build the interpolation tables.
- New keyword `tabulationRange = (zMin, zMax)` (default `(0, 10_000)`), with `-1 < zMin ≤ 0 < zMax < ∞`, to set the redshifts covered by the tables; it throws a `DomainError` otherwise, and is used only with `tabulateData = true`. `CosmologicalModel{T}(model)` keeps the range of the tables of `model`.

### Code organisation
- The files `background.jl`, `base.jl`, `conversionMethods.jl`, `cosmologyExtensions.jl` and `redshiftConversions.jl` are removed from `src/`, and the unused `test/knownIssues.jl` from `test/`; the tables and the conversions now live in `helpers.jl` and `distanceTime.jl`. Nothing in `helpers.jl` is exported or public.

### Documentation
- The README and the documentation pages describe `tabulateData` and `tabulationRange`, and no longer refer to the removed conversion methods and files; the internals page documents `helpers.jl`.


---
## 2.0.0 - 2026-12-22

### Changed
- **Breaking:** Cosmos.jl no longer depends on Cosmology.jl (which remains a test dependency, as an independent reference). The background cosmology is one of six native immutable types, `Cosmos.LCDMFlat`, `LCDMOpen`, `LCDMClosed`, `WCDMFlat`, `WCDMOpen` and `WCDMClosed` (subtypes of the public abstract type `Cosmos.AbstractCosmology{T}`; the fields are `h`, `Ωm`, `Ωk` (curved types only), `Ωr`, `ΩΛ` and, for wCDM, `w0` and `wa`), instead of the types of Cosmology.jl, which `CosmologicalModel` no longer accepts. The integrals (comoving distance, lookback time, age, comoving volume) are computed directly with Integrals.jl, with the keyword `integrator` (default `QuadGKJL()`, any `AbstractIntegralAlgorithm`) of the constructors of models and measures and of the background functions that integrate. The formulas follow those of Cosmology.jl, but the values were not compared bit by bit with 1.4.1 in this release.
- **Breaking:** in `CosmologicalModel(h, Ωm)` and `CosmologicalModel(h, Ωm, Ωk)`, the radiation density parameter `Ωr` is computed from the keywords `Tcmb` and `Nν` (photons and massless neutrinos); in the other constructors they are only stored. The default `Nν` is `3.04` (was `3`) and the default `Tcmb` is `T_CMB` of Cosmonstants.jl. The constructors from parameters choose the geometry from the sign of `Ωk`, with `ΩΛ` from the closure relation; for the Chevallier-Polarski-Linder dark energy, pass a wCDM type to `CosmologicalModel(cosmo)`.
- **Breaking:** `CosmologicalModel` is a `mutable struct` whose fields are all `const`, so a model still cannot be modified after construction, and a measure stores a reference to its model instead of a copy (16 B instead of 464 B per measure for a `Float64` model). It stores `cosmology`, `Ωb`, `Tcmb`, `Nν`, `ageToday`, `fromRedshift` and `toRedshift`, in this order, and has three type parameters, `CosmologicalModel{T, C, I}` (was `{C, T, FF, TF}`): the element type, the type of the background cosmology and the type of the interpolations, `Cosmos.InterpolationHermite{T}` (was a type of Interpolations.jl). `ageToday` is the present age of the Universe in Gyr, computed once; `fromRedshift` (type `ConversionsFromRedshift`, with new contents) holds the tables of the comoving distance and of the lookback time used by `ConversionInterpolation` (see Added). Apart from the changes listed here, the values are those of 1.4.1.
- **Breaking:** `wEOSΛ` is a property read from `cosmology`, like `h`, `Ωm`, `ΩΛ`, `Ωr` and `Ωk`, instead of a field; `model.wEOSΛ` returns the same value as before.
- **Breaking:** the element type `T` of a `CosmologicalModel` always equals that of its background cosmology. `CosmologicalModel(h, Ωm[, Ωk[, Ωr]])` uses the floating-point type of the promoted parameters (was `typeof(h)`): `CosmologicalModel(0.7f0, 0.3f0)` is a `CosmologicalModel{Float32, LCDMFlat{Float32}, …}`, and `CosmologicalModel(0.7f0, 0.3)` is `Float64` (was `Float32`). The element type of a background cosmology must be concrete: `LCDMFlat{Real}(…)`, `CosmologyPlanck(; T = Real)` and `CosmologicalModel{Real}(model)` throw an `ArgumentError`. `CosmologicalModel{T, C}(cosmo)` throws an `ArgumentError` if `T` differs from the element type of `cosmo` (it built an inconsistent model in 1.4.1), and with an abstract `C` returns a `CosmologicalModel{T, typeof(cosmo)}`. `CosmologicalModel{T}(cosmo)` converts a background cosmology to the element type `T`.
- **Breaking:** distance and time measures from two redshifts or scale factors, `DistanceX(cosmo, z, z0)` and `TimeX(cosmo, z, z0)`, take the source first and the observer second, for all measures. They are positive for `z > z0`, negative for `z < z0`, and zero for `z = z0`. `DistanceX(cosmo, z)` is `DistanceX(cosmo, z, Redshift(0))`, so every measure from a single redshift is positive. Compared with 1.4.1: the luminosity distance, the light-travel distance and the conformal time from a single redshift change sign (they were negative; the magnitudes are unchanged, up to rounding for the conformal time); the comoving, transverse comoving and angular-diameter distances and the conformal time from two redshifts swap their arguments (the new `M(cosmo, z, z0)` equals the old `M(cosmo, z0, z)`); the light-travel distance and the lookback time from two redshifts are unchanged.
- **Breaking:** the luminosity distance for an observer at `z0 ≠ 0` is `(1 + z) d_M / (1 + z0)²`, with `d_M` the transverse comoving distance between `z0` and `z`, i.e. `(1 + z_rel)² d_A` with `1 + z_rel = (1 + z) / (1 + z0)` (was the difference `d_L(z) − d_L(z0)` of the luminosity distances from a present-day observer, which is not a luminosity distance). Values for `z0 = 0` are unchanged.
- **Breaking:** a plain number given to a measure is an S.I. value: `DistanceComoving(cosmo, 600.)` is 600 m (was 600 Mpc) and `TimeLookback(cosmo, 1e9)` is 10⁹ s (was 10⁹ yr). Such a measure stores a plain number (in metres or seconds) instead of a `Quantity`, and so does a measure built with the unit system `Cosmos.ɄnitSys` (see Added). The measures therefore have a third type parameter, `DistanceComoving{T, M, V}`, with `V` either `T` or the `Quantity{T}` in Mpc (distances) or yr (times). Conversions keep the unit system of the measure. `DistanceX{T}(cosmology, d)` accepts a number too (was only a `Length`).
- **Breaking:** `convert(T, x)` with `T <: Real` is removed for `CosmologicalModel`, the distance and time measures, `Redshift` and `ScaleFactor`: it did not return a `T` (e.g. `convert(Float32, model)` returned a `CosmologicalModel` with element type `Float32`). Use `CosmologicalModel{T}(model)`, `DistanceComoving{T}(d)`, `Redshift{T}(z)`, `ScaleFactor{T}(a)`, or `convert` to the parametric type (`convert(DistanceComoving{T}, d)`).
- **Breaking:** the conversions from measures to redshifts (`Redshift(x)`, `ScaleFactor(x)` and the conversions between measures) interpolate `ln(1 + z)` with cubic Hermite polynomials, using the exact derivatives of the measures at the samples, limited to keep the interpolation monotonic (Fritsch and Carlson), instead of Steffen's monotonic interpolation from Interpolations.jl. Their values change: with the default samples and `CosmologyPlanck()`, the largest relative errors measured for `10⁻⁴ ≤ z < 10⁴` decreased from 5.6 × 10⁻⁵ to 4.9 × 10⁻⁸ for the comoving distance, from 4.7 × 10⁻⁵ to 2.0 × 10⁻⁶ for the luminosity distance, and from 8.7 × 10⁻⁵ to 1.6 × 10⁻⁶ for the lookback time (against the previous state of the development version, which used Steffen's interpolation). Close to the maximum of the angular-diameter distance (`z ≈ 1.6`), where the inverse is ill-conditioned, the errors remain up to about 10⁻²; `ConversionQuadrature` (see Added) is accurate there.
- **Breaking:** `ConversionsToRedshift` no longer has the fields `lightTravel` and `conformal`: the light-travel distance is inverted through the table of the lookback time (`t_L = d / c`), and the conformal time through that of the comoving distance (`d_C = c η`). Each table to redshifts covers the largest range of samples around `z = 0` on which the measure increases and its derivative is positive, so the table of the angular-diameter distance ends at the last sample before its maximum. The distances between that sample and the maximum throw a `DomainError` (a window of about 0.03 in redshift below the maximum for an open model with `Ωk = 0.06`); a table ending at the sample with the largest distance, possibly beyond the maximum, inverted them with errors up to 1 %.
- **Breaking:** all integrals are computed with their integration limits promoted to at least `Float64`, then rounded to the element type of the model. The results of `Float32` models are accurate to `Float32` rounding (measured relative errors below 7.4 × 10⁻⁸ against `Float64` models with the same parameters, instead of up to 3.2 × 10⁻⁵ when the integration was done in `Float32` with the tolerance `√eps(Float32)`). The integrals of `Float64` models are unaffected.
- The lookback time is tabulated from integrals between consecutive samples, like the comoving distance, and both are accumulated outwards from `z = 0`. A measure computed at the first or last sample (`z = -0.9` or `z = 10⁴` by default) may fall outside the table by rounding, and its inverse then throws a `DomainError`.
- The lookback time between two redshifts, `TimeLookback(cosmo, z, z0)`, is computed as one integral instead of the difference of two (relative changes up to 4 × 10⁻¹²).
- **Breaking:** Julia 1.11 or newer is required (was 1.10), and Cosmonstants.jl 1.5 (was 1.2 or 1.3). Dependencies: UnitToggler.jl 0.2 (not registered; fetched through `[sources]`, like Cosmonstants.jl), Integrals.jl and PrecompileTools.jl are new; Cosmology.jl and Interpolations.jl are no longer used.

### Added
- Unit systems, from UnitToggler.jl: the constructors of all measures, the background functions (`hubbleParameter`, `hubbleConstant`, `hubbleDistance`, `hubbleTime`, `ageOfUniverse`, `comovingVolume`, `comovingVolumeElement`, `comovingElement`) and the density functions (`computeCriticalDensity`, …) accept a unit system as first argument. With `Cosmos.ɄnitSys` they return plain numbers in S.I. units (e.g. `DistanceComoving(Cosmos.ɄnitSys, cosmo, Redshift(1.))` stores about 1.04 × 10²⁶ m); without a unit system, or with `Cosmos.UnitSys`, they return the same `Unitful` quantities as before, in customary units (Mpc, yr, Gyr, km s⁻¹ Mpc⁻¹, Gpc³). `ɄnitSys` and `UnitSys` are public, and `getUnitSystem(d)` gives the unit system of a measure.
- Conversion methods, passed as the last argument of the constructors of the measures from redshifts or scale factors, of `Redshift(x)` and `ScaleFactor(x)` for a measure `x`, and of the conversions between measures (e.g. `DistanceLuminosity(d, method)`): `ConversionQuadrature()` and `ConversionInterpolation()`, subtypes of the public abstract type `Cosmos.AbstractConversionMethod`. The defaults are unchanged: measures are integrated, and redshifts interpolated. `ConversionInterpolation()` interpolates measures from redshifts in the tables of the model, 2.6 times faster than the integral at `z = 1`, with relative errors below 4.1 × 10⁻⁸ (measured). `ConversionQuadrature()` refines interpolated redshifts with Newton's method, to relative errors below 1.4 × 10⁻¹² for the distances and 4.5 × 10⁻¹⁰ for the times in round trips (measured). The docstrings of both methods list the measured errors.
- Geometry traits: `Cosmos.getGeometry(x)` returns `Cosmos.GeometryFlat()`, `Cosmos.GeometryOpen()` or `Cosmos.GeometryClosed()` (subtypes of the public abstract type `Cosmos.AbstractGeometry`) for a `CosmologicalModel`, a background cosmology or their types; `isFlat`, `isOpen` and `isClosed` are defined through it and also accept a background cosmology.
- `model.ageToday`, the present age of the Universe in Gyr; `ageOfUniverse(cosmo)` returns it.
- The `Tcmb` keyword of `CosmologicalModel` accepts a temperature quantity (e.g. `2.7255u"K"`); a number is in kelvin.
- `CosmologicalModel{T}(model)` and `DistanceX{T}(d)` change the element type of a model or a measure (the measure's model is converted too); `Redshift{T}(z)` and `ScaleFactor{T}(a)` accept a `Redshift` or a `ScaleFactor`.
- `ConversionsToRedshift` stores the redshift samples of its tables (`redshiftSamples`).

### Fixed
- `CosmologicalModel(h, Ωm, …)` with integer parameters, e.g. `CosmologicalModel(1, 1)`, works (threw an `InexactError`).
- `Redshift(d)`, and conversions to other measures, for the luminosity distance, the light-travel distance and the conformal time from a redshift: the luminosity distance threw a `DomainError`, and the others returned wrong redshifts (e.g. −0.40 and −0.70 instead of 1 for `z = 1` with `CosmologyPlanck()`), because the forward values were negative while the inverse tables are built from positive values. This was a known issue of 1.4.0 and 1.4.1.
- `Redshift(d)` for the luminosity distance at negative redshifts: the table must start at the minimum of the luminosity distance (`z ≈ -0.51` for Planck), below which the inverse is not single-valued.
- `promote` of two models, or of two measures of the same type and unit system, with different element types (e.g. `Float32` and `Float64`) gives the wider type (threw an `ErrorException`). Models and measures with different types of cosmology, or measures in different unit systems, do not promote.
- Changing the element type of a model keeps its custom redshift samples (they were replaced by the default ones), and returns the model itself if the element type is unchanged (it was rebuilt).
- The tables to redshifts of `Float32` models: samples whose measures coincide in `Float32` (lookback times near the age of the Universe) are merged, instead of producing non-increasing knots and `NaN` slopes.

### Performance
- The luminosity distance, the light-travel distance and the lookback time from a single redshift compute one integral instead of two, which makes them about 1.6 to 1.8 times faster (e.g. 320 ns down to 178 ns for the luminosity distance, measured with BenchmarkTools on one machine).
- Measured with BenchmarkTools on one machine, for `CosmologyPlanck()` in `Float64`, against the previous state of the development version (which already used Cosmology.jl for the integrals; these figures were not remeasured against 1.4.1 or after the native integrals):
	- Building a model: 833 µs down to 288 µs (integrals between consecutive samples, and two fewer tables).
	- `CosmologicalModel{Float32}(model)`: 238 µs down to 29 µs (the tables are rounded instead of rebuilt); widening to `Float64` still rebuilds them (811 µs down to 266 µs).
	- `ageOfUniverse(cosmo)`: 2.5 µs down to 2 ns (stored in the model).
	- Measures from a redshift: 127 ns down to 101 ns; the lookback time between two redshifts: 239 ns down to 104 ns. With `ConversionInterpolation()`: 39 ns. Broadcasting over 10⁴ redshifts: 3.5 ms and 5.9 MB down to 3.0 ms and 1.4 MB, or 0.40 ms with `ConversionInterpolation()`.
	- `Redshift(d)` is slower, 28 ns up to 34 ns, because the interpolated variable is `ln(1 + z)`; with `ConversionQuadrature()` it takes about 170 ns.
	- Load time and first calls: `using Cosmos` takes 0.25 s instead of 0.57 s (Interpolations.jl and its dependencies are no longer loaded), and the first calls of common functions take 3 to 11 ms instead of 18 to 300 ms, thanks to a PrecompileTools workload (`src/precompile.jl`).

### Code organisation
- `src/helper.jl` is split into `src/interpolation.jl` (`UnitInterpolation`, the cubic Hermite interpolation `InterpolationHermite` and the construction of monotonic slopes: `_monotoneSlopes`, `_slopeSteffen`, `_strictlyIncreasing`) and `src/redshiftConversions.jl` (conversion methods, tables, forward conversions and inverse conversions); `src/cosmology.jl` is renamed `src/background.jl`. New files: `src/base.jl` (the background cosmologies, their geometry traits, the expansion rate and the Hubble scales), `src/integrals.jl` (the integrals of the background cosmology) and `src/precompile.jl` (the precompilation workload). `src/cosmologyExtensions.jl` is removed.
- `buildConversionTables(cosmo, z, T)` builds the tables in both directions (replacing `conversionsToRedshift`); `convertTables(T, tables)` rounds them to a narrower type; `inverseRedshift(method, …)` computes the inverse conversions. `transverseFromComoving(cosmo, dC, dH)` takes the Hubble distance and works with plain numbers (was `transverseFromComoving(cosmo, dC)` with quantities), and `transverseFromComovingDerivative` gives its derivative; both dispatch on the geometry trait.
- The forward conversions (`_redshiftToComovingDistance`, …) take the unit system as first argument and the redshifts in the order (source, observer); the unit conversions at the boundary are done by `_toUnitSystem` (forward conversions), `_toStorage` (stored values of the measures) and `_toPreferredUnits` (densities). The integration limits of all integrals go through `_doublePrecision`.
- The geometry of the background cosmologies is a trait, not a level of their type hierarchy: the six types subtype `Cosmos.AbstractCosmology{T}` directly. The concreteness of the element type is checked in one place, the constructors of the cosmologies. The constructors of `CosmologicalModel` are simple outer constructors around one inner constructor. `AbstractIntegralAlgorithm` is imported from SciMLBase through Integrals.jl.
- The distance and time measure types and their methods are generated by two macros, `@measureType` and `@measureConversions`, which are expanded from one table of measure families (`_measureFamilies`) and replace two macros and four loops of 1.4.1; the docstring of each type is written above its call. The `Redshift` and `ScaleFactor` methods of the background functions (`hubbleParameter`, `ageOfUniverse`, …) are generated by one loop instead of being written out.
- Each name is exported from the file that defines it (some were exported twice); unused imports and commented-out code are removed. The unused Unitful names `LengthUnits`, `TemperatureUnits` and `TimeUnits` are no longer imported, so `Cosmos.LengthUnits` and the like are undefined (use `Unitful.LengthUnits`).

### Documentation
- The constructors and conversions shared by all measures are documented once, in `AbstractDistanceMeasure` and `AbstractTimeMeasure`, instead of in a docstring per generated `convert` method (147 docstrings down to 74); they describe the unit systems, the convention (source, observer), the conversion methods, the inversion of the light-travel distance and the conformal time through other tables, and the rules of conversion and promotion. The docstrings of `ConversionQuadrature` and `ConversionInterpolation` give the measured accuracy, as observations, not guarantees. That of `CosmologicalModel` describes the fields, the change of element type and the range covered by the tables; those of `Redshift` and `ScaleFactor` list their constructors. Each internal helper has its own docstring.
- The API page is split into sections by topic (unit systems, background cosmologies, models, redshifts, measures, conversion methods, background quantities, densities), and the internals have their own page (`internals.md`), which now includes the helpers of `src/base.jl`, `src/integrals.jl` and `src/redshiftConversions.jl`. The documentation builds without errors.
- README, `docs/src/installation.md` and `docs/src/index.md`: Julia 1.11, the unit systems, the convention (source, observer) for measures from two redshifts, the conversion methods and their accuracy. The README no longer states that measures from redshifts reuse cached tables: only the conversions to redshifts use the tables. `examples/custom-cosmology.jl` no longer labels the mass densities (in kg m⁻³) as "1/m^3".
- Docstrings: `isCold` and `isWarm` test whether the type of the cosmology is ΛCDM or wCDM (dark energy as a cosmological constant or with the CPL equation of state), not the nature of dark matter; the transverse comoving distance of closed cosmologies uses `sin` (the docstring of `DistanceTransverseComoving` gave `sinh` for every curved cosmology; the code was right); the formulas in the docstrings of the measure types are code blocks, so their subscripts are no longer rendered as emphasis; the example of `CosmologicalModel` stated that `CosmologicalModel(h, Ωm)` assumes `Ωr = 0` and called a model with `Ωk = 0` non-flat; the signature of `hubbleConstant` listed a spurious `z`; "Members" headers are now "Fields".

### Tests
- Test files mirror the source files (`redshift.jl`, `interpolation.jl`, `cosmologicalModel.jl`, `defaultCosmology.jl`, `background.jl`, `densities.jl`, `distanceTime.jl`), plus `models.jl` and `comparisonCosmoCalc.jl` (was `comparison-CosmoCal.jl`). `knownIssues.jl` is removed, since the issues it recorded are fixed and tested. Models are built from the native cosmologies; Cosmology.jl is used only as an independent reference for the age, the transverse comoving distance and the lookback time.
- New tests: fields and derived properties of `CosmologicalModel` (including type inference of `wEOSΛ` and `Ωk`), consistency between the element types of a model and of its cosmology (including the rejection of abstract element types), the geometry traits, `Redshift` and `ScaleFactor` arguments of all background functions, conversions between `Redshift` and `ScaleFactor`, and `Tcmb` as a quantity.
- New tests for the unit systems and the conventions: signs of all measures (positive, negative and zero, antisymmetry and additivity in the two redshifts), round trips of all measures in both unit systems, luminosity distance for an observer at `z0 ≠ 0`, agreement between the unitless values and the S.I. values of the quantities for measures, background and density functions, type inference and absence of allocations in the unitless path, and conversion and promotion of models, measures, redshifts and scale factors. The comparisons with CosmoCalc expect positive luminosity and light-travel distances.
- New tests of the conversion methods, for all measures in four cosmologies (flat, open and closed ΛCDM, and w₀wₐCDM) and both unit systems: interpolated measures against the integrals, for one and two redshifts; round trips with both methods; the luminosity distance at negative redshifts; Newton's method near and beyond the maximum of the angular-diameter distance; `Float32` round trips; type stability and absence of allocations. Tests of the model: new fields, constant fields, size of a measure, stored age, conversion of the tables when the element type changes. `interpolation.jl` tests the exactness of the Hermite interpolation on cubics, monotonic slopes, construction errors, units and range checks.


---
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


---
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
