# Cosmos.jl

Cosmos.jl provides native cosmological models (ΛCDM and wCDM, flat, open, or closed), distance and time measures as value types, and a Planck-motivated default cosmology.

Key features:

- `CosmologicalModel` consolidates cosmology parameters and optional baryon and neutrino metadata.
  By default, conversions between redshifts and measures integrate the expansion rate directly.
  With `tabulateData = true`, the model builds tables over `tabulationRange = (zMin, zMax)` (default `(0, 10_000)`), and conversions interpolate them instead.
- Distance/time wrappers (`DistanceComoving`, `TimeLookback`, etc.) store their cosmology and expose friendly conversions toward `Redshift` and `ScaleFactor`.
- `CosmologyPlanck()` sets the default cosmology so you can skip parameter wiring for most use cases.
- Measures and background functions return `Unitful` quantities by default (distances in Mpc and times in Gyr), or plain numbers in S.I. units with the unit system `Cosmos.ɄnitSys` as first argument.

Refer to `docs/src/examples.md` or `examples/` to see runnable distance and time conversion snippets.
