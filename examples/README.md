# Examples

Run any of the scripts from the root of the repository, in the environment of the package:

```
julia --project=. examples/<name>.jl
```

- `distance-conversions.jl`: the five distance measures from redshifts and the relations between them; the conversion of a distance to redshift, scale factor and other measures; the near-side solution for the angular-diameter distance beyond its maximum; distances between two redshifts; broadcasting; plain numbers in S.I. units.
- `time-conversions.jl`: lookback and conformal lookback times, and the age of the universe, with a consistency check (`t_L + t(z)` is the present age, from separate integrals); redshifts from times; plain numbers in seconds.
- `custom-cosmology.jl`: builds models with baryons, curvature, explicit radiation, CPL dark energy, the DGP background and `Float32` parameters; prints the densities of one, and compares the age, luminosity distance and expansion rate of all.
- `performance-integrals-tables.jl`: times 1000 conversions `z → d_L` and `d_L → z` with integrals (the default) and with tables (`tabulateData = true`), including the cost of building the tables; reports the number of conversions above which the tables pay off, and their error with respect to the integrals.
