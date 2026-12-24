# Performance of many conversions computed with integrals (the default) and interpolated in tables (`tabulateData = true`).
# The tabulated model pays once for its tables, at construction; this cost is included in the comparison.
# Run from the root of the repository with `julia --project=. examples/performance-integrals-tables.jl`.
#
# Timings are the minimum wall time over `nRepeats` runs, after a first run that compiles the code, so they exclude compilation and most of the noise.
# They depend on the machine; for careful measurements use BenchmarkTools.jl, which is not a dependency of Cosmos.

using Cosmos
using Printf



const nConversions = 1000
const nRepeats = 50
const zMin = 1e-2
const zMax = 1e2

redshifts = Redshift.(10 .^ range(log10(zMin), log10(zMax); length = nConversions))


# The forward conversions (redshift → luminosity distance) and the inverse ones (luminosity distance → redshift).
# A measure carries its model, so the inverse conversion uses the tables only if the distance was built from a tabulated model.
convertRedshiftsToDistances(cosmo, redshifts) = [DistanceLuminosity(cosmo, z) for z ∈ redshifts]
convertDistancesToRedshifts(distances) = [Redshift(d) for d ∈ distances]
buildTabulatedModel() = CosmologyPlanck(; tabulateData = true)


# Minimum wall time (in s) and allocated memory (in bytes) of `f()`, after one run that compiles it.
measure(f) = begin
	f()
	elapsed = minimum(@elapsed(f()) for _ ∈ 1 : nRepeats)
	memory = @allocated f()
	return (time = elapsed, memory = memory)
end


cosmoIntegrals = CosmologyPlanck()
cosmoTables = buildTabulatedModel()
distancesIntegrals = convertRedshiftsToDistances(cosmoIntegrals, redshifts)
distancesTables = convertRedshiftsToDistances(cosmoTables, redshifts)

build = measure(buildTabulatedModel)
forwardIntegrals = measure(() -> convertRedshiftsToDistances(cosmoIntegrals, redshifts))
forwardTables = measure(() -> convertRedshiftsToDistances(cosmoTables, redshifts))
inverseIntegrals = measure(() -> convertDistancesToRedshifts(distancesIntegrals))
inverseTables = measure(() -> convertDistancesToRedshifts(distancesTables))

# The whole computation, from the model to the redshifts recovered from the distances, measured in one go.
totalIntegrals = measure(() -> convertDistancesToRedshifts(convertRedshiftsToDistances(CosmologyPlanck(), redshifts)))
totalTables = measure(() -> convertDistancesToRedshifts(convertRedshiftsToDistances(buildTabulatedModel(), redshifts)))


printRow(label, a, b) = @printf("%-36s %12.3f ms %9.1f KiB %12.3f ms %9.1f KiB\n", label, 1e3 * a.time, a.memory / 1024, 1e3 * b.time, b.memory / 1024)

@printf("%d conversions, %g ≤ z ≤ %g, in CosmologyPlanck (minimum of %d runs, after compilation)\n\n", nConversions, zMin, zMax, nRepeats)
@printf("%-36s %28s %28s\n", "", "integrals", "tables")
printRow("building the model (and tables)", measure(CosmologyPlanck), build)
printRow("z → d_L", forwardIntegrals, forwardTables)
printRow("d_L → z", inverseIntegrals, inverseTables)
printRow("model, z → d_L → z, end to end", totalIntegrals, totalTables)


# Cost of one conversion, and the number of conversions above which building the tables pays off.
# Building the tables costs as much as the time saved by `nBreakEven` conversions, so they pay off for more conversions than that.
# The forward conversion is cheap to integrate, and for it alone the break-even can exceed the number of conversions timed here.
println("\nPer conversion (µs), and the number of conversions above which the tables are faster, including their construction")
roundTripIntegrals = (time = forwardIntegrals.time + inverseIntegrals.time, )
roundTripTables = (time = forwardTables.time + inverseTables.time, )
@printf("%-12s %12s %12s %16s\n", "", "integrals", "tables", "break-even")
for (label, integrals, tables) ∈ (("z → d_L", forwardIntegrals, forwardTables), ("d_L → z", inverseIntegrals, inverseTables), ("z → d_L → z", roundTripIntegrals, roundTripTables))
	nBreakEven = build.time / ((integrals.time - tables.time) / nConversions)
	@printf("%-12s %12.3f %12.3f %16.0f\n", label, 1e6 * integrals.time / nConversions, 1e6 * tables.time / nConversions, nBreakEven)
end


# The cost of building the tables grows with the number of knots, hence with the range of redshifts.
buildNarrow = measure(() -> CosmologyPlanck(; tabulateData = true, tabulationRange = (0, zMax)))
@printf("\nBuilding the tables for 0 ≤ z ≤ 10⁴ (default): %.3f ms\n", 1e3 * build.time)
@printf("Building the tables for 0 ≤ z ≤ %g: %.3f ms\n", zMax, 1e3 * buildNarrow.time)


# The price of the speed: the error of the tables with respect to the integrals.
# For the inverse conversion, the tables are given the distances computed with the integrals, so that the error of the forward conversion does not cancel; the round trip through the integrals shows the accuracy of their root finding.
relativeDifference(x, y) = abs(x / y - 1)
redshiftsIntegrals = convertDistancesToRedshifts(distancesIntegrals)
redshiftsTables = convertDistancesToRedshifts([DistanceLuminosity(cosmoTables, d.value) for d ∈ distancesIntegrals])
println("\nLargest relative errors")
@printf("  z → d_L, tables vs. integrals       : %.1e\n", maximum(relativeDifference(dT.value, dI.value) for (dT, dI) ∈ zip(distancesTables, distancesIntegrals)))
@printf("  d_L → z, tables                     : %.1e\n", maximum(relativeDifference(z.value, z₀.value) for (z, z₀) ∈ zip(redshiftsTables, redshifts)))
@printf("  z → d_L → z, integrals              : %.1e\n", maximum(relativeDifference(z.value, z₀.value) for (z, z₀) ∈ zip(redshiftsIntegrals, redshifts)))
