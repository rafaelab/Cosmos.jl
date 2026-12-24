# Performance of many conversions computed with integrals (the default) and interpolated in tables (`tabulateData = true`).
# The tabulated model pays once for its tables, at construction; this cost is included in the comparison.
# Run from the root of the repository with `julia --project=. examples/conversions-performance.jl`.
#
# Timings are the minimum wall time over `nRepeats` runs, after a first run that compiles the code, so they exclude compilation and most of the noise.
# They depend on the machine; for careful measurements use BenchmarkTools.jl, which is not a dependency of Cosmos.

using Cosmos
using Printf


###################################################################################################
#                                      function declarations                                      #
###################################################################################################


# the forward conversions (redshift → luminosity distance) and the inverse ones (luminosity distance → redshift)
# a measure carries its model, so the inverse conversion uses the tables only if the distance was built from a tabulated model.
convertRedshiftsToDistances(cosmo, redshifts) = [DistanceLuminosity(cosmo, z) for z ∈ redshifts]
convertDistancesToRedshifts(distances) = [Redshift(d) for d ∈ distances]
buildTabulatedModel() = CosmologyPlanck(; tabulateData = true)

heading(text) = printstyled("\n", text, "\n"; bold = true, color = :cyan)

# minimum wall time (in s) and allocated memory (in bytes) of `f()`, after one run that compiles it.
function measure(f)
	f()
	elapsed = minimum(@elapsed(f()) for _ ∈ 1 : nRepeats)
	memory = @allocated f()
	return (time = elapsed, memory = memory)
end


# prints a row of the two methods, with the faster one in green and the ratio of the times.
function printRow(label, a, b)
	print(@sprintf("%-36s", label))
	printstyled(@sprintf(" %10.3f ms %10.1f KiB", 1e3 * a.time, a.memory / 1024); color = a.time ≤ b.time ? :green : :normal)
	printstyled(@sprintf(" %10.3f ms %10.1f KiB", 1e3 * b.time, b.memory / 1024); color = b.time ≤ a.time ? :green : :normal)
	println(a.time < 1e-6 ? @sprintf(" %9s", "—") : @sprintf(" %8.1f×", a.time / b.time))
	return nothing
end

# relative difference between two values
@inline relativeDifference(x, y) = abs(x / y - 1)


###################################################################################################
#                                         analysis options                                        #
###################################################################################################


const nConversions = 20_000
const nRepeats = 50
const zMin = 1e-3
const zMax = 1e3

redshifts = Redshift.(exp10.(range(log10(zMin), log10(zMax); length = nConversions)))


###################################################################################################
#                                          code execution                                         #
###################################################################################################


cosmoIntegrals = CosmologyPlanck()
cosmoTables = buildTabulatedModel()
distancesIntegrals = convertRedshiftsToDistances(cosmoIntegrals, redshifts)
distancesTables = convertRedshiftsToDistances(cosmoTables, redshifts)

build = measure(buildTabulatedModel)
forwardIntegrals = measure(() -> convertRedshiftsToDistances(cosmoIntegrals, redshifts))
forwardTables = measure(() -> convertRedshiftsToDistances(cosmoTables, redshifts))
inverseIntegrals = measure(() -> convertDistancesToRedshifts(distancesIntegrals))
inverseTables = measure(() -> convertDistancesToRedshifts(distancesTables))

# the whole computation, from the model to the redshifts recovered from the distances, measured in one go.
totalIntegrals = measure(() -> convertDistancesToRedshifts(convertRedshiftsToDistances(CosmologyPlanck(), redshifts)))
totalTables = measure(() -> convertDistancesToRedshifts(convertRedshiftsToDistances(buildTabulatedModel(), redshifts)))


printstyled(@sprintf("%-36s %24s %24s %9s\n", "", "integrals", "tables", "speed-up"); bold = true)
printRow("building the model (and tables)", measure(CosmologyPlanck), build)
printRow("z → d_L", forwardIntegrals, forwardTables)
printRow("d_L → z", inverseIntegrals, inverseTables)
printRow("model, z → d_L → z, end to end", totalIntegrals, totalTables)
printstyled("green: the faster method; the speed-up is the time with integrals over the time with tables\n"; color = :light_black)


# cost of one conversion, and the number of conversions above which building the tables pays off.
# Building the tables costs as much as the time saved by `nBreakEven` conversions, so they pay off for more conversions than that.
# The forward conversion is cheap to integrate, and for it alone the break-even can exceed the number of conversions timed here.
heading("Per conversion (µs), and the number of conversions above which the tables are faster, including their construction")
roundTripIntegrals = (time = forwardIntegrals.time + inverseIntegrals.time, )
roundTripTables = (time = forwardTables.time + inverseTables.time, )
printstyled(@sprintf("%-12s %12s %12s %16s\n", "", "integrals", "tables", "break-even"); bold = true)
for (label, integrals, tables) ∈ (("z → d_L", forwardIntegrals, forwardTables), ("d_L → z", inverseIntegrals, inverseTables), ("z → d_L → z", roundTripIntegrals, roundTripTables))
	nBreakEven = build.time / ((integrals.time - tables.time) / nConversions)
	print(@sprintf("%-12s %12.3f %12.3f ", label, 1e6 * integrals.time / nConversions, 1e6 * tables.time / nConversions))
	printstyled(@sprintf("%16.0f\n", nBreakEven); color = nBreakEven ≤ nConversions ? :green : :yellow)
end
printstyled("green: the tables already pay off for the $(nConversions) conversions timed here; yellow: they do not\n"; color = :light_black)


# the cost of building the tables grows with the number of knots, hence with the range of redshifts.
buildNarrow = measure(() -> CosmologyPlanck(; tabulateData = true, tabulationRange = (0, zMax)))
heading("Cost of building the tables")
@printf("0 ≤ z ≤ 10⁴ (default): %.3f ms\n", 1e3 * build.time)
@printf("0 ≤ z ≤ %g         : %.3f ms\n", zMax, 1e3 * buildNarrow.time)



# the price of the speed: the error of the tables with respect to the integrals
# for the inverse conversion, the tables are given the distances computed with the integrals, so that the error of the forward conversion does not cancel; the round trip through the integrals shows the accuracy of their root finding.
redshiftsIntegrals = convertDistancesToRedshifts(distancesIntegrals)
redshiftsTables = convertDistancesToRedshifts([DistanceLuminosity(cosmoTables, d.value) for d ∈ distancesIntegrals])
heading("Largest relative errors")
@printf("  z → d_L, tables vs. integrals       : %.1e\n", maximum(relativeDifference(dT.value, dI.value) for (dT, dI) ∈ zip(distancesTables, distancesIntegrals)))
@printf("  d_L → z, tables                     : %.1e\n", maximum(relativeDifference(z.value, z₀.value) for (z, z₀) ∈ zip(redshiftsTables, redshifts)))
@printf("  z → d_L → z, integrals              : %.1e\n", maximum(relativeDifference(z.value, z₀.value) for (z, z₀) ∈ zip(redshiftsIntegrals, redshifts)))
