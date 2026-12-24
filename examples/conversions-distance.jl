# Distance measures in a flat ΛCDM model (Planck 2018): from redshifts to distances, back, and between measures.
# Run from the root of the repository with `julia --project=. examples/distance-conversions.jl`.

using Cosmos
using Printf



cosmo = CosmologyPlanck()
display(cosmo)
println()


# From redshifts to the five distance measures, for a present-day observer.
# In a flat model the transverse comoving distance d_M equals the comoving one, d_C.
# In any geometry, d_A = d_M / (1 + z) and d_L = (1 + z) d_M, hence d_L = (1 + z)² d_A (Etherington's reciprocity relation).
println("\nDistances (Mpc) from redshifts")
@printf("%8s %10s %10s %10s %10s %10s\n", "z", "d_C", "d_M", "d_A", "d_L", "d_LT")
for z ∈ (0.01, 0.1, 0.5, 1., 2., 5., 10.)
	redshift = Redshift(z)
	dC = DistanceComoving(cosmo, redshift)
	dM = DistanceTransverseComoving(cosmo, redshift)
	dA = DistanceAngularDiameter(cosmo, redshift)
	dL = DistanceLuminosity(cosmo, redshift)
	dLT = DistanceLightTravel(cosmo, redshift)
	@printf("%8.2f %10.2f %10.2f %10.2f %10.2f %10.2f\n", z, ustrip(u"Mpc", dC.value), ustrip(u"Mpc", dM.value), ustrip(u"Mpc", dA.value), ustrip(u"Mpc", dL.value), ustrip(u"Mpc", dLT.value))
end


# From a distance to a redshift and a scale factor, and to other measures.
# A measure carries its model, so the conversions need no further arguments; they all go through the redshift.
distance = DistanceComoving(cosmo, 600u"Mpc")
redshift = Redshift(distance)
println("\nA comoving distance of 600 Mpc")
println("  redshift            : ", redshift)
println("  scale factor        : ", ScaleFactor(distance))
println("  luminosity distance : ", DistanceLuminosity(distance))
println("  angular diameter    : ", distance |> DistanceAngularDiameter)
println("  light-travel        : ", distance |> DistanceLightTravel)
println("  back to comoving    : ", distance |> DistanceLuminosity |> DistanceComoving)


# The angular-diameter distance is not monotonic: it peaks at z ≈ 1.6 in this model.
# Its conversion to redshift returns the smallest redshift with that distance, so a source beyond the peak maps to the near side.
dA = DistanceAngularDiameter(cosmo, Redshift(3.))
println("\nd_A(z = 3) = ", dA.value, " converts back to ", Redshift(dA), " (the near-side solution)")


# Distances between two redshifts, in the order (source, observer), e.g. the light-travel distance between z = 2 and z = 1.
# Such measures cannot be converted back to redshift, which assumes a present-day observer.
dLT = DistanceLightTravel(cosmo, Redshift(2.), Redshift(1.))
println("Light-travel distance from z = 2 to an observer at z = 1: ", dLT.value)


# Measures broadcast over arrays of redshifts; the model is a scalar in broadcasting.
redshifts = Redshift.([0.5, 1., 1.5])
println("\nComoving distances (Mpc) to z = 0.5, 1, 1.5, by broadcasting: ", [ustrip(u"Mpc", d.value) for d ∈ DistanceComoving.(cosmo, redshifts)])


# With the unit system `Cosmos.ɄnitSys` as first argument, distances are plain numbers in metres (S.I.).
# A plain number given as a distance is likewise taken in metres.
dSI = DistanceComoving(Cosmos.ɄnitSys, cosmo, Redshift(1.))
println("\nComoving distance to z = 1, in metres: ", dSI.value)
println("and back to redshift: ", Redshift(DistanceComoving(cosmo, dSI.value)))
