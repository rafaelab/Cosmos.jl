# Distance measures in a flat ΛCDM model (Planck 2018): from redshifts to distances, back, and between measures.
# Run from the root of the repository with `julia --project=. examples/conversions-distance.jl`.

using Cosmos
using Printf


###################################################################################################
#                                      function declarations                                      #
###################################################################################################


# prints a bold section title
heading(text) = printstyled("\n", text, "\n"; bold = true, color = :cyan)


###################################################################################################
#                                         analysis options                                        #
###################################################################################################


cosmo = CosmologyPlanck()
redshiftsTable = (0.01, 0.1, 0.5, 1., 2., 5., 10.)

distance = DistanceComoving(cosmo, 600 * u"Mpc")
redshiftBeyondPeak = Redshift(3.)

redshiftSource = Redshift(2.)
redshiftObserver = Redshift(1.)

redshiftsBroadcast = Redshift.([0.5, 1., 1.5])
redshiftSI = Redshift(1.)


###################################################################################################
#                                          code execution                                         #
###################################################################################################


display(cosmo)
println()


heading("Distances (Mpc) from redshifts")
@printf("%8s %10s %10s %10s %10s %10s\n", "z", "d_C", "d_M", "d_A", "d_L", "d_LT")
for z ∈ redshiftsTable
	redshift = Redshift(z)
	dC = DistanceComoving(cosmo, redshift)
	dM = DistanceTransverseComoving(cosmo, redshift)
	dA = DistanceAngularDiameter(cosmo, redshift)
	dL = DistanceLuminosity(cosmo, redshift)
	dLT = DistanceLightTravel(cosmo, redshift)
	@printf("%8.2f %10.2f %10.2f %10.2f %10.2f %10.2f\n", z, ustrip(u"Mpc", dC.value), ustrip(u"Mpc", dM.value), ustrip(u"Mpc", dA.value), ustrip(u"Mpc", dL.value), ustrip(u"Mpc", dLT.value))
end

heading("A comoving distance of $(distance.value)")
println("  redshift            : ", Redshift(distance))
println("  scale factor        : ", ScaleFactor(distance))
println("  luminosity distance : ", DistanceLuminosity(distance))
println("  angular diameter    : ", distance |> DistanceAngularDiameter)
println("  light-travel        : ", distance |> DistanceLightTravel)
println("  back to comoving    : ", distance |> DistanceLuminosity |> DistanceComoving)


dA = DistanceAngularDiameter(cosmo, redshiftBeyondPeak)
heading("Angular-diameter distance beyond its maximum")
println("d_A(z = $(redshiftBeyondPeak.value)) = ", dA.value, " converts back to ", Redshift(dA), " (the near-side solution)")

dLT = DistanceLightTravel(cosmo, redshiftSource, redshiftObserver)
heading("Distance between two redshifts")
println("Light-travel distance from z = $(redshiftSource.value) to an observer at z = $(redshiftObserver.value): ", dLT.value)


heading("Broadcasting")
println("Comoving distances (Mpc) to z = ", [z.value for z ∈ redshiftsBroadcast], ": ", [ustrip(u"Mpc", d.value) for d ∈ DistanceComoving.(cosmo, redshiftsBroadcast)])


dSI = DistanceComoving(Cosmos.ɄnitSys, cosmo, redshiftSI)
heading("Plain numbers in S.I. units")
println("Comoving distance to z = $(redshiftSI.value), in metres: ", dSI.value)
println("and back to redshift: ", Redshift(DistanceComoving(cosmo, dSI.value)))
