# Time measures in a flat ΛCDM model (Planck 2018): lookback and conformal lookback times, the age of the universe, and their inverses.
# Run from the root of the repository with `julia --project=. examples/conversions-time.jl`.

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

redshiftsTable = (0.1, 0.5, 1., 2., 5., 10., 1000.)
lookbackTime = TimeLookback(cosmo, 5 * u"Gyr")
scaleFactor = ScaleFactor(0.5)

redshiftSource = Redshift(2.)
redshiftObserver = Redshift(1.)

redshiftSI = Redshift(1.)


###################################################################################################
#                                          code execution                                         #
###################################################################################################


age = computeAgeOfUniverse(cosmo)
heading("Age of the universe today")
println(age)

heading("Times (Gyr) from redshifts")
@printf("%8s %10s %10s %14s %10s\n", "z", "t_L", "t(z)", "t_L + t(z)", "Δη")
for z ∈ redshiftsTable
	redshift = Redshift(z)
	tL = TimeLookback(cosmo, redshift)
	ageAtZ = computeAgeOfUniverse(cosmo, redshift)
	Δη = TimeConformal(cosmo, redshift)
	@printf("%8.1f %10.4f %10.4f %14.10f %10.4f\n", z, ustrip(u"Gyr", tL.value), ustrip(u"Gyr", ageAtZ), ustrip(u"Gyr", tL.value + ageAtZ), ustrip(u"Gyr", Δη.value))
end

heading("From a time to a redshift")
println(rpad("Lookback time of $(lookbackTime.value)", 30), ": ", Redshift(lookbackTime), ", ", ScaleFactor(lookbackTime))
println("Lookback time of half the age : ", Redshift(TimeLookback(cosmo, age / 2)))

t = TimeLookback(cosmo, scaleFactor)
heading("Measures from a scale factor, a = $(scaleFactor.value)")
println("Lookback time                  : ", t)
println("Conformal lookback time        : ", TimeConformal(t))
println("Light-travel distance          : ", DistanceLightTravel(cosmo, Redshift(t)))

heading("Time between two redshifts")
println("Time elapsed between z = $(redshiftSource.value) and z = $(redshiftObserver.value): ", TimeLookback(cosmo, redshiftSource, redshiftObserver))

heading("Plain numbers in S.I. units")
println("Lookback time to z = $(redshiftSI.value), in seconds: ", TimeLookback(Cosmos.ɄnitSys, cosmo, redshiftSI).value)
println("Age of the universe, in seconds   : ", computeAgeOfUniverse(Cosmos.ɄnitSys, cosmo))
