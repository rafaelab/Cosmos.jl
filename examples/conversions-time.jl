# Time measures in a flat ΛCDM model (Planck 2018): lookback and conformal lookback times, the age of the universe, and their inverses.
# Run from the root of the repository with `julia --project=. examples/time-conversions.jl`.

using Cosmos
using Printf



cosmo = CosmologyPlanck()
age = computeAgeOfUniverse(cosmo)
println("Age of the universe today: ", age)


# The lookback time t_L to z, and the age t(z) of the universe at z, computed by separate integrals, add up to the present age.
# The conformal lookback time Δη = ∫ dt / a, from the source to the observer, is η₀ - η(z), not the conformal time η(z) since the Big Bang; c Δη is the comoving distance.
println("\nTimes (Gyr) from redshifts")
@printf("%8s %10s %10s %14s %10s\n", "z", "t_L", "t(z)", "t_L + t(z)", "Δη")
for z ∈ (0.1, 0.5, 1., 2., 5., 10., 1000.)
	redshift = Redshift(z)
	tL = TimeLookback(cosmo, redshift)
	ageAtZ = computeAgeOfUniverse(cosmo, redshift)
	Δη = TimeConformal(cosmo, redshift)
	@printf("%8.1f %10.4f %10.4f %14.10f %10.4f\n", z, ustrip(u"Gyr", tL.value), ustrip(u"Gyr", ageAtZ), ustrip(u"Gyr", tL.value + ageAtZ), ustrip(u"Gyr", Δη.value))
end


# From a time to a redshift: the redshift of a source whose light left it 5 Gyr ago, or half the age of the universe ago.
t = TimeLookback(cosmo, 5u"Gyr")
println("\nLookback time of 5 Gyr        : ", Redshift(t), ", ", ScaleFactor(t))
println("Lookback time of half the age : ", Redshift(TimeLookback(cosmo, age / 2)))


# Measures also accept scale factors, and convert between each other through the redshift.
t = TimeLookback(cosmo, ScaleFactor(0.5))
println("\nLookback time to a = 0.5       : ", t)
println("Conformal lookback time        : ", TimeConformal(t))
println("Light-travel distance          : ", DistanceLightTravel(cosmo, Redshift(t)))


# Times between two redshifts, in the order (source, observer).
println("\nTime elapsed between z = 2 and z = 1: ", TimeLookback(cosmo, Redshift(2.), Redshift(1.)))


# With `Cosmos.ɄnitSys`, times are plain numbers in seconds (S.I.).
println("\nLookback time to z = 1, in seconds: ", TimeLookback(Cosmos.ɄnitSys, cosmo, Redshift(1.)).value)
println("Age of the universe, in seconds   : ", computeAgeOfUniverse(Cosmos.ɄnitSys, cosmo))
