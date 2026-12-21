# Comparison with Ned Wright's CosmoCalc:
#   https://www.astro.ucla.edu/~wright/CosmoCalc.html
#
# Sign convention: the single-redshift constructors `DistanceX(cosmo, z)` call the conversions with `(0, z)`.
# The comoving and angular-diameter distances follow Cosmology.jl's (observer, source) order and are positive.
# The light-travel and luminosity distances are differences `q(0) - q(z)` and are therefore negative.
#
# CosmoCalc quotes 4-5 significant digits; volumes only 3 decimals.
const rtolCosmoCalc = 1e-3
const rtolCosmoCalcVolume = 2e-3


# Set h = 0.69, Omega_m = 0.29, Omega_lambda = 0.71
@testset "Comparison with CosmoCalc - FlatLCDM" begin
	cosmo = CosmologyPlanck()

	z1 = 0.1
	z2 = 1.0
	dlt1 = (1.321e9 * u"yr" |> u"s") * SpeedOfLightInVacuum |> u"Mpc"
	dlt2 = (7.868e9 * u"yr" |> u"s") * SpeedOfLightInVacuum |> u"Mpc"
	dc1 = 424.8 * u"Mpc"
	dc2 = 3371.6 * u"Mpc"
	dl1 = 467.3 * u"Mpc"
	dl2 = 6743.1 * u"Mpc"
	da1 = 386.2 * u"Mpc"
	da2 = 1685.8 * u"Mpc"
	cv1 = 0.321 * u"Gpc ^ 3"
	cv2 = 160.543 * u"Gpc ^ 3"
	age0 = 13.787 * u"Gyr"
	age1 = 12.466 * u"Gyr"
	age2 = 5.918 * u"Gyr"

	@test isapprox(DistanceLightTravel(cosmo, Redshift(z1)).value, -dlt1; rtol = rtolCosmoCalc)
	@test isapprox(DistanceLightTravel(cosmo, Redshift(z2)).value, -dlt2; rtol = rtolCosmoCalc)
	@test isapprox(DistanceComoving(cosmo, Redshift(z1)).value, dc1; rtol = rtolCosmoCalc)
	@test isapprox(DistanceComoving(cosmo, Redshift(z2)).value, dc2; rtol = rtolCosmoCalc)
	@test isapprox(DistanceLuminosity(cosmo, Redshift(z1)).value, -dl1; rtol = rtolCosmoCalc)
	@test isapprox(DistanceLuminosity(cosmo, Redshift(z2)).value, -dl2; rtol = rtolCosmoCalc)
	@test isapprox(DistanceAngularDiameter(cosmo, Redshift(z1)).value, da1; rtol = rtolCosmoCalc)
	@test isapprox(DistanceAngularDiameter(cosmo, Redshift(z2)).value, da2; rtol = rtolCosmoCalc)
	@test isapprox(comovingVolume(cosmo, z1), cv1; rtol = rtolCosmoCalcVolume)
	@test isapprox(comovingVolume(cosmo, z2), cv2; rtol = rtolCosmoCalcVolume)
	@test isapprox(ageOfUniverse(cosmo), age0; rtol = rtolCosmoCalc)
	@test isapprox(ageOfUniverse(cosmo, z1), age1; rtol = rtolCosmoCalc)
	@test isapprox(ageOfUniverse(cosmo, z2), age2; rtol = rtolCosmoCalc)
end


# Set h = 0.69, Omega_m = 0.29, Omega_lambda = 0.65, Omega_k = 0.06
@testset "Comparison with CosmoCalc - OpenLCDM" begin
	cosmo = CosmologicalModel(0.69, 0.29, 0.06)

	z1 = 0.1
	z2 = 1.0
	dc1 = 423.6 * u"Mpc"
	dc2 = 3311.9 * u"Mpc"
	da1 = 385.1 * u"Mpc"
	da2 = 1665.6 * u"Mpc"
	# luminosity distances from the Etherington relation dL = (1 + z)² dA (the previously transcribed values were inconsistent with it)
	dl1 = (1 + z1) ^ 2 * da1
	dl2 = (1 + z2) ^ 2 * da2
	cv1 = 0.318 * u"Gpc ^ 3"
	cv2 = 153.223 * u"Gpc ^ 3"
	age0 = 13.527 * u"Gyr"
	age1 = 12.209 * u"Gyr"
	age2 = 5.784 * u"Gyr"

	@test isOpen(cosmo)
	@test isapprox(DistanceComoving(cosmo, Redshift(z1)).value, dc1; rtol = rtolCosmoCalc)
	@test isapprox(DistanceComoving(cosmo, Redshift(z2)).value, dc2; rtol = rtolCosmoCalc)
	@test isapprox(DistanceLuminosity(cosmo, Redshift(z1)).value, -dl1; rtol = rtolCosmoCalc)
	@test isapprox(DistanceLuminosity(cosmo, Redshift(z2)).value, -dl2; rtol = rtolCosmoCalc)
	@test isapprox(DistanceAngularDiameter(cosmo, Redshift(z1)).value, da1; rtol = rtolCosmoCalc)
	@test isapprox(DistanceAngularDiameter(cosmo, Redshift(z2)).value, da2; rtol = rtolCosmoCalc)
	@test isapprox(comovingVolume(cosmo, z1), cv1; rtol = rtolCosmoCalcVolume)
	@test isapprox(comovingVolume(cosmo, z2), cv2; rtol = rtolCosmoCalcVolume)
	@test isapprox(ageOfUniverse(cosmo), age0; rtol = rtolCosmoCalc)
	@test isapprox(ageOfUniverse(cosmo, z1), age1; rtol = rtolCosmoCalc)
	@test isapprox(ageOfUniverse(cosmo, z2), age2; rtol = rtolCosmoCalc)
end
