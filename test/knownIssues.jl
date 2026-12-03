# Known issues, recorded with `@test_broken` so that they are visible in the test summary without failing CI.
# When one of them is fixed, `@test_broken` reports an "Unexpected Pass": turn it into `@test`.
@testset "Known issues" begin
	cosmo = CosmologyPlanck()

	# the exported name is `DistanceTransverseComoving`, but the type is `DistanceComovingTransverse`
	@test_broken isdefined(Cosmos, :DistanceTransverseComoving)

	# `DistanceComovingTransverse` looks up `:comovingTransverse` (tables use `:transverseComoving`), and `Cosmology.transverse_comoving_dist` does not exist
	@test_broken Cosmos.DistanceComovingTransverse(cosmo, Redshift(1.)) isa Cosmos.DistanceComovingTransverse

	# constructors from `ScaleFactor` call `ScaleFactor(::ScaleFactor)` or reference an undefined `T`
	@test_broken DistanceComoving(cosmo, ScaleFactor(0.5)) isa DistanceComoving
	@test_broken DistanceComoving(ScaleFactor(0.5)) isa DistanceComoving
	@test_broken DistanceComoving(ScaleFactor(0.5), ScaleFactor(1.)) isa DistanceComoving
	@test_broken TimeLookback(cosmo, ScaleFactor(0.5)) isa TimeLookback

	# densities use an undefined `G` (Cosmonstants exports `NewtonianConstantOfGravitation`)
	@test_broken computeCriticalDensity(cosmo) isa Unitful.Quantity

	# forward conversions of `q(0) - q(z)` measures are negative, while their inverse tables are built from positive values
	@test_broken isapprox(Redshift(DistanceLuminosity(cosmo, Redshift(1.))).value, 1.; rtol = 1e-4)
	@test_broken isapprox(Redshift(DistanceLightTravel(cosmo, Redshift(1.))).value, 1.; rtol = 1e-4)
	@test_broken isapprox(Redshift(TimeConformal(cosmo, Redshift(1.))).value, 1.; rtol = 1e-4)
end
