# Known issues, recorded with `@test_broken` so that they are visible in the test summary without failing CI.
# When one of them is fixed, `@test_broken` reports an "Unexpected Pass": turn it into `@test`.
@testset "Known issues" begin
	cosmo = CosmologyPlanck()

	# forward conversions of `q(0) - q(z)` measures are negative, while their inverse tables are built from positive values
	@test_broken isapprox(Redshift(DistanceLuminosity(cosmo, Redshift(1.))).value, 1.; rtol = 1e-4)
	@test_broken isapprox(Redshift(DistanceLightTravel(cosmo, Redshift(1.))).value, 1.; rtol = 1e-4)
	@test_broken isapprox(Redshift(TimeConformal(cosmo, Redshift(1.))).value, 1.; rtol = 1e-4)
end
