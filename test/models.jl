@testset "Einstein-de Sitter (analytic)" begin
	# flat, matter only: dC = 2 dH (1 - 1 / √(1 + z)), age = (2 / 3) tH (1 + z)^(-3/2)
	cosmo = CosmologicalModel(0.7, 1., 0., 0.)
	dH = computeHubbleDistance(cosmo)
	tH = computeHubbleTime(cosmo)
	@test isFlat(cosmo)
	for z ∈ (0.1, 1., 10.)
		@test isapprox(DistanceComoving(cosmo, Redshift(z)).value, 2 * dH * (1 - 1 / sqrt(1 + z)); rtol = 1e-6)
		@test isapprox(computeAgeOfUniverse(cosmo, z), (2 / 3) * tH * (1 + z) ^ (-3 / 2); rtol = 1e-6)
		@test isapprox(Redshift(DistanceComoving(cosmo, 2 * dH * (1 - 1 / sqrt(1 + z)))).value, z; rtol = 1e-5)
	end
end


@testset "Low-redshift limit" begin
	# dC → c z / H0 as z → 0
	cosmo = CosmologyPlanck()
	z = 1e-4
	@test isapprox(DistanceComoving(cosmo, Redshift(z)).value, z * computeHubbleDistance(cosmo); rtol = 1e-3)
end


@testset "Closed LCDM" begin
	cosmo = CosmologicalModel(0.69, 0.29, -0.06)
	@test isClosed(cosmo)
	@test cosmo.Ωk == -0.06
	for z ∈ (0.1, 1., 10.)
		@test isapprox(Redshift(DistanceComoving(cosmo, Redshift(z))).value, z; rtol = 1e-5)
	end
end


@testset "wCDM" begin
	cosmo = buildWCDMModel()
	@test ! hasCosmologicalConstant(cosmo)
	@test isCold(cosmo)
	@test getParametersEquationOfState(cosmo) === (-0.9, 0.1)
	for z ∈ (0.1, 1., 10.)
		@test isapprox(Redshift(DistanceComoving(cosmo, Redshift(z))).value, z; rtol = 1e-5)
	end
end
