# ----------------------------------------------------------------------------------------------- #
#
@testset "Default cosmology and conversions" begin
	Cosmos.setDefaultCosmology(CosmologyPlanck())
	z = Redshift(0.5)
	dc = DistanceComoving(z)

	@test Cosmos.defaultCosmology() isa CosmologicalModel
	@test dc.cosmology === Cosmos.defaultCosmology()
	@test isapprox(Redshift(dc).value, z.value; rtol = 1e-5)
	@test_throws MethodError Cosmos.setDefaultCosmology(1.)
end


# ----------------------------------------------------------------------------------------------- #
