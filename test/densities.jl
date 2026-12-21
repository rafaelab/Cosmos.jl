# ----------------------------------------------------------------------------------------------- #
#
@testset "Densities" begin
	cosmo = CosmologyPlanck()
	ρc = computeCriticalDensity(cosmo)

	# ρc = 3 H₀² / 8πG = 1.87834 × 10⁻²⁶ h² kg m⁻³ (PDG)
	@test isapprox(ustrip(u"kg/m^3", ρc) / cosmo.h ^ 2, 1.87834e-26; rtol = 1e-4)
	@test isapprox(computeMatterDensity(cosmo), cosmo.Ωm * ρc; rtol = 1e-12)
	@test isapprox(computeDarkEnergyDensity(cosmo), cosmo.ΩΛ * ρc; rtol = 1e-12)
	@test isapprox(computeRadiationDensity(cosmo), cosmo.Ωr * ρc; rtol = 1e-12)
	@test isapprox(computeBaryonDensity(cosmo), cosmo.Ωb * ρc; rtol = 1e-12)
	@test computeCurvatureDensity(cosmo) == 0. * ρc

	# ρc(z) = ρc(0) E²(z)
	@test isapprox(computeCriticalDensity(cosmo; z = 1.), ρc * scalingFunctionHubbleParameter(cosmo, 1.) ^ 2; rtol = 1e-10)
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Baryon density guard" begin
	cosmo = CosmologicalModel(0.69, 0.29)
	@test_throws ArgumentError computeBaryonDensity(cosmo)
end



# ----------------------------------------------------------------------------------------------- #
#
@testset "Densities: unit systems" begin
	cosmo = CosmologyPlanck()
	ɄnitSys, UnitSys = Cosmos.ɄnitSys, Cosmos.UnitSys
	functions = (computeCriticalDensity, computeMatterDensity, computeRadiationDensity, computeCurvatureDensity, computeDarkEnergyDensity, computeBaryonDensity)
	for f ∈ functions, z ∈ (0., 1.)
		ρ = f(cosmo; z = z)
		ρU = f(ɄnitSys, cosmo; z = z)
		@test f(UnitSys, cosmo; z = z) === ρ
		@test ρU isa Float64
		@test isapprox(ρU, ustrip(u"kg/m^3", ρ); rtol = 1e-12)
	end
	@test_throws ArgumentError computeBaryonDensity(ɄnitSys, CosmologicalModel(0.69, 0.29))
end


# ----------------------------------------------------------------------------------------------- #
