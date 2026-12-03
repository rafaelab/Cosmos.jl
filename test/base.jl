@testset "Check initialisation and property storage" begin
	cosmo1 = CosmologyPlanck()
	cosmo2 = CosmologicalModel(0.69, 0.29, 0., 0.06)

	@test cosmo1.h == 0.69
	@test cosmo1.Ωm == 0.29
	@test cosmo1.Ωk == 0.
	@test isapprox(cosmo1.Ωr, 8.778e-5; rtol = 1e-3)
	@test isapprox(cosmo1.ΩΛ, 1. - cosmo1.Ωm - cosmo1.Ωr; rtol = 1e-12)
	@test cosmo1.wEOSΛ == (-1., 0.)
	@test cosmo2.h == 0.69
	@test cosmo2.Ωm == 0.29
	@test cosmo2.Ωk == 0.
	@test cosmo2.Ωr == 0.06
	@test isapprox(cosmo2.ΩΛ, 1. - cosmo2.Ωm - cosmo2.Ωr - cosmo2.Ωk; rtol = 1e-12)
end


@testset "Check geometry" begin
	planck = CosmologyPlanck()
	@test isFlat(planck)
	@test ! isOpen(planck)
	@test ! isClosed(planck)
	@test isCold(planck)
	@test ! isWarm(planck)
end


@testset "Type conversion and promotion" begin
	planckF64 = CosmologyPlanck()
	planckF32 = convert(Float32, planckF64)
	@test eltype(planckF32) == Float32
	@test eltype(planckF32.h) == Float32
	@test planckF32.cosmology isa Cosmology.FlatLCDM{Float32}
end


@testset "Custom redshift samples are not mutated" begin
	zSamples = [5., 1., -2., 0.5, 0.]
	zCopy = copy(zSamples)
	CosmologicalModel(Cosmology.cosmology(); z = zSamples)
	@test zSamples == zCopy
end


@testset "Display" begin
	str = sprint(show, CosmologyPlanck())
	@test occursin("CosmologicalModel{", str)
	@test occursin("shape: flat", str)
	@test length(split(str, '\n')[1]) < 120
end
