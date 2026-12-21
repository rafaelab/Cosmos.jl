# ----------------------------------------------------------------------------------------------- #
#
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


# ----------------------------------------------------------------------------------------------- #
#
@testset "Properties derived from the cosmology" begin
	planck = CosmologyPlanck()
	openModel = CosmologicalModel(0.69, 0.29, 0.06)
	wcdm = CosmologicalModel(Cosmology.cosmology(h = 0.69, OmegaM = 0.29, w0 = -0.9, wa = 0.1))
	getEquationOfState(model) = model.wEOSΛ
	getCurvature(model) = model.Ωk

	@test fieldnames(typeof(planck)) == (:cosmology, :Ωb, :Tcmb, :Nν, :toRedshift)
	@test Set(propertynames(planck)) == Set((:cosmology, :Ωb, :Tcmb, :Nν, :toRedshift, :h, :ΩΛ, :Ωm, :Ωr, :Ωk, :wEOSΛ))
	for model ∈ (planck, openModel, wcdm), name ∈ propertynames(model)
		@test ! isnothing(getproperty(model, name))
	end

	@test (@inferred getEquationOfState(planck)) === (-1., 0.)
	@test (@inferred getEquationOfState(wcdm)) === (-0.9, 0.1)
	@test (@inferred getCurvature(planck)) === 0.
	@test (@inferred getCurvature(openModel)) == 0.06
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Element type of the model and of its cosmology" begin
	c64 = Cosmology.cosmology()
	models = (
		CosmologicalModel(0.7f0, 0.3f0) => Float32,
		CosmologicalModel(0.7f0, 0.3f0, 0.01f0) => Float32,
		CosmologicalModel(0.7f0, 0.3f0, 0f0, 1f-4) => Float32,
		CosmologicalModel(0.7f0, 0.3) => Float64,
		CosmologicalModel(1, 1) => Float64,
		CosmologicalModel(c64) => Float64,
		CosmologyPlanck(; T = Float32) => Float32,
		convert(Float32, CosmologyPlanck()) => Float32,
	)
	for (model, T) ∈ models
		@test eltype(model) == T
		@test eltype(model.cosmology) == T
		@test model.Ωb isa T
		@test model.wEOSΛ isa NTuple{2, T}
		@test eltype(DistanceComoving(model, Redshift(one(T)))) == T
	end

	@test_throws ArgumentError CosmologicalModel{typeof(c64), Float32}(c64)
	@test_throws ArgumentError CosmologyPlanck(; T = Real)
	@test_throws ArgumentError convert(AbstractFloat, CosmologyPlanck())
	@test CosmologicalModel{Cosmology.FlatLCDM, Float64}(c64) isa CosmologicalModel{typeof(c64), Float64}
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Check geometry" begin
	planck = CosmologyPlanck()
	@test isFlat(planck)
	@test ! isOpen(planck)
	@test ! isClosed(planck)
	@test isCold(planck)
	@test ! isWarm(planck)
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Type conversion and promotion" begin
	planckF64 = CosmologyPlanck()
	planckF32 = convert(Float32, planckF64)
	@test eltype(planckF32) == Float32
	@test eltype(planckF32.h) == Float32
	@test planckF32.cosmology isa Cosmology.FlatLCDM{Float32}
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Custom redshift samples are not mutated" begin
	zSamples = [5., 1., -2., 0.5, 0.]
	zCopy = copy(zSamples)
	CosmologicalModel(Cosmology.cosmology(); z = zSamples)
	@test zSamples == zCopy
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Display" begin
	str = sprint(show, CosmologyPlanck())
	@test occursin("CosmologicalModel{", str)
	@test occursin("shape: flat", str)
	@test length(split(str, '\n')[1]) < 120
end


# ----------------------------------------------------------------------------------------------- #
