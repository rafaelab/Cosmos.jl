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
		CosmologicalModel{Float32}(CosmologyPlanck()) => Float32,
		CosmologicalModel{Float32}(c64) => Float32,
	)
	for (model, T) ∈ models
		@test eltype(model) == T
		@test model.h isa T
		@test model.Ωb isa T
		@test model.wEOSΛ isa NTuple{2, T}
		@test eltype(DistanceComoving(model, Redshift(one(T)))) == T
	end

	@test_throws ArgumentError CosmologicalModel{Float32, typeof(c64)}(c64)
	@test_throws ArgumentError CosmologyPlanck(; T = Real)
	@test_throws ArgumentError CosmologicalModel{AbstractFloat}(CosmologyPlanck())
	@test_throws ArgumentError CosmologicalModel{Real}(c64)
	@test CosmologicalModel{Float64, Cosmology.FlatLCDM}(c64) isa CosmologicalModel{Float64, typeof(c64)}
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
	planckF32 = CosmologicalModel{Float32}(planckF64)
	@test eltype(planckF32) == Float32
	@test planckF32.h isa Float32
	@test planckF32.cosmology isa Cosmology.FlatLCDM{Float32}
	@test (planckF32.Ωb, planckF32.Tcmb, planckF32.Nν) == Float32.((planckF64.Ωb, planckF64.Tcmb, planckF64.Nν))
	@test convert(CosmologicalModel{Float32}, planckF64) isa CosmologicalModel{Float32}
	@test convert(typeof(planckF32), planckF64) isa typeof(planckF32)

	# the model itself is returned if its element type is unchanged
	@test CosmologicalModel{Float64}(planckF64) === planckF64
	@test convert(CosmologicalModel{Float64}, planckF64) === planckF64

	# custom redshift samples are kept
	zSamples = collect(range(0., 5.; length = 50))
	custom = CosmologicalModel(Cosmology.cosmology(); z = zSamples)
	@test CosmologicalModel{Float32}(custom).toRedshift.redshiftSamples == Float32.(zSamples)

	# convert(T, model) would not return a T
	@test_throws MethodError convert(Float32, planckF64)
	@test_throws ArgumentError convert(CosmologicalModel{Float64, Cosmology.OpenLCDM{Float64}}, planckF64)

	# promotion, only between cosmologies of the same type
	promoted = promote(planckF32, planckF64)
	@test eltype.(promoted) == (Float64, Float64)
	@test typeof(promoted[1]) == typeof(planckF64)
	@test promoted[2] === planckF64
	@test all(model -> eltype(model) == Float64, [planckF32, planckF64])
	@test_throws ErrorException promote(planckF64, CosmologicalModel(0.69, 0.29, 0.06))
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "No methods of Base functions for the types of Cosmology.jl" begin
	c64 = Cosmology.cosmology()
	c32 = Cosmos._convertCosmology(Float32, c64)
	@test c32 isa Cosmology.FlatLCDM{Float32}
	@test c32.h == Float32(c64.h)
	@test Cosmos._elementType(c32) == Float32
	@test_throws MethodError convert(Float32, c64)
	@test promote_rule(typeof(c32), typeof(c64)) === Union{}
	@test eltype(c64) === Any
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "CMB temperature as a quantity" begin
	@test CosmologicalModel(0.69, 0.29; Tcmb = 2.7255u"K").Tcmb === 2.7255
	@test isapprox(CosmologicalModel(0.69, 0.29; Tcmb = 2725.5u"mK").Tcmb, 2.7255; rtol = 1e-15)
	@test CosmologicalModel(0.69f0, 0.29f0; Tcmb = 2.7255u"K").Tcmb isa Float32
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
