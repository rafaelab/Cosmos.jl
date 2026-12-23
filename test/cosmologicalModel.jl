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
	wcdm = buildWCDMModel()
	getEquationOfState(model) = model.wEOSΛ
	getCurvature(model) = model.Ωk

	@test fieldnames(typeof(planck)) == (:cosmology, :Ωb, :Tcmb, :Nν, :ageToday, :fromRedshift, :toRedshift)
	@test Set(propertynames(planck)) == Set((:cosmology, :Ωb, :Tcmb, :Nν, :ageToday, :fromRedshift, :toRedshift, :h, :ΩΛ, :Ωm, :Ωr, :Ωk, :wEOSΛ))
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
@testset "Mutable model with constant fields" begin
	planck = CosmologyPlanck()
	@test ismutable(planck)
	for name ∈ fieldnames(typeof(planck))
		@test isconst(typeof(planck), name)
	end
	@test_throws ErrorException planck.Ωb = 0.05

	# a measure holds a reference to the model, not a copy of its tables
	d = DistanceComoving(planck, Redshift(1.))
	@test sizeof(d) == 2 * sizeof(Ptr{Nothing})
	@test getfield(d, :cosmology) === planck
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Age of the Universe stored in the model" begin
	for model ∈ (CosmologyPlanck(), CosmologicalModel(0.69, 0.29, 0.06), CosmologicalModel(0.7, 0.3, -0.05), CosmologyPlanck(; T = Float32))
		T = eltype(model)
		@test model.ageToday isa T
		# Float64 integration in both cases
		@test isapprox(model.ageToday, ustrip(u"Gyr", Cosmology.age(referenceCosmology(model), 0.)); rtol = 4 * eps(T))
		# the present age has the same type as the age at a redshift, in double precision
		@test ageOfUniverse(model) isa typeof(ageOfUniverse(model, zero(T)))
		@test isapprox(ageOfUniverse(model), ageOfUniverse(model, zero(T)); rtol = 4 * eps(T))
		@test ageOfUniverse(Cosmos.ɄnitSys, model) isa promote_type(T, Float64)
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Element type of the model and of its cosmology" begin
	c64 = Cosmos.LCDMFlat(0.69, 0.3, 8.8e-5, 0.7 - 8.8e-5)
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
	@test CosmologicalModel{Float64, Cosmos.LCDMFlat}(c64) isa CosmologicalModel{Float64, typeof(c64)}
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
	@test planckF32.cosmology isa Cosmos.LCDMFlat{Float32}
	@test (planckF32.Ωb, planckF32.Tcmb, planckF32.Nν) == Float32.((planckF64.Ωb, planckF64.Tcmb, planckF64.Nν))
	@test convert(CosmologicalModel{Float32}, planckF64) isa CosmologicalModel{Float32}
	@test convert(typeof(planckF32), planckF64) isa typeof(planckF32)

	# the model itself is returned if its element type is unchanged
	@test CosmologicalModel{Float64}(planckF64) === planckF64
	@test convert(CosmologicalModel{Float64}, planckF64) === planckF64

	# custom redshift samples are kept
	zSamples = collect(range(0., 5.; length = 50))
	custom = CosmologicalModel(Cosmos.LCDMFlat(0.69, 0.3, 8.8e-5, 0.7 - 8.8e-5); z = zSamples)
	@test CosmologicalModel{Float32}(custom).toRedshift.redshiftSamples == Float32.(zSamples)

	# narrowing converts the tables, widening rebuilds them from the samples
	@test planckF32.ageToday == Float32(planckF64.ageToday)
	@test planckF32.fromRedshift.comoving.knots == Float32.(planckF64.fromRedshift.comoving.knots)
	# lookback times near the age of the Universe coincide in Float32, and are merged
	@test planckF32.toRedshift.lookback.interp.knots == unique(Float32.(planckF64.toRedshift.lookback.interp.knots))
	@test length(planckF32.toRedshift.lookback.interp.knots) < length(planckF64.toRedshift.lookback.interp.knots)
	widened = CosmologicalModel{Float64}(planckF32)
	@test widened.toRedshift.redshiftSamples == Float64.(planckF32.toRedshift.redshiftSamples)
	@test isapprox(widened.ageToday, planckF64.ageToday; rtol = 1e-6)
	for table ∈ (planckF32.toRedshift.comoving, planckF32.toRedshift.lookback)
		@test issorted(table.interp.knots; lt = ≤)
		@test issorted(table.interp.values; lt = ≤)
		@test all(isfinite, table.interp.slopes)
	end

	# convert(T, model) would not return a T
	@test_throws MethodError convert(Float32, planckF64)
	@test_throws ArgumentError convert(CosmologicalModel{Float64, Cosmos.LCDMOpen{Float64}}, planckF64)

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
@testset "Background cosmologies: conversion, promotion and geometry" begin
	c64 = Cosmos.LCDMFlat(0.69, 0.3, 8.8e-5, 0.7 - 8.8e-5)
	c32 = Cosmos._convertCosmology(Float32, c64)
	@test c32 isa Cosmos.LCDMFlat{Float32}
	@test c32.h == Float32(c64.h)
	@test eltype(c32) == Float32
	@test_throws ArgumentError Cosmos.LCDMFlat{Real}(0.7, 0.3, 0., 0.7)
	@test Cosmos.getGeometry(c64) === Cosmos.GeometryFlat()
	@test Cosmos.getGeometry(Cosmos.LCDMOpen{Float64}) === Cosmos.GeometryOpen()
	@test Cosmos.getGeometry(Cosmos.WCDMClosed(0.7, 0.3, -0.05, 1e-4, 0.75, -1., 0.)) === Cosmos.GeometryClosed()
	for model ∈ (CosmologyPlanck(), CosmologicalModel(0.69, 0.29, 0.06), CosmologicalModel(0.69, 0.29, -0.06), buildWCDMModel())
		@test (@inferred Cosmos.getGeometry(model)) === Cosmos.getGeometry(model.cosmology)
		@test isFlat(model) + isOpen(model) + isClosed(model) == 1
	end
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
	CosmologicalModel(Cosmos.LCDMFlat(0.69, 0.3, 8.8e-5, 0.7 - 8.8e-5); z = zSamples)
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
