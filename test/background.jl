# ----------------------------------------------------------------------------------------------- #
#
@testset "Cosmology functions" begin
	# Define a sample cosmological model
	Tcmb = 2.7255
	h = 0.69
	ΩΛ = 0.7099
	Ωk = 0.0
	Ωm = 0.29
	Ωr = 1.0 - ΩΛ - Ωk - Ωm
	Nν = 3.04
	cosmo = Cosmology.cosmology(; h = h, OmegaM = Ωm, OmegaK = Ωk, OmegaR = Ωr)
	model = CosmologicalModel(cosmo; Nν = Nν, Tcmb = Tcmb)

	@testset "Hubble Parameter Functions" begin
		@test scalingFunctionHubbleParameter(model, 0.0) ≈ 1.0
		@test hubbleParameter(model, 0.0) ≈ hubbleConstant(model)
		@test hubbleDistance(model) > 0.0 * u"Mpc"
		@test hubbleTime(model) > 0.0 * u"Gyr"
	end

	@testset "Scale Factor" begin
		@test scaleFactor(model, 0.0) ≈ 1.0
		@test scaleFactor(1.0) ≈ 0.5
	end

	@testset "Age of Universe" begin
		@test ageOfUniverse(model) > 0.0 * u"Gyr"
		@test ageOfUniverse(model, 0.0) ≈ ageOfUniverse(model)
	end

	@testset "Comoving Volume and Element" begin
		@test comovingVolume(model, 1.0) > 0.0 * u"Mpc^3"
		@test comovingVolumeElement(model, 1.0) > 0.0 * u"Mpc^3"
		@test comovingElement(model, 1.0) > 0.0 * u"Mpc"
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Background functions: Redshift and ScaleFactor arguments" begin
	model = CosmologyPlanck()
	z = 1.
	functions = (scalingFunctionHubbleParameter, hubbleParameter, hubbleDistance, hubbleTime, ageOfUniverse, comovingVolume, comovingVolumeElement, comovingElement)
	for f ∈ functions
		@test f(model, Redshift(z)) == f(model, z)
		@test f(model, ScaleFactor(1 / (1 + z))) == f(model, z)
	end
end



# ----------------------------------------------------------------------------------------------- #
#
@testset "Background functions: unit systems" begin
	model = CosmologyPlanck()
	ɄnitSys, UnitSys = Cosmos.ɄnitSys, Cosmos.UnitSys
	z = 1.
	cases = (
		(hubbleParameter, (z, ), u"s^-1", u"km/s/Mpc"),
		(hubbleDistance, (z, ), u"m", u"Mpc"),
		(hubbleDistance, (), u"m", u"Mpc"),
		(hubbleTime, (z, ), u"s", u"Gyr"),
		(hubbleTime, (), u"s", u"Gyr"),
		(ageOfUniverse, (z, ), u"s", u"Gyr"),
		(ageOfUniverse, (), u"s", u"Gyr"),
		(comovingVolume, (z, ), u"m^3", u"Gpc^3"),
		(comovingVolumeElement, (z, ), u"m^3", u"Gpc^3"),
		(comovingElement, (z, ), u"m", u"Mpc"),
	)
	for (f, args, unitSI, unitDefault) ∈ cases
		x = f(model, args...)
		xU = f(ɄnitSys, model, args...)
		@test f(UnitSys, model, args...) === x
		@test unit(x) == unitDefault
		@test xU isa Float64
		@test isapprox(xU, ustrip(unitSI, x); rtol = 1e-14)
		@test (@inferred f(ɄnitSys, model, args...)) isa Float64
	end

	for f ∈ (hubbleParameter, hubbleDistance, hubbleTime, ageOfUniverse, comovingVolume, comovingVolumeElement, comovingElement)
		@test f(ɄnitSys, model, Redshift(z)) == f(ɄnitSys, model, z)
		@test f(ɄnitSys, model, ScaleFactor(1 / (1 + z))) == f(ɄnitSys, model, z)
	end

	# H₀ = 100 h km s⁻¹ Mpc⁻¹
	@test hubbleConstant(ɄnitSys, model) === hubbleParameter(ɄnitSys, model, 0.)
	@test isapprox(hubbleConstant(ɄnitSys, model), 100 * model.h * 1e3 / ustrip(u"m", 1. * u"Mpc"); rtol = 1e-14)
end


# ----------------------------------------------------------------------------------------------- #
