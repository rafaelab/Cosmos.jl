# ----------------------------------------------------------------------------------------------- #
#
@testset "Cosmology functions" begin
	# Define a sample cosmological model
	Tcmb = 2.7255
	h = 0.69
	Ωk = 0.0
	Ωm = 0.29
	Nν = 3.04
	model = CosmologicalModel(h, Ωm, Ωk; Nν = Nν, Tcmb = Tcmb)

	@testset "Hubble Parameter Functions" begin
		@test computeNormalisedHubbleParameter(model, 0.0) ≈ 1.0
		@test computeHubbleParameter(model, 0.0) ≈ getHubbleConstant(model)
		@test computeHubbleDistance(model) > 0.0 * u"Mpc"
		@test computeHubbleTime(model) > 0.0 * u"Gyr"
	end

	@testset "Scale Factor" begin
		@test ScaleFactor(Redshift(0.0)).value ≈ 1.0
		@test ScaleFactor(Redshift(1.0)).value ≈ 0.5
	end

	@testset "Age of Universe" begin
		@test computeAgeOfUniverse(model) > 0.0 * u"Gyr"
		@test computeAgeOfUniverse(model, 0.0) ≈ computeAgeOfUniverse(model)
	end

	@testset "Comoving Volume and Element" begin
		@test computeComovingVolume(model, 1.0) > 0.0 * u"Mpc^3"
		@test computeComovingVolumeElement(model, 1.0) > 0.0 * u"Mpc^3"
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Background functions: Redshift and ScaleFactor arguments" begin
	model = CosmologyPlanck()
	z = 1.
	functions = (computeNormalisedHubbleParameter, computeHubbleParameter, computeHubbleDistance, computeHubbleTime, computeAgeOfUniverse, computeComovingVolume, computeComovingVolumeElement)
	for f ∈ functions
		@test f(model, Redshift(z)) == f(model, z)
		@test f(model, ScaleFactor(1 / (1 + z))) == f(model, z)
	end
end



# ----------------------------------------------------------------------------------------------- #
#
@testset "Unit systems shared with Cosmonstants" begin
	@test Cosmos.ɄnitSys === Cosmos.Cosmonstants.ɄnitSys
	@test Cosmos.UnitSys === Cosmos.Cosmonstants.UnitSys
end



# ----------------------------------------------------------------------------------------------- #
#
@testset "Background functions: unit systems" begin
	model = CosmologyPlanck()
	ɄnitSys, UnitSys = Cosmos.ɄnitSys, Cosmos.UnitSys
	z = 1.
	cases = (
		(computeHubbleParameter, (z, ), u"s^-1", u"km/s/Mpc"),
		(computeHubbleDistance, (z, ), u"m", u"Mpc"),
		(computeHubbleDistance, (), u"m", u"Mpc"),
		(computeHubbleTime, (z, ), u"s", u"Gyr"),
		(computeHubbleTime, (), u"s", u"Gyr"),
		(computeAgeOfUniverse, (z, ), u"s", u"Gyr"),
		(computeAgeOfUniverse, (), u"s", u"Gyr"),
		(computeComovingVolume, (z, ), u"m^3", u"Gpc^3"),
		(computeComovingVolumeElement, (z, ), u"m^3", u"Gpc^3"),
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

	for f ∈ (computeHubbleParameter, computeHubbleDistance, computeHubbleTime, computeAgeOfUniverse, computeComovingVolume, computeComovingVolumeElement)
		@test f(ɄnitSys, model, Redshift(z)) == f(ɄnitSys, model, z)
		@test f(ɄnitSys, model, ScaleFactor(1 / (1 + z))) == f(ɄnitSys, model, z)
	end

	# H₀ = 100 h km s⁻¹ Mpc⁻¹
	@test getHubbleConstant(ɄnitSys, model) === computeHubbleParameter(ɄnitSys, model, 0.)
	@test isapprox(getHubbleConstant(ɄnitSys, model), 100 * model.h * 1e3 / ustrip(u"m", 1. * u"Mpc"); rtol = 1e-14)
end


# ----------------------------------------------------------------------------------------------- #
