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
