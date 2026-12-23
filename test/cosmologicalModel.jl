# ----------------------------------------------------------------------------------------------- #
#
@testset "Check initialisation and property storage" begin
	cosmo1 = CosmologicalModel(0.69, 0.29)
	cosmo2 = CosmologicalModel(0.69, 0.29, 0., 0.06)

	@test cosmo1.h == 0.69
	@test cosmo1.Ωm == 0.29
	@test cosmo1.Ωk == 0.
	@test isapprox(cosmo1.Ωr, 8.778e-5; rtol = 1e-3)
	@test isapprox(cosmo1.ΩΛ, 1. - cosmo1.Ωm - cosmo1.Ωr; rtol = 1e-12)
	@test getParametersEquationOfState(cosmo1) == (-1., 0.)
	@test (cosmo1.Tcmb, cosmo1.Nν) == (2.7255, 3.04)
	@test cosmo2.h == 0.69
	@test cosmo2.Ωm == 0.29
	@test cosmo2.Ωk == 0.
	@test cosmo2.Ωr == 0.06
	@test isapprox(cosmo2.ΩΛ, 1. - cosmo2.Ωm - cosmo2.Ωr - cosmo2.Ωk; rtol = 1e-12)
	@test isnothing(cosmo2.Tcmb) && isnothing(cosmo2.Nν)

	# Tcmb and Nν are only accepted when Ωr is computed from them
	@test_throws MethodError CosmologicalModel(0.69, 0.29, 0., 0.06; Tcmb = 2.7255)
	@test_throws MethodError CosmologicalModel(0.69, 0.29, 0., 0.06; Nν = 3.04)

	# Planck 2018
	planck = CosmologyPlanck()
	@test (planck.h, planck.Ωm) == (0.6736, 0.3153)
	@test planck.Ωb == 0.02237 / 0.6736 ^ 2
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Invalid parameters" begin
	@test_throws DomainError CosmologicalModel(-0.69, 0.29)
	@test_throws DomainError CosmologicalModel(0.69, -0.29)
	@test_throws DomainError CosmologicalModel(0.69, 0.29, Inf)
	@test_throws DomainError CosmologicalModel(0.69, 0.29, 0., -1e-4)
	@test_throws DomainError CosmologicalModel(0.69, 0.29; Tcmb = -1.)
	@test_throws DomainError CosmologicalModel(0.69, 0.29; Nν = NaN)
	@test_throws DomainError CosmologicalModel(0.69, 0.29; Ωb = -0.01)
	@test_throws ArgumentError CosmologicalModel(0.69, 0.29; Ωb = 0.3)
	@test_throws DomainError Cosmos.computeRadiationDensityParameter(0., 2.7255, 3.04)
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Properties derived from the cosmology" begin
	planck = CosmologyPlanck()
	openModel = CosmologicalModel(0.69, 0.29, 0.06)
	wcdm = buildWCDMModel()
	getCurvature(model) = model.Ωk

	@test fieldnames(typeof(planck)) == (:h, :Ωm, :Ωk, :Ωr, :ΩΛ, :darkEnergyModel, :Ωb, :Tcmb, :Nν, :tables)

	@test (@inferred getParametersEquationOfState(planck)) === (-1., 0.)
	@test (@inferred getParametersEquationOfState(wcdm)) === (-0.9, 0.1)
	@test getParametersEquationOfState(Float32, DarkEnergyLambda()) === (-1f0, 0f0)
	@test getParametersEquationOfState(Float64, DarkEnergyCPL(-0.9, 0.1)) === (-0.9, 0.1)
	@test hasCosmologicalConstant(planck)
	@test ! hasCosmologicalConstant(wcdm)
	@test hasCosmologicalConstant(CosmologicalModel(0.69, 0.29; darkEnergyModel = DarkEnergyCPL(-1., 0.)))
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
	@test getfield(d, :cosmology) === planck
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Age of the Universe" begin
	for model ∈ (CosmologyPlanck(), CosmologicalModel(0.69, 0.29, 0.06), CosmologicalModel(0.7, 0.3, -0.05), CosmologicalModel{Float32}(CosmologyPlanck()))
		T = eltype(model)
		# the integral is computed in the element type of the model, over √a, while Cosmology.jl integrates over a (QuadGK, rtol = √eps): they agree to ~2e-12 in Float64
		@test isapprox(ustrip(u"Gyr", computeAgeOfUniverse(model)), ustrip(u"Gyr", Cosmology.age(referenceCosmology(model), 0.)); rtol = max(4 * eps(T), 1e-10))
		@test computeAgeOfUniverse(model) == computeAgeOfUniverse(model, zero(T))
		@test computeAgeOfUniverse(Cosmos.ɄnitSys, model) isa promote_type(T, Float64)
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Element type of the model" begin
	planck = CosmologyPlanck()
	models = (
		CosmologicalModel(0.7f0, 0.3f0) => Float32,
		CosmologicalModel(0.7f0, 0.3f0, 0.01f0) => Float32,
		CosmologicalModel(0.7f0, 0.3f0, 0f0, 1f-4) => Float32,
		CosmologicalModel(0.7f0, 0.3) => Float64,
		CosmologicalModel(1, 1) => Float64,
		CosmologicalModel(0.7f0, 0.3f0; darkEnergyModel = DarkEnergyCPL(-0.9, 0.1)) => Float64,
		CosmologicalModel{Float32}(0.7, 0.3) => Float32,
		CosmologicalModel{Float32}(planck) => Float32,
		CosmologicalModel{Float32}(buildWCDMModel()) => Float32,
	)
	for (model, T) ∈ models
		@test eltype(model) == T
		@test model.h isa T
		@test model.Ωr isa T
		@test getParametersEquationOfState(model) isa NTuple{2, T}
		@test eltype(DistanceComoving(model, Redshift(one(T)))) == T
	end

	@test_throws ArgumentError CosmologicalModel{Real}(0.7, 0.3)
	@test_throws ArgumentError CosmologicalModel{AbstractFloat}(planck)
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Geometry, dark matter and background traits" begin
	planck = CosmologyPlanck()
	@test isFlat(planck)
	@test ! isOpen(planck)
	@test ! isClosed(planck)
	@test isCold(planck)
	@test ! isWarm(planck)
	@test ! isHot(planck)
	@test getBackground(planck) === BackgroundFLRW()
	@test getDarkMatter(planck) === DarkMatterCold()

	openModel = CosmologicalModel(0.69, 0.29, 0.06)
	closedModel = CosmologicalModel(0.69, 0.29, -0.06)
	@test isOpen(openModel) && ! isFlat(openModel) && ! isClosed(openModel)
	@test isClosed(closedModel) && ! isFlat(closedModel) && ! isOpen(closedModel)
	@test getGeometry(planck) === UniverseGeometryFlat()
	@test getGeometry(openModel) === UniverseGeometryOpen()
	@test getGeometry(closedModel) === UniverseGeometryClosed()
	for model ∈ (planck, openModel, closedModel, buildWCDMModel())
		@test (@inferred isFlat(model)) + isOpen(model) + isClosed(model) == 1
	end

	# the kind of dark matter is a label, which does not change the expansion
	warm = CosmologicalModel(0.69, 0.29; darkMatterModel = DarkMatterWarm())
	hot = CosmologicalModel(0.69, 0.29; darkMatterModel = DarkMatterHot())
	@test isWarm(warm) && ! isCold(warm) && ! isHot(warm)
	@test isHot(hot) && ! isCold(hot) && ! isWarm(hot)
	@test getDarkMatter(warm) === DarkMatterWarm()
	cold = CosmologicalModel(0.69, 0.29)
	@test computeNormalisedHubbleParameter(warm, 2.) == computeNormalisedHubbleParameter(cold, 2.)
	@test DistanceComoving(hot, Redshift(1.)).value == DistanceComoving(cold, Redshift(1.)).value
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "DGP background" begin
	dgp = CosmologicalModel(0.69, 0.29; backgroundModel = BackgroundDGP())
	@test getBackground(dgp) === BackgroundDGP()
	@test dgp.ΩΛ == 0
	@test isapprox(computeNormalisedHubbleParameter(dgp, 0.), 1.; rtol = 1e-14)
	@test isapprox(Cosmos.computeScaledExpansionRate(dgp, 1.), 1.; rtol = 1e-14)
	@test isapprox(Redshift(DistanceComoving(dgp, Redshift(1.))).value, 1.; rtol = 1e-5)

	# open DGP
	dgpOpen = CosmologicalModel(0.69, 0.29, 0.05; backgroundModel = BackgroundDGP())
	@test isOpen(dgpOpen)
	@test isapprox(computeNormalisedHubbleParameter(dgpOpen, 0.), 1.; rtol = 1e-14)

	# √Ωrc from the closure relation
	@test Cosmos.computeCrossoverRoot(0.3, 0., 0.) == 0.35

	@test_throws ArgumentError CosmologicalModel(0.69, 0.29; backgroundModel = BackgroundDGP(), darkEnergyModel = DarkEnergyCPL(-0.9, 0.1))
	@test_throws DomainError CosmologicalModel(0.69, 0.8, 0.3, 0.; backgroundModel = BackgroundDGP())
	@test_throws DomainError CosmologicalModel(0.69, 0.1, 1., 0.; backgroundModel = BackgroundDGP())
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Change of element type" begin
	planckF64 = CosmologyPlanck()
	planckF32 = CosmologicalModel{Float32}(planckF64)
	@test eltype(planckF32) == Float32
	@test planckF32.h isa Float32
	@test (planckF32.Ωb, planckF32.Tcmb, planckF32.Nν) == Float32.((planckF64.Ωb, planckF64.Tcmb, planckF64.Nν))
	@test planckF32.ΩΛ == 1 - (planckF32.Ωr + (planckF32.Ωm + planckF32.Ωk))

	# the model itself is returned if its element type is unchanged
	@test CosmologicalModel{Float64}(planckF64) === planckF64
	@test convert(CosmologicalModel{Float64}, planckF64) === planckF64

	# untabulated by default, and the tables are recomputed in the new type with the same range
	@test planckF64.tables === nothing
	@test planckF32.tables === nothing
	@test CosmologicalModel(0.69, 0.29).tables === nothing
	tabulated64 = CosmologyPlanck(; tabulateData = true, tabulationRange = (-0.5, 100))
	tabulated32 = CosmologicalModel{Float32}(tabulated64)
	@test tabulated32.tables isa Cosmos.TablesModel{Float32}
	@test eltype(tabulated32.tables.χ.knots) == Float32
	@test (tabulated32.tables.zMin, tabulated32.tables.zMax) == (-0.5f0, 100f0)
	@test (tabulated64.tables.zMin, tabulated64.tables.zMax) == (-0.5, 100.)
	@test CosmologyPlanck(; tabulateData = true).tables.zMax == 10_000
	widened = CosmologicalModel{Float64}(planckF32)
	@test isapprox(computeAgeOfUniverse(widened), computeAgeOfUniverse(planckF64); rtol = 1e-6)
	for table ∈ (tabulated32.tables.χ, tabulated32.tables.τ)
		@test issorted(table.knots; lt = ≤)
		# the knots are redshifts, so the values may coincide in Float32 (lookback times close to the age)
		@test issorted(table.values)
		@test all(isfinite, table.slopes)
	end

	# traits and dark energy are kept
	wcdm32 = CosmologicalModel{Float32}(buildWCDMModel())
	@test getParametersEquationOfState(wcdm32) === (-0.9f0, 0.1f0)
	dgp32 = CosmologicalModel{Float32}(CosmologicalModel(0.69, 0.29; backgroundModel = BackgroundDGP(), darkMatterModel = DarkMatterHot()))
	@test getBackground(dgp32) === BackgroundDGP()
	@test isHot(dgp32)

	# the element type changes only through the constructor
	@test_throws MethodError convert(Float32, planckF64)
	@test_throws MethodError convert(typeof(planckF32), planckF64)
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Tabulation range" begin
	for range ∈ ((-1, 10), (-2, 10), (0.1, 10), (0, 0), (0, -1), (0, Inf), (NaN, 10))
		@test_throws DomainError CosmologyPlanck(; tabulateData = true, tabulationRange = range)
		@test_throws DomainError CosmologicalModel(0.69, 0.29; tabulateData = true, tabulationRange = range)
		# the range is validated only when tabulating
		@test CosmologyPlanck(; tabulationRange = range).tables === nothing
	end
	@test CosmologicalModel(0.69, 0.29; tabulateData = true, tabulationRange = (-0.9, 1e-3)).tables.zMin == -0.9
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "CMB temperature as a quantity" begin
	@test CosmologicalModel(0.69, 0.29; Tcmb = 2.7255u"K").Tcmb === 2.7255
	@test isapprox(CosmologicalModel(0.69, 0.29; Tcmb = 2725.5u"mK").Tcmb, 2.7255; rtol = 1e-15)
	@test CosmologicalModel(0.69f0, 0.29f0; Tcmb = 2.7255u"K").Tcmb isa Float32
	@test CosmologicalModel(0.69, 0.29; Tcmb = 2.7255u"K").Ωr == CosmologicalModel(0.69, 0.29; Tcmb = 2.7255).Ωr
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Display" begin
	str = sprint(show, CosmologyPlanck())
	@test occursin("CosmologicalModel{", str)
	@test occursin("w0 = -1.0", str)
	strPlain = sprint(show, MIME"text/plain"(), CosmologyPlanck())
	@test occursin("geometry: UniverseGeometryFlat", strPlain)
	@test occursin("background: BackgroundFLRW", strPlain)
end
