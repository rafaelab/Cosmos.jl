@testset "Default cosmology and conversions" begin
	Cosmos.setDefaultCosmology(CosmologyPlanck())
	z = Redshift(0.5)
	dc = DistanceComoving(z)

	@test Cosmos.defaultCosmology() isa CosmologicalModel
	@test dc.cosmology === Cosmos.defaultCosmology()
	@test isapprox(Redshift(dc).value, z.value; rtol = 1e-5)
	@test_throws MethodError Cosmos.setDefaultCosmology(1.)
end


@testset "Round trips redshift → measure → redshift" begin
	cosmo = CosmologyPlanck()
	for z ∈ (1e-3, 0.1, 0.5, 1., 3., 30., 300., 3000.)
		@test isapprox(Redshift(DistanceComoving(cosmo, Redshift(z))).value, z; rtol = 1e-5)
		@test isapprox(Redshift(TimeLookback(cosmo, Redshift(z))).value, z; rtol = 1e-5)
	end

	# angular-diameter distance is only invertible below its maximum (z ≈ 1.6 for Planck)
	for z ∈ (1e-3, 0.1, 0.5, 1.)
		@test isapprox(Redshift(DistanceAngularDiameter(cosmo, Redshift(z))).value, z; rtol = 1e-4)
	end

	# close to the maximum, dz / d(dA) diverges and the inversion is less accurate
	@test isapprox(Redshift(DistanceAngularDiameter(cosmo, Redshift(1.4))).value, 1.4; rtol = 1e-3)
end


@testset "Angular-diameter distance" begin
	cosmo = CosmologyPlanck()
	dA = z -> DistanceAngularDiameter(cosmo, Redshift(z)).value
	dC = z -> DistanceComoving(cosmo, Redshift(z)).value

	# flat universe: dA = dC / (1 + z)
	for z ∈ (0.1, 1., 5.)
		@test isapprox(dA(z), dC(z) / (1 + z); rtol = 1e-10)
	end

	# limiting case: dA → 0 as z → 0
	@test isapprox(ustrip(u"Mpc", dA(0.)), 0.; atol = 1e-10)

	# above the maximum there is no inverse
	@test_throws DomainError Redshift(DistanceAngularDiameter(cosmo, 2000. * u"Mpc"))

	# beyond the maximum, the inverse returns the lower of the two redshifts
	zLow = Redshift(DistanceAngularDiameter(cosmo, Redshift(3.))).value
	@test zLow < 1.6
	@test isapprox(dA(zLow), dA(3.); rtol = 1e-4)
end


@testset "Etherington relation for all geometries" begin
	models = (
		CosmologyPlanck(),
		CosmologicalModel(0.69, 0.29, 0.06),
		CosmologicalModel(0.69, 0.29, -0.06),
		CosmologicalModel(Cosmology.cosmology(h = 0.69, OmegaM = 0.29, w0 = -0.9, wa = 0.1)),
	)
	for cosmo ∈ models, z ∈ (0.1, 1., 4.)
		# luminosity distances from a single redshift are negative (q(0) - q(z)), see comparison-CosmoCal.jl
		dL = -DistanceLuminosity(cosmo, Redshift(z)).value
		dA = DistanceAngularDiameter(cosmo, Redshift(z)).value
		@test isapprox(dL, (1 + z) ^ 2 * dA; rtol = 1e-8)
	end
end


@testset "Out-of-range inputs" begin
	cosmo = CosmologyPlanck()
	@test_throws DomainError Redshift(DistanceComoving(cosmo, 1e6 * u"Mpc"))
	@test_throws DomainError Redshift(TimeLookback(cosmo, 1e3 * u"Gyr"))
	@test_throws DomainError Redshift(-1.)
	@test_throws DomainError ScaleFactor(-0.5)
	@test_throws DomainError ScaleFactor(0.)
end


@testset "Element types and type stability" begin
	cosmo = CosmologyPlanck()
	d = DistanceComoving(cosmo, Redshift(1.))
	t = TimeLookback(cosmo, Redshift(1.))

	@test ! ismutable(d)
	@test isconcretetype(typeof(d))
	@test isconcretetype(typeof(t))
	@test eltype(d) == Float64
	@test (@inferred DistanceComoving(cosmo, Redshift(1.))) isa DistanceComoving{Float64}
	@test (@inferred Redshift(d)) isa Redshift{Float64}
	@test (@inferred TimeLookback(cosmo, Redshift(1.))) isa TimeLookback{Float64}
	@test (@allocated Redshift(d)) == 0

	cosmo32 = CosmologyPlanck(; T = Float32)
	d32 = DistanceComoving(cosmo32, Redshift(1f0))
	@test eltype(d32) == Float32
	@test eltype(Redshift(d32)) == Float32
	@test isapprox(ustrip(u"Mpc", d32.value), ustrip(u"Mpc", d.value); rtol = 1e-5)
end


@testset "Baryon density guard" begin
	cosmo = CosmologicalModel(0.69, 0.29)
	@test_throws ArgumentError computeBaryonDensity(cosmo)
end


@testset "Time conversion robustness" begin
	cosmo = CosmologyPlanck()
	tl = TimeLookback(cosmo, 1.0u"Gyr")
	@test isapprox(uconvert(u"Gyr", tl.value), 1.0 * u"Gyr"; rtol = 1e-12)

	tc = convert(TimeConformal{Float32}, TimeConformal(cosmo, Redshift(0.5)))
	@test eltype(tc) == Float32
end


@testset "Transverse comoving distance" begin
	@test isdefined(Cosmos, :DistanceTransverseComoving)

	# flat universe: dM = dC
	planck = CosmologyPlanck()
	for z ∈ (0.1, 1., 5.)
		dM = DistanceTransverseComoving(planck, Redshift(z)).value
		dC = DistanceComoving(planck, Redshift(z)).value
		@test isapprox(dM, dC; rtol = 1e-10)
	end

	# curved universes: agrees with Cosmology.jl and round-trips
	for cosmo ∈ (CosmologicalModel(0.69, 0.29, 0.06), CosmologicalModel(0.69, 0.29, -0.06)), z ∈ (0.1, 1., 4.)
		dM = DistanceTransverseComoving(cosmo, Redshift(z))
		@test isapprox(ustrip(u"Mpc", dM.value), ustrip(u"Mpc", Cosmology.comoving_transverse_dist(cosmo.cosmology, z)); rtol = 1e-10)
		@test isapprox(Redshift(dM).value, z; rtol = 1e-5)
	end
end


@testset "Constructors from ScaleFactor" begin
	cosmo = CosmologyPlanck()
	Cosmos.setDefaultCosmology(cosmo)
	a = ScaleFactor(0.5)
	z = Redshift(1.)

	@test DistanceComoving(cosmo, a).value == DistanceComoving(cosmo, z).value
	@test DistanceComoving(a).value == DistanceComoving(cosmo, z).value
	@test DistanceComoving(cosmo, a, ScaleFactor(1.)).value == DistanceComoving(cosmo, z, Redshift(0.)).value
	@test DistanceComoving(a, ScaleFactor(1.)).value == DistanceComoving(cosmo, z, Redshift(0.)).value
	@test TimeLookback(cosmo, a).value == TimeLookback(cosmo, z).value
	@test TimeLookback(a).value == TimeLookback(cosmo, z).value
	@test TimeLookback(cosmo, a, ScaleFactor(1.)).value == TimeLookback(cosmo, z, Redshift(0.)).value
	@test convert(DistanceComoving, a, cosmo) isa DistanceComoving{Float64}
end


@testset "Conversions between time measures" begin
	cosmo = CosmologyPlanck()
	tl = TimeLookback(cosmo, Redshift(1.))
	tc = TimeConformal(cosmo, Redshift(1.))

	@test convert(TimeConformal, tl) isa TimeConformal{Float64}
	@test isapprox(convert(TimeConformal, tl).value, tc.value; rtol = 1e-5)
	@test isapprox((tl |> TimeConformal).value, tc.value; rtol = 1e-5)
	@test eltype(convert(TimeConformal{Float32}, tl)) == Float32
end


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
