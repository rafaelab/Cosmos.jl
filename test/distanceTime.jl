# ----------------------------------------------------------------------------------------------- #
#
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


# ----------------------------------------------------------------------------------------------- #
#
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


# ----------------------------------------------------------------------------------------------- #
#
@testset "Etherington relation for all geometries" begin
	models = (
		CosmologyPlanck(),
		CosmologicalModel(0.69, 0.29, 0.06),
		CosmologicalModel(0.69, 0.29, -0.06),
		buildWCDMModel(),
	)
	for cosmo ∈ models, z ∈ (0.1, 1., 4.)
		dL = DistanceLuminosity(cosmo, Redshift(z)).value
		dA = DistanceAngularDiameter(cosmo, Redshift(z)).value
		@test isapprox(dL, (1 + z) ^ 2 * dA; rtol = 1e-8)
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Out-of-range inputs" begin
	cosmo = CosmologyPlanck()
	@test_throws DomainError Redshift(DistanceComoving(cosmo, 1e6 * u"Mpc"))
	@test_throws DomainError Redshift(TimeLookback(cosmo, 1e3 * u"Gyr"))
end


# ----------------------------------------------------------------------------------------------- #
#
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
	# only conversions on tables are free of allocations; untabulated models integrate with QuadGK
	dTab = DistanceComoving(CosmologyPlanck(; tabulateData = true), Redshift(1.))
	Redshift(dTab)
	@test (@allocated Redshift(dTab)) == 0

	cosmo32 = CosmologicalModel{Float32}(CosmologyPlanck())
	d32 = DistanceComoving(cosmo32, Redshift(1f0))
	@test eltype(d32) == Float32
	@test eltype(Redshift(d32)) == Float32
	@test isapprox(ustrip(u"Mpc", d32.value), ustrip(u"Mpc", d.value); rtol = 1e-5)
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Time conversion robustness" begin
	cosmo = CosmologyPlanck()
	tl = TimeLookback(cosmo, 1.0u"Gyr")
	@test isapprox(uconvert(u"Gyr", tl.value), 1.0 * u"Gyr"; rtol = 1e-12)

	tc = TimeConformal{Float32}(TimeConformal(cosmo, Redshift(0.5)))
	@test eltype(tc) == Float32
end


# ----------------------------------------------------------------------------------------------- #
#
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
		@test isapprox(ustrip(u"Mpc", dM.value), ustrip(u"Mpc", Cosmology.comoving_transverse_dist(referenceCosmology(cosmo), z)); rtol = 1e-10)
		@test isapprox(Redshift(dM).value, z; rtol = 1e-5)
	end
end


# ----------------------------------------------------------------------------------------------- #
#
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
	@test DistanceComoving(cosmo, a) isa DistanceComoving{Float64}
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Conversions between time measures" begin
	cosmo = CosmologyPlanck()
	tl = TimeLookback(cosmo, Redshift(1.))
	tc = TimeConformal(cosmo, Redshift(1.))

	@test TimeConformal(tl) isa TimeConformal{Float64}
	@test isapprox(TimeConformal(tl).value, tc.value; rtol = 1e-5)
	@test isapprox((tl |> TimeConformal).value, tc.value; rtol = 1e-5)
	@test eltype(TimeConformal{Float32}(tl)) == Float32
end



# ----------------------------------------------------------------------------------------------- #
#
@testset "Sign convention: source, observer" begin
	measures = (DistanceComoving, DistanceTransverseComoving, DistanceAngularDiameter, DistanceLuminosity, DistanceLightTravel, TimeLookback, TimeConformal)
	models = (CosmologyPlanck(), CosmologicalModel(0.69, 0.29, 0.06), CosmologicalModel(0.69, 0.29, -0.06))
	for cosmo ∈ models, M ∈ measures
		for z ∈ (0.1, 1., 4.)
			x = M(cosmo, Redshift(z)).value
			@test x > zero(x)
			@test M(cosmo, Redshift(z), Redshift(0.)).value == x
			@test isapprox(M(cosmo, ScaleFactor(1 / (1 + z)), ScaleFactor(1.)).value, x; rtol = 1e-12)
		end

		# a source at a lower redshift than the observer gives a negative value, and equal redshifts give zero
		x = M(cosmo, Redshift(0.5), Redshift(1.)).value
		@test x < zero(x)
		@test iszero(M(cosmo, Redshift(0.7), Redshift(0.7)).value)
	end

	# measures that are integrals between the two redshifts are antisymmetric
	for cosmo ∈ models, M ∈ (DistanceComoving, DistanceTransverseComoving, DistanceLightTravel, TimeLookback, TimeConformal)
		@test isapprox(M(cosmo, Redshift(2.), Redshift(0.5)).value, -M(cosmo, Redshift(0.5), Redshift(2.)).value; rtol = 1e-10)
	end

	# and additive; the tolerance is that of the integrals of Cosmology.jl (QuadGK, rtol = √eps by default)
	planck = first(models)
	for M ∈ (DistanceComoving, DistanceLightTravel, TimeLookback, TimeConformal)
		@test isapprox(M(planck, Redshift(2.), Redshift(0.5)).value, M(planck, Redshift(2.)).value - M(planck, Redshift(0.5)).value; rtol = 1e-8)
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Round trips for all measures" begin
	cosmo = CosmologyPlanck()
	for M ∈ (DistanceComoving, DistanceTransverseComoving, DistanceLuminosity, DistanceLightTravel, TimeLookback, TimeConformal), z ∈ (1e-3, 0.1, 1., 10., 1000.)
		@test isapprox(Redshift(M(cosmo, Redshift(z))).value, z; rtol = 1e-4)
		@test isapprox(Redshift(M(Cosmos.ɄnitSys, cosmo, Redshift(z))).value, z; rtol = 1e-4)
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Luminosity distance for an observer at z0 ≠ 0" begin
	models = (CosmologyPlanck(), CosmologicalModel(0.69, 0.29, 0.06), CosmologicalModel(0.69, 0.29, -0.06))
	for cosmo ∈ models, (z, z0) ∈ ((1., 0.5), (3., 1.), (0.2, 0.1))
		dL = DistanceLuminosity(cosmo, Redshift(z), Redshift(z0)).value
		dA = DistanceAngularDiameter(cosmo, Redshift(z), Redshift(z0)).value
		dM = DistanceTransverseComoving(cosmo, Redshift(z), Redshift(z0)).value

		# reciprocity: dL = (1 + z_rel)² dA, with the relative redshift 1 + z_rel = (1 + z) / (1 + z0)
		@test isapprox(dL, ((1 + z) / (1 + z0)) ^ 2 * dA; rtol = 1e-12)
		@test isapprox(dA, dM / (1 + z); rtol = 1e-12)
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Unit systems of the measures" begin
	cosmo = CosmologyPlanck()
	Cosmos.setDefaultCosmology(cosmo)
	ɄnitSys, UnitSys = Cosmos.ɄnitSys, Cosmos.UnitSys
	cases = ((DistanceComoving, u"m"), (DistanceTransverseComoving, u"m"), (DistanceAngularDiameter, u"m"), (DistanceLuminosity, u"m"), (DistanceLightTravel, u"m"), (TimeLookback, u"s"), (TimeConformal, u"s"))
	for (M, unitSI) ∈ cases
		x = M(cosmo, Redshift(1.))
		xU = M(ɄnitSys, cosmo, Redshift(1.))
		@test Cosmos.getUnitSystem(x) === UnitSys
		@test Cosmos.getUnitSystem(xU) === ɄnitSys
		@test xU.value isa Float64
		@test M(UnitSys, cosmo, Redshift(1.)).value === x.value
		@test isapprox(xU.value, ustrip(unitSI, x.value); rtol = 1e-14)
		@test isapprox(M(ɄnitSys, cosmo, Redshift(1.), Redshift(0.5)).value, ustrip(unitSI, M(cosmo, Redshift(1.), Redshift(0.5)).value); rtol = 1e-14)

		# a plain number is an S.I. value
		@test M(cosmo, xU.value).value === xU.value
		@test isapprox(M(cosmo, xU.value * unitSI).value, x.value; rtol = 1e-14)
		@test isapprox(Redshift(xU).value, Redshift(x).value; rtol = 1e-12)

		# default cosmology and scale factors
		@test M(ɄnitSys, Redshift(1.)).value == xU.value
		@test M(ɄnitSys, cosmo, ScaleFactor(0.5)).value == xU.value
	end

	# conversions between measures keep the unit system
	@test Cosmos.getUnitSystem(DistanceComoving(cosmo, Redshift(1.)) |> DistanceLuminosity) === UnitSys
	@test Cosmos.getUnitSystem(DistanceComoving(ɄnitSys, cosmo, Redshift(1.)) |> DistanceLuminosity) === ɄnitSys
	@test Cosmos.getUnitSystem(TimeLookback(ɄnitSys, cosmo, Redshift(1.)) |> TimeConformal) === ɄnitSys
	@test Cosmos.getUnitSystem(DistanceLuminosity{Float32}(DistanceComoving(ɄnitSys, cosmo, Redshift(1.)))) === ɄnitSys

	# element types
	cosmo32 = CosmologicalModel{Float32}(CosmologyPlanck())
	@test DistanceComoving(ɄnitSys, cosmo32, Redshift(1f0)).value isa Float32
	@test TimeConformal(cosmo32, 1f17).value isa Float32

	# type stability and allocations of the unitless path
	@test (@inferred DistanceComoving(ɄnitSys, cosmo, Redshift(1.))) isa DistanceComoving{Float64}
	@test (@inferred TimeLookback(ɄnitSys, cosmo, Redshift(1.))) isa TimeLookback{Float64}
	dU = DistanceComoving(ɄnitSys, cosmo, Redshift(1.))
	@test (@inferred Redshift(dU)) isa Redshift{Float64}
	countAllocations(d) = @allocated Redshift(d)
	dUTab = DistanceComoving(ɄnitSys, CosmologyPlanck(; tabulateData = true), Redshift(1.))
	countAllocations(dUTab)
	@test countAllocations(dUTab) == 0

	# quantities of the wrong dimension are rejected
	@test_throws MethodError DistanceComoving(cosmo, 1u"s")
	@test_throws MethodError TimeLookback(cosmo, 1u"m")
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Change of element type of measures" begin
	cosmo = CosmologyPlanck()
	cosmo32 = CosmologicalModel{Float32}(cosmo)
	d64 = DistanceComoving(cosmo, Redshift(1.))
	d32 = DistanceComoving(cosmo32, Redshift(1f0))

	# change of element type, with the model
	@test DistanceComoving{Float32}(d64) isa DistanceComoving{Float32}
	@test DistanceComoving{Float32}(d64).value === Float32(d64.value)
	@test eltype(DistanceComoving{Float32}(d64).cosmology) == Float32
	@test eltype(DistanceLuminosity{Float32}(d64)) == Float32

	# nothing is rebuilt if the element type is unchanged
	@test DistanceComoving{Float64}(d64).cosmology === cosmo
	@test DistanceComoving(d64) === d64

	# measures change only through explicit constructors: there is no conversion or promotion
	@test_throws MethodError convert(Float32, d64)
	@test_throws MethodError convert(DistanceComoving{Float32}, d64)
	@test_throws ErrorException promote(d32, d64)

	# the observer is stored, and conversions require a present-day observer
	d = DistanceComoving(cosmo, Redshift(1.), Redshift(0.5))
	@test d.observer == 0.5
	@test d64.observer == 0
	@test_throws ArgumentError Redshift(d)
	@test_throws ArgumentError DistanceLuminosity(d)
	@test_throws DomainError DistanceComoving{Float64}(cosmo, 1., -1.)
end


###################################################################################################
#                                       conversion methods                                        #
###################################################################################################


const _measuresAll = (DistanceComoving, DistanceTransverseComoving, DistanceAngularDiameter, DistanceLuminosity, DistanceLightTravel, TimeLookback, TimeConformal)
const _modelsAll = (
	CosmologyPlanck(),
	CosmologicalModel(0.69, 0.29, 0.06),
	CosmologicalModel(0.69, 0.29, -0.06),
	buildWCDMModel(),
)
# the same models with tables: interpolation instead of quadrature
const _modelsTabulated = (
	CosmologyPlanck(; tabulateData = true),
	CosmologicalModel(0.69, 0.29, 0.06; tabulateData = true),
	CosmologicalModel(0.69, 0.29, -0.06; tabulateData = true),
	buildWCDMModel(; tabulateData = true),
)


# ----------------------------------------------------------------------------------------------- #
#
@testset "Conversion methods: measures from redshifts" begin
	ɄnitSys = Cosmos.ɄnitSys
	for (cosmo, cosmoTab) ∈ zip(_modelsAll, _modelsTabulated), M ∈ _measuresAll
		# the tolerances are about twice the largest errors measured with the default samples (interpolation vs quadrature)
		for z ∈ (1e-3, 0.03, 0.5, 1., 4., 100., 3000.)
			x = M(cosmo, Redshift(z))
			xU = M(ɄnitSys, cosmo, Redshift(z))
			@test isapprox(M(cosmoTab, Redshift(z)).value, x.value; rtol = 1e-7)
			@test isapprox(M(ɄnitSys, cosmoTab, Redshift(z)).value, xU.value; rtol = 1e-7)
		end

		# a source and an observer, in either order; differences of interpolated values
		for (z, z0) ∈ ((1., 0.5), (0.5, 1.), (300., 3.))
			x = M(ɄnitSys, cosmo, Redshift(z), Redshift(z0)).value
			@test isapprox(M(ɄnitSys, cosmoTab, Redshift(z), Redshift(z0)).value, x; rtol = 1e-6)
		end
		@test M(cosmoTab, ScaleFactor(0.5)).value == M(cosmoTab, Redshift(1.)).value
		@test M(cosmo, ScaleFactor(0.5)).value == M(cosmo, Redshift(1.)).value
	end

	# the lookback time between two redshifts is a single integral, consistent with the difference of two lookback times
	planck = first(_modelsAll)
	planckTab = first(_modelsTabulated)
	for (z, z0) ∈ ((2., 0.5), (1., 0.9))
		@test isapprox(TimeLookback(ɄnitSys, planck, Redshift(z), Redshift(z0)).value, TimeLookback(ɄnitSys, planck, Redshift(z)).value - TimeLookback(ɄnitSys, planck, Redshift(z0)).value; rtol = 1e-12)
	end
	@test isapprox(TimeLookback(planck, Redshift(1.)).value, Cosmology.lookback_time(referenceCosmology(planck), 1.); rtol = 1e-12)

	# redshifts outside the tables throw only for tabulated models
	@test_throws DomainError DistanceComoving(planckTab, Redshift(2e4))
	@test_throws DomainError DistanceComoving(planckTab, Redshift(1.), Redshift(2e4))
	@test_throws DomainError TimeLookback(planckTab, Redshift(-0.95))
	@test DistanceComoving(planck, Redshift(2e4)).value > DistanceComoving(planck, Redshift(1e4)).value
	@test TimeLookback(planck, Redshift(-0.95)).value < zero(TimeLookback(planck, Redshift(-0.95)).value)

	# a wider tabulation range covers them
	planckWide = CosmologyPlanck(; tabulateData = true, tabulationRange = (-0.96, 3e4))
	@test isapprox(DistanceComoving(planckWide, Redshift(2e4)).value, DistanceComoving(planck, Redshift(2e4)).value; rtol = 1e-6)
	@test isapprox(TimeLookback(planckWide, Redshift(-0.95)).value, TimeLookback(planck, Redshift(-0.95)).value; rtol = 1e-6)
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Conversion methods: redshifts from measures" begin
	ɄnitSys = Cosmos.ɄnitSys
	for (cosmo, cosmoTab) ∈ zip(_modelsAll, _modelsTabulated), M ∈ _measuresAll
		# below the maximum of the angular-diameter distance (z ≈ 1.6), where the inverse is well conditioned
		redshifts = M === DistanceAngularDiameter ? (1e-3, 0.1, 0.5, 1.) : (1e-3, 0.03, 0.5, 1., 4., 100., 3000., 9000.)
		for z ∈ redshifts, U ∈ (Cosmos.UnitSys, ɄnitSys)
			xTab = M(U, cosmoTab, Redshift(z))
			# measured errors: ≤ 2.2e-6 (luminosity distance, lookback time) and ≤ 1e-6 (angular-diameter distance, z ≤ 1)
			@test isapprox(Redshift(xTab).value, z; rtol = 5e-6)
			# Newton's method converges to the integrals; measured errors ≤ 5e-10 (lookback time at z ≈ 9000)
			x = M(U, cosmo, Redshift(z))
			@test isapprox(Redshift(x).value, z; rtol = 1e-9)
			@test isapprox(ScaleFactor(x).value, 1 / (1 + z); rtol = 1e-9)
		end
	end

	planck = first(_modelsAll)
	planckTab = first(_modelsTabulated)

	# negative measures belong to negative redshifts, which the inversion does not return
	for z ∈ (-0.1, -0.3)
		dL = DistanceLuminosity(planck, Redshift(z))
		@test dL.value < zero(dL.value)
		@test_throws DomainError Redshift(dL)
		@test_throws DomainError Redshift(DistanceLuminosity(planckTab, dL.value))
	end

	# close to the maximum of the angular-diameter distance, the inverse is ill-conditioned, and Newton's method is much more accurate
	@test isapprox(Redshift(DistanceAngularDiameter(ɄnitSys, planckTab, Redshift(1.55))).value, 1.55; rtol = 1e-2)
	@test isapprox(Redshift(DistanceAngularDiameter(ɄnitSys, planck, Redshift(1.55))).value, 1.55; rtol = 1e-9)

	# beyond the maximum, Newton's method stays on the branch below it
	dA = DistanceAngularDiameter(ɄnitSys, planck, Redshift(3.))
	zLow = Redshift(dA).value
	@test zLow < 1.6
	@test isapprox(DistanceAngularDiameter(ɄnitSys, planck, Redshift(zLow)).value, dA.value; rtol = 1e-12)
	@test isapprox(Redshift(DistanceAngularDiameter(ɄnitSys, planckTab, Redshift(3.))).value, zLow; rtol = 1e-5)

	# conversions between measures follow the model
	d = DistanceComoving(planck, Redshift(1.))
	dTab = DistanceComoving(planckTab, Redshift(1.))
	@test isapprox(DistanceLuminosity(d).value, DistanceLuminosity(planck, Redshift(1.)).value; rtol = 1e-12)
	@test isapprox(DistanceLuminosity(dTab).value, DistanceLuminosity(planck, Redshift(1.)).value; rtol = 1e-6)
	@test DistanceLuminosity{Float32}(d) isa DistanceLuminosity{Float32}
	@test isapprox(TimeConformal(TimeLookback(planck, Redshift(2.))).value, TimeConformal(planck, Redshift(2.)).value; rtol = 1e-12)

	# Float32 models, where the inverse is well conditioned
	planck32 = CosmologicalModel{Float32}(CosmologyPlanck())
	planckTab32 = CosmologicalModel{Float32}(planckTab)
	for M ∈ _measuresAll, z ∈ (0.1f0, 1f0, 10f0)
		(M === DistanceAngularDiameter && z > 1) && continue
		x = M(planck32, Redshift(z))
		xTab = M(planckTab32, Redshift(z))
		@test Redshift(x) isa Redshift{Float32}
		@test Redshift(xTab) isa Redshift{Float32}
		@test isapprox(Redshift(x).value, z; rtol = 1e-5)
		@test isapprox(Redshift(xTab).value, z; rtol = 1e-5)
	end
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Conversion methods: type stability and allocations" begin
	ɄnitSys = Cosmos.ɄnitSys
	planck = CosmologyPlanck()
	planck32 = CosmologicalModel{Float32}(CosmologyPlanck())
	planckTab = CosmologyPlanck(; tabulateData = true)
	planckTab32 = CosmologicalModel{Float32}(planckTab)
	z = Redshift(1.)
	for M ∈ _measuresAll
		@test (@inferred M(planckTab, z)) isa M{Float64}
		@test (@inferred M(ɄnitSys, planckTab, z, Redshift(0.5))) isa M{Float64}
		@test (@inferred M(planckTab32, Redshift(1f0))) isa M{Float32}
		@test (@inferred Redshift(M(ɄnitSys, planckTab, Redshift(0.5)))) isa Redshift{Float64}
		x = M(ɄnitSys, planck, Redshift(0.5))
		@test (@inferred Redshift(x)) isa Redshift{Float64}
		@test (@inferred Redshift(M(planck32, Redshift(1f0)))) isa Redshift{Float32}
	end

	# conversions on tables do not allocate
	forward(::Type{M}, cosmo, z) where {M} = @allocated M(Cosmos.ɄnitSys, cosmo, z)
	inverse(x) = @allocated Redshift(x)
	for M ∈ _measuresAll
		forward(M, planckTab, z)
		@test forward(M, planckTab, z) == 0
		x = M(ɄnitSys, planckTab, z)
		inverse(x)
		@test inverse(x) == 0
	end
end


# ----------------------------------------------------------------------------------------------- #
