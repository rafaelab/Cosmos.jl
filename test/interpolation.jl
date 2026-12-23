# ----------------------------------------------------------------------------------------------- #
#
@testset "Cubic Hermite interpolation" begin
	# a cubic with its exact slopes is reproduced exactly (up to rounding), on irregular knots
	p(x) = x ^ 3 - 2x + 1
	p′(x) = 3x ^ 2 - 2
	knots = [-1., -0.3, 0.2, 1.1, 2.]
	f = Cosmos.InterpolationHermite(knots, p.(knots), p′.(knots))
	for x ∈ range(-1., 2.; length = 61)
		@test isapprox(f(x), p(x); atol = 1e-14)
	end
	@test f.(knots) == p.(knots)

	# element type
	f32 = Cosmos.InterpolationHermite(Float32.(knots), Float32.(p.(knots)), Float32.(p′.(knots)))
	@test (@inferred f32(0.5f0)) isa Float32
	evaluate(f, x) = @allocated f(x)
	evaluate(f, 0.5)
	@test evaluate(f, 0.5) == 0

	# invalid tables
	@test_throws ArgumentError Cosmos.InterpolationHermite([0.], [0.], [0.])
	@test_throws DimensionMismatch Cosmos.InterpolationHermite([0., 1.], [0., 1., 2.], [1., 1.])
	@test_throws ArgumentError Cosmos.InterpolationHermite([0., 1., 1.], [0., 1., 2.], [1., 1., 1.])
	@test_throws ArgumentError Cosmos.InterpolationHermite([0., NaN], [0., 1.], [1., 1.])
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Strictly increasing knots" begin
	# repeated knots keep the first sample of each group
	@test Cosmos._strictlyIncreasing([0., 1., 1., 1., 2.], [10., 11., 12., 13., 14.], [1., 2., 3., 4., 5.]) == ([0., 1., 2.], [10., 11., 14.], [1., 2., 5.])
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Tables: range checks" begin
	tables = CosmologyPlanck(; tabulateData = true, tabulationRange = (0, 2)).tables
	for key ∈ (Val(:comoving), Val(:lookback))
		table = Cosmos._getTable(tables, key)
		@test Cosmos._tabulatedAt(tables, key, 1.) == table(log(2.))
		@test Cosmos._tabulatedAt(tables, key, 0.) == 0.
		@test Cosmos._tabulatedAt(tables, key, 2.) == table(log(3.))
		@test_throws DomainError Cosmos._tabulatedAt(tables, key, 2.1)
		@test_throws DomainError Cosmos._tabulatedAt(tables, key, -0.1)
		@test_throws DomainError Cosmos._tabulatedAt(tables, key, NaN)
	end
	@test (tables.zMin, tables.zMax) == (0., 2.)
end
