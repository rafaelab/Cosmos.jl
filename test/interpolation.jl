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
@testset "Monotonic slopes" begin
	# monotonic in exact arithmetic: the evaluated cubic may decrease by rounding errors only
	isNonDecreasing(y) = all(≥(-4 * eps(maximum(abs, y))), diff(y))

	# steep step: the exact slopes of tanh(10x) overshoot on a coarse grid unless they are limited
	knots = collect(range(-1., 1.; length = 7))
	values = tanh.(10 .* knots)
	slopes = 10 ./ cosh.(10 .* knots) .^ 2
	limited = Cosmos._monotoneSlopes(knots, values, slopes)
	f = Cosmos.InterpolationHermite(knots, values, limited)
	@test isNonDecreasing(f.(range(-1., 1.; length = 2001)))
	@test all(≥(0), limited)
	@test slopes == 10 ./ cosh.(10 .* knots) .^ 2

	# slopes that need no limiting are left unchanged
	smoothKnots = collect(range(0., 1.; length = 11))
	@test Cosmos._monotoneSlopes(smoothKnots, exp.(smoothKnots), exp.(smoothKnots)) == exp.(smoothKnots)

	# non-finite and negative slopes are replaced by Steffen's slopes, and flat intervals stay flat
	limited = Cosmos._monotoneSlopes([0., 1., 2., 3.], [0., 1., 1., 2.], [NaN, -1., 0.5, Inf])
	@test all(isfinite, limited)
	@test limited[2] == limited[3] == 0.
	f = Cosmos.InterpolationHermite([0., 1., 2., 3.], [0., 1., 1., 2.], limited)
	@test isNonDecreasing(f.(range(0., 3.; length = 301)))

	# decreasing values have no monotonic slopes
	@test_throws ArgumentError Cosmos._monotoneSlopes([0., 1., 2.], [0., 1., 0.5], [1., 1., 1.])

	# repeated knots keep the first sample of each group
	@test Cosmos._strictlyIncreasing([0., 1., 1., 1., 2.], [10., 11., 12., 13., 14.], [1., 2., 3., 4., 5.]) == ([0., 1., 2.], [10., 11., 14.], [1., 2., 5.])
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Interpolation with units and range checks" begin
	f = Cosmos.InterpolationHermite([0., 1., 2.], [0., 1., 4.], [0., 2., 4.])
	w = Cosmos.UnitInterpolation(f, u"m")
	@test (w.lower, w.upper) == (0., 2.)
	@test w(1.5) == f(1.5)
	@test w(150.0u"cm") == f(1.5)
	@test_throws DomainError w(2.1)
	@test_throws DomainError w(-0.1u"m")
	@test_throws DomainError w(NaN)
end


# ----------------------------------------------------------------------------------------------- #
