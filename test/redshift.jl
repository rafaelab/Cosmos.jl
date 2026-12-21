# ----------------------------------------------------------------------------------------------- #
#
@testset "Redshift and scale factor: domain" begin
	@test_throws DomainError Redshift(-1.)
	@test_throws DomainError ScaleFactor(-0.5)
	@test_throws DomainError ScaleFactor(0.)
end


# ----------------------------------------------------------------------------------------------- #
#
@testset "Redshift and scale factor: conversions" begin
	# a = 1 / (1 + z), exact in binary floating point for z = 1
	@test Redshift(ScaleFactor(0.5)) == Redshift(1.)
	@test ScaleFactor(Redshift(1.)) == ScaleFactor(0.5)
	@test eltype(Redshift(ScaleFactor(0.5f0))) == Float32
	@test eltype(ScaleFactor(Redshift(1f0))) == Float32
end



# ----------------------------------------------------------------------------------------------- #
#
@testset "Redshift and scale factor: element types and promotion" begin
	@test Redshift{Float32}(Redshift(1.)) === Redshift(1f0)
	@test ScaleFactor{Float32}(ScaleFactor(0.5)) === ScaleFactor(0.5f0)
	@test convert(Redshift{Float32}, Redshift(1.)) === Redshift(1f0)

	# convert(T, z) would not return a T
	@test_throws MethodError convert(Float32, Redshift(1.))
	@test_throws MethodError convert(Float32, ScaleFactor(0.5))

	@test promote(Redshift(1f0), Redshift(2.)) === (Redshift(1.), Redshift(2.))
	@test promote(ScaleFactor(0.5f0), ScaleFactor(0.25)) === (ScaleFactor(0.5), ScaleFactor(0.25))
end


# ----------------------------------------------------------------------------------------------- #
