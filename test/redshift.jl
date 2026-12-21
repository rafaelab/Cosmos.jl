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
