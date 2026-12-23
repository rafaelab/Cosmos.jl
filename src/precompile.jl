# ----------------------------------------------------------------------------------------------- #
#
# compiles the common calls (Float64 models, both unit systems) when the package is precompiled, to reduce the latency of their first call
@setup_workload begin
	distances = (DistanceComoving, DistanceTransverseComoving, DistanceAngularDiameter, DistanceLuminosity, DistanceLightTravel)
	times = (TimeLookback, TimeConformal)
	expansionFunctions = (computeHubbleParameter, computeHubbleDistance, computeHubbleTime, computeAgeOfUniverse, computeComovingVolume, computeComovingVolumeElement)
	densityFunctions = (computeCriticalDensity, computeMatterDensity, computeRadiationDensity, computeCurvatureDensity, computeDarkEnergyDensity)

	@compile_workload begin
		cosmo = CosmologyPlanck()
		z = Redshift(1.)
		z0 = Redshift(0.5)
		for U ∈ (ɄnitSys, UnitSys)
			for family ∈ (distances, times), M ∈ family
				x = M(U, cosmo, z)
				M(U, cosmo, z, z0)
				M(U, cosmo, z, ConversionInterpolation())
				Redshift(x)
				Redshift(x, ConversionQuadrature())
				ScaleFactor(x)
				(first(family) === M ? last(family) : first(family))(x)
			end
			for f ∈ expansionFunctions
				f(U, cosmo, 1.)
			end
			getHubbleConstant(U, cosmo)
			computeAgeOfUniverse(U, cosmo)
			for f ∈ densityFunctions
				f(U, cosmo)
				f(U, cosmo, 1.)
			end
		end
		DistanceComoving(cosmo, 3e25)
		DistanceComoving(cosmo, 1000. * u"Mpc")
		TimeLookback(cosmo, 1e17)
		TimeLookback(cosmo, 1. * u"Gyr")
		show(IOBuffer(), cosmo)
		show(IOBuffer(), MIME"text/plain"(), cosmo)
	end
end


# ----------------------------------------------------------------------------------------------- #
