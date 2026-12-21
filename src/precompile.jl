# ----------------------------------------------------------------------------------------------- #
#
# compiles the common calls (Float64 models, both unit systems) when the package is precompiled, to reduce the latency of their first call
@setup_workload begin
	distances = (DistanceComoving, DistanceTransverseComoving, DistanceAngularDiameter, DistanceLuminosity, DistanceLightTravel)
	times = (TimeLookback, TimeConformal)
	backgroundFunctions = (hubbleParameter, hubbleDistance, hubbleTime, ageOfUniverse, comovingVolume, comovingVolumeElement, comovingElement)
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
				convert(first(family) === M ? last(family) : first(family), x)
			end
			for f ∈ backgroundFunctions
				f(U, cosmo, 1.)
			end
			hubbleConstant(U, cosmo)
			ageOfUniverse(U, cosmo)
			for f ∈ densityFunctions
				f(U, cosmo; z = 1.)
			end
		end
		DistanceComoving(cosmo, 3e25)
		DistanceComoving(cosmo, 1000. * u"Mpc")
		TimeLookback(cosmo, 1e17)
		TimeLookback(cosmo, 1. * u"Gyr")
		show(IOBuffer(), cosmo)
	end
end


# ----------------------------------------------------------------------------------------------- #
