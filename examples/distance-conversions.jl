using Cosmos
using Unitful

cosmo = CosmologyPlanck()
distance = DistanceComoving(cosmo, 600. * u"Mpc")
redshift = distance |> Redshift
scale = redshift |> ScaleFactor
luminosity = convert(DistanceLuminosity, distance)

println("Planck distance conversions for z=$(redshift.value)")
println("  Comoving   : $(distance.value)")
println("  Scale factor: $(scale.value)")
println("  Luminosity  : $(luminosity.value)")

# the same distance as a plain number in S.I. units (metres)
distanceSI = DistanceComoving(Cosmos.ɄnitSys, cosmo, redshift)
println("  Comoving (m): $(distanceSI.value)")
