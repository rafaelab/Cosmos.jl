using Cosmos
using Unitful



cosmo = CosmologicalModel(0.68, 0.3, 0.01, 8e-5; Ωb = 0.048, Nν = 3.1)

println("Custom model summary")
println(cosmo)
println("Matter density: ", computeMatterDensity(cosmo))
println("Baryon density: ", computeBaryonDensity(cosmo))
