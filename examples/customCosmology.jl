using Cosmos
using Printf



flatΛCDM = CosmologicalModel(0.7, 0.3; Ωb = 0.05, Tcmb = 2.7255 * u"K", Nν = 3.04)
openΛCDM = CosmologicalModel(0.7, 0.3, 0.1; Ωb = 0.05, Tcmb = 2.7255 * u"K", Nν = 3.04)
closedΛCDM = CosmologicalModel(0.7, 0.3, -0.1; Ωb = 0.05, Tcmb = 2.7255 * u"K", Nν = 3.04)
w₀wₐCDM = CosmologicalModel(0.7, 0.3; darkEnergyModel = DarkEnergyCPL(-0.9, 0.1)),
dgpBrane = CosmologicalModel(0.7, 0.3; backgroundModel = BackgroundDGP()),
eds = CosmologicalModel(0.7, 1., 0., 0.)
flatΛCDM32 = CosmologicalModel{Float32}(0.7, 0.3)

models = (flatΛCDM, openΛCDM, closedΛCDM, w₀wₐCDM, dgpBrane, eds, flatΛCDM32)


for model ∈ models
	print(model)
	println("")
end


println("\nComparison of models")
@printf("%-32s %-8s %14s %7s %10s %13s %16s\n", "model", "geometry", "(w₀, wₐ)", "ΩΛ", "age (Gyr)", "d_L(1) (Mpc)", "H(1) (km/s/Mpc)")
for model ∈ models
	geometry = isFlat(model) ? "flat" : (isOpen(model) ? "open" : "closed")
	age = computeAgeOfUniverse(model)
	dL = DistanceLuminosity(model, Redshift(1.))
	H = computeHubbleParameter(model, 1.)
	(w0, wa) = getParametersEquationOfState(model)
	equationOfState = iszero(model.ΩΛ) ? "no dark energy" : @sprintf("(%.1f, %.1f)", w0, wa)
	@printf("%-8s %14s %7.4f %10.4f %13.2f %16.4f\n", geometry, equationOfState, model.ΩΛ, ustrip(u"Gyr", age), ustrip(u"Mpc", dL.value), ustrip(u"km/s/Mpc", H))
end


model32 = CosmologicalModel{Float32}(flat)
d32 = DistanceComoving(model32, Redshift(1f0))
println("\nComoving distance to z = 1 in a Float32 model: ", d32.value)
