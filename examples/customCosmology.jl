# Building cosmological models: curvature, radiation, baryons, dark energy, background and precision.
# Run from the root of the repository with `julia --project=. examples/customCosmology.jl`.

using Cosmos
using Printf


###################################################################################################
#                                      function declarations                                      #
###################################################################################################


# prints a bold section title
heading(text) = printstyled("\n", text, "\n"; bold = true, color = :cyan)


###################################################################################################
#                                         analysis options                                        #
###################################################################################################


flatΛCDM = CosmologicalModel(0.7, 0.3; Ωb = 0.05, Tcmb = 2.7255 * u"K", Nν = 3.04)
openΛCDM = CosmologicalModel(0.7, 0.3, 0.1; Ωb = 0.05, Tcmb = 2.7255 * u"K", Nν = 3.04)
closedΛCDM = CosmologicalModel(0.7, 0.3, -0.1; Ωb = 0.05, Tcmb = 2.7255 * u"K", Nν = 3.04)
w₀wₐCDM = CosmologicalModel(0.7, 0.3; darkEnergyModel = DarkEnergyCPL(-0.9, 0.1))
dgpBrane = CosmologicalModel(0.7, 0.3; backgroundModel = BackgroundDGP())
eds = CosmologicalModel(0.7, 1., 0., 0.)
flatΛCDM32 = CosmologicalModel{Float32}(0.7, 0.3)

# named models; `CosmologicalModel(h, Ωm, Ωk, Ωr)` takes Ωr directly, and then stores no CMB temperature or number of neutrino species
models = [
	"flat ΛCDM" => flatΛCDM,
	"open ΛCDM, Ωk = 0.1" => openΛCDM,
	"closed ΛCDM, Ωk = -0.1" => closedΛCDM,
	"w₀wₐCDM, w = -0.9 + 0.1 (1 - a)" => w₀wₐCDM,
	"DGP braneworld" => dgpBrane,
	"Einstein-de Sitter" => eds,
	"flat ΛCDM in Float32" => flatΛCDM32,
]

# redshift of the luminosity distance and of the expansion rate in the comparison
redshiftComparison = 1.

# redshift of the matter density
redshiftDensity = 1.


###################################################################################################
#                                          code execution                                         #
###################################################################################################


heading("Flat ΛCDM")
display(flatΛCDM)
println()


# The densities of the model, today and at a redshift (critical density ρ_c ∝ H², matter ∝ (1 + z)³).
heading("Densities of the flat ΛCDM model (kg m⁻³)")
println("  critical today      : ", computeCriticalDensity(flatΛCDM))
println("  matter today        : ", computeMatterDensity(flatΛCDM))
println("  baryons today       : ", computeBaryonDensity(flatΛCDM))
println("  radiation today     : ", computeRadiationDensity(flatΛCDM))
println("  dark energy today   : ", computeDarkEnergyDensity(flatΛCDM))
println(rpad("  matter at z = $(redshiftDensity)", 22), ": ", computeMatterDensity(flatΛCDM, redshiftDensity), " ($((1 + redshiftDensity) ^ 3) times today's)")


# The geometry follows from the sign of Ωk, and is a type parameter of the model.
# ΩΛ follows from the closure relation of the background (it is 0 in the DGP model, which accelerates without dark energy).
heading("Comparison of models")
printstyled(@sprintf("%-32s %-8s %14s %7s %10s %13s %16s\n", "model", "geometry", "(w₀, wₐ)", "ΩΛ", "age (Gyr)", "d_L(1) (Mpc)", "H(1) (km/s/Mpc)"); bold = true)
for (name, model) ∈ models
	geometry = isFlat(model) ? "flat" : (isOpen(model) ? "open" : "closed")
	age = computeAgeOfUniverse(model)
	dL = DistanceLuminosity(model, Redshift(redshiftComparison))
	H = computeHubbleParameter(model, redshiftComparison)
	(w0, wa) = getParametersEquationOfState(model)
	equationOfState = iszero(model.ΩΛ) ? "no dark energy" : @sprintf("(%.1f, %.1f)", w0, wa)
	@printf("%-32s %-8s %14s %7.4f %10.4f %13.2f %16.4f\n", name, geometry, equationOfState, model.ΩΛ, ustrip(u"Gyr", age), ustrip(u"Mpc", dL.value), ustrip(u"km/s/Mpc", H))
end


# The element type of a model propagates to its measures, and `CosmologicalModel{T}(model)` changes it.
model32 = CosmologicalModel{Float32}(flatΛCDM)
d32 = DistanceComoving(model32, Redshift(1f0))
heading("Element type")
println("Comoving distance to z = 1 in a Float32 model: ", d32.value)
