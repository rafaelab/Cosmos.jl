using Test
using Cosmos

import Cosmology


# wCDM model with w(a) = -0.9 + 0.1 (1 - a); the radiation density parameter follows from Tcmb = 2.7255 K and Nν = 3.04
buildWCDMModel() = CosmologicalModel(Cosmos._buildCosmology(0.69, 0.29, 0., Cosmos._radiationDensityParameter(0.69, 2.7255, 3.04), -0.9, 0.1))

# Cosmology.jl object with the parameters of a model, as an independent reference
referenceCosmology(model) = begin
	parameters = (h = Float64(model.h), OmegaM = Float64(model.Ωm), OmegaK = Float64(model.Ωk), OmegaR = Float64(model.Ωr))
	isWarm(model) || return Cosmology.cosmology(; parameters...)
	return Cosmology.cosmology(; parameters..., w0 = Float64(model.wEOSΛ[1]), wa = Float64(model.wEOSΛ[2]))
end


include("interpolation.jl")
include("redshift.jl")
include("cosmologicalModel.jl")
include("defaultCosmology.jl")
include("background.jl")
include("densities.jl")
include("distanceTime.jl")
include("models.jl")
include("comparisonCosmoCalc.jl")
