using Test
using Cosmos

import Cosmology





function buildWCDMModel(; kwargs...)
	h = 0.69
	Ωk = 0.0
	Ωm = 0.29
	Tcmb = 2.7255
	Nν = 3.04
	Ωr = Cosmos.computeRadiationDensityParameter(h, Tcmb, Nν)
	de = DarkEnergyCPL(-0.9, 0.1)
	return CosmologicalModel(h, Ωm, Ωk, ; darkEnergyModel = de, kwargs...)
end


function referenceCosmology(model)
	parameters = (h = Float64(model.h), OmegaM = Float64(model.Ωm), OmegaK = Float64(model.Ωk), OmegaR = Float64(model.Ωr))
	hasCosmologicalConstant(model) && return Cosmology.cosmology(; parameters...)
	w0, wa = getParametersEquationOfState(model)
	return Cosmology.cosmology(; parameters..., w0 = Float64(w0), wa = Float64(wa))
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
