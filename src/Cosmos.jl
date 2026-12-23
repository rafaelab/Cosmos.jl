module Cosmos

using PrecompileTools
using Printf
using Reexport
using UnitToggler
@reexport using Cosmonstants
@reexport using Unitful 
@reexport using UnitfulAstro

import Integrals:
	IntegralFunction,
	IntegralProblem,
	QuadGKJL,
	SciMLBase,
	solve
import Integrals.SciMLBase:
	AbstractIntegralAlgorithm
import Unitful:
	𝐋,
	𝐓,
	AbstractQuantity,
	Length,
	Temperature,
	Time,
	Units
import UnitToggler:
	AbstractUnitSystem,
	getUnitSystem,
	unitifyQuantity


include("common.jl")
include("base.jl")
include("integrals.jl")
include("redshift.jl")
include("interpolation.jl")
include("redshiftConversions.jl")
include("cosmologicalModel.jl")
include("defaultCosmology.jl")
include("background.jl")
include("densities.jl")
include("distanceTime.jl")
include("io.jl")

setDefaultCosmology(CosmologyPlanck())

include("precompile.jl")


end # module
