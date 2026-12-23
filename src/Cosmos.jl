module Cosmos

using PrecompileTools
using Printf
using Reexport
using UnitToggler
using Cosmonstants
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
import Roots:
	A42,
	Bisection,
	find_zero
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
include("geometry.jl")
include("darkMatter.jl")
include("backgrounds.jl")
include("darkEnergy.jl")
include("redshift.jl")
include("interpolation.jl")
include("helpers.jl")
include("cosmologicalModel.jl")
include("integrals.jl")
include("defaultCosmology.jl")
include("expansion.jl")
include("densities.jl")
include("distanceTime.jl")
include("io.jl")

setDefaultCosmology(CosmologyPlanck())

include("precompile.jl")


end # module
