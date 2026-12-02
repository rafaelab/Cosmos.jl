# ----------------------------------------------------------------------------------------------- #
#
@doc """
Global reference holding the default cosmological model.
It is typed as `CosmologicalModel` (instead of `Any`) so that the model can be of any geometry or precision while reads are still inferred as a `CosmologicalModel`.
Calls that rely on the default model pay one dynamic dispatch; in hot loops, pass the cosmology explicitly.
"""
const defaultCosmologyRef = Ref{CosmologicalModel}()


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	defaultCosmology()

Get the global default cosmological model, initialising it to `CosmologyPlanck()` if it was never set.

# Output
- `CosmologicalModel`: the default model
"""
function defaultCosmology()
	if ! isassigned(defaultCosmologyRef)
		setDefaultCosmology(CosmologyPlanck())
	end
	return defaultCosmologyRef[]
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	setDefaultCosmology(cosmology)

Set the value of the global default cosmological model.
This is the model used by constructors called without an explicit cosmology, e.g. `DistanceComoving(Redshift(1.))`.
Note that such calls are not type-stable; for performance-sensitive code, pass the cosmology explicitly.

# Input
- `cosmology` [`CosmologicalModel`]: the new default model

# Output
- `CosmologicalModel`: the new default model
"""
function setDefaultCosmology(cosmology::CosmologicalModel)
	return (defaultCosmologyRef[] = cosmology)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getDefaultCosmology()

Same as `defaultCosmology()`.
"""
function getDefaultCosmology()
	return defaultCosmology()
end


# ----------------------------------------------------------------------------------------------- #
#
