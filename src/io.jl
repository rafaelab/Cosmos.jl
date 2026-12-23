# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	show(io, cosmology)
	show(io, MIME"text/plain"(), cosmology)

Display a `CosmologicalModel`.
The two-argument form, used by `print`, `string` and inside containers, prints one line with the type and the parameters, with `Ωb`, `Tcmb` and `Nν` only when they are not `nothing`, and with fewer digits under `IOContext(io, :compact => true)`, e.g. `CosmologicalModel{Float64, BackgroundFLRW, UniverseGeometryFlat, DarkMatterCold, DarkEnergyLambda}(h = 0.6736, Ωm = 0.3153, Ωk = 0.0, Ωr = 9.21312e-5, ΩΛ = 0.684608, w0 = -1.0, wa = 0.0, Ωb = 0.0493017, Tcmb = 2.7255, Nν = 3.04)` for `CosmologyPlanck()` in compact form.
The three-argument form, used by the REPL, prints a block with the full type, the background, the geometry and the dark matter (the type parameters `B`, `G` and `D`), the parameters, and the equation of state of dark energy, as `w(a) = w0 + wa (1 - a)`.

# Input
- `io` [`IO`]: the stream
- `cosmology` [`CosmologicalModel`]: the cosmological model
"""
function Base.show(io::IO, cosmology::CosmologicalModel{T, B, G, D, W}) where {T, B, G, D, W}
	print(io, "CosmologicalModel{$(T), $(B), $(G), $(D), $(W)}(")
	w0, wa = getParametersEquationOfState(cosmology)
	parameters = (h = cosmology.h, Ωm = cosmology.Ωm, Ωk = cosmology.Ωk, Ωr = cosmology.Ωr, ΩΛ = cosmology.ΩΛ, w0 = w0, wa = wa, Ωb = cosmology.Ωb, Tcmb = cosmology.Tcmb, Nν = cosmology.Nν)
	for (i, (name, value)) ∈ enumerate(pairs(parameters))
		isnothing(value) && continue
		i > 1 && print(io, ", ")
		print(io, name, " = ")
		show(io, value)
	end
	return print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", cosmology::CosmologicalModel{T, B, G, D, W}) where {T, B, G, D, W}
	printstyled(io, "CosmologicalModel{$(T), $(B), $(G), $(D), $(W)} = \n"; bold = true)
	print(io, "  . background: $(nameof(B))\n")
	print(io, "  . geometry: $(nameof(G))\n")
	print(io, "  . dark matter: $(nameof(D))\n")
	print(io, @sprintf("  . ΩΛ = %4.3e\n", cosmology.ΩΛ))
	print(io, @sprintf("  . Ωk = %4.3e\n", cosmology.Ωk))
	print(io, @sprintf("  . Ωm = %4.3e\n", cosmology.Ωm))
	print(io, @sprintf("  . Ωr = %4.3e\n", cosmology.Ωr))
	isnothing(cosmology.Ωb) || print(io, @sprintf("  . Ωb = %4.3e\n", cosmology.Ωb))
	print(io, @sprintf("  . h = %4.3f\n", cosmology.h))
	isnothing(cosmology.Tcmb) || print(io, @sprintf("  . Tcmb = %4.3e\n", cosmology.Tcmb))
	isnothing(cosmology.Nν) || print(io, @sprintf("  . Nν = %4.3f\n", cosmology.Nν))
	w0, wa = getParametersEquationOfState(cosmology)
	return print(io, @sprintf("  . w(a) = %3.2f + %3.2f (1 - a)", w0, wa))
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	@show(io, z)
	print(io, z)
	println(io, z)

Display information of `Redshift` types.

# Input
- `io` [`IO`]: `IO`-type objects with standard output 
- `z` [`Redshift`]: the redshift 
"""
function Base.show(io::IO, z::Redshift)
	return print(io, "z = $(z.value)")
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	@show(io, a)
	print(io, a)
	println(io, a)

Display information about `ScaleFactor` types.

# Input
- `io` [`IO`]: `IO`-type objects with standard output 
- `a` [`ScaleFactor`]: the scale factor 
"""
function Base.show(io::IO, a::ScaleFactor)
	return print(io, "a = $(a.value)")
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	show(io, x)

Display a distance or time measure `x` as its type and its value, with the redshift `z0` of the observer when it is not 0, e.g. `DistanceComoving(3402.365170358325 Mpc)` or `DistanceLuminosity(3.977412564496575e25; z0 = 0.5)` for a plain number (in S.I. units), for `CosmologyPlanck()` and a source at `z = 1`.
The model is not displayed.

# Input
- `io` [`IO`]: the stream
- `x` [`AbstractDistanceMeasure`, `AbstractTimeMeasure`]: the measure
"""
function Base.show(io::IO, x::Union{AbstractDistanceMeasure, AbstractTimeMeasure})
	print(io, nameof(typeof(x)), "(")
	show(io, x.value)
	iszero(x.observer) || print(io, "; z0 = ", x.observer)
	return print(io, ")")
end


# ----------------------------------------------------------------------------------------------- #
# 