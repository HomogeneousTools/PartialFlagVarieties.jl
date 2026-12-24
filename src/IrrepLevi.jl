export IrrepLevi
export central_part, semisimple_part
export to_ambient_weight, is_p_dominant, p_dominant_weight

"""
    IrrepLevi(mdt::MarkedDynkinType, λ::WeightLatticeElem)

An irreducible representation of the Levi factor attached to `mdt`, stored by
its ambient ``\\mathrm{P}``-dominant weight together with its central and semisimple Levi

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(3, 6);

julia> rep = IrrepLevi(marked_dynkin_type(X), [0, 1, -1, 0, 0]);

julia> rep == only(components(universal_subbundle(X)))
true

julia> semisimple_part(rep)
ω2

julia> degree(rep)
3
```
coordinates.
"""
struct IrrepLevi
  mdt::MarkedDynkinType
  λ::WeightLatticeElem
  central::Vector{Int}
  semisimple::WeightLatticeElem
  # The hash of the coordinates of `λ`, computed where they are at hand as a
  # `Vector{Int}`: the field `λ` is abstractly typed, so hashing it dispatches.
  hash::UInt

  function IrrepLevi(
    mdt::MarkedDynkinType, λ::WeightLatticeElem, central::Vector{Int},
    semisimple::WeightLatticeElem, coordinates::Vector{Int},
  )
    new(
      mdt, λ, central, semisimple, foldl((h, c) -> hash(c, h), coordinates; init=zero(UInt))
    )
  end
end

marked_dynkin_type(rep::IrrepLevi) = rep.mdt

"""
    p_dominant_weight(rep::IrrepLevi) -> WeightLatticeElem

Return the ambient ``\\mathrm{P}``-dominant weight ``\\lambda`` of the irreducible Levi
representation `rep`. This is the weight of ``\\mathrm{G}`` in fundamental weight
coordinates from which the central and semisimple parts were derived via
the decomposition matrix.
"""
p_dominant_weight(rep::IrrepLevi) = rep.λ

"""
    semisimple_part(rep::IrrepLevi) -> WeightLatticeElem

Return the highest weight of the semisimple Levi factor component of `rep`.
"""
semisimple_part(rep::IrrepLevi) = rep.semisimple

"""
    central_part(rep::IrrepLevi) -> Vector{Rational{Int}}

Return the central character of `rep` as a vector of rational numbers, one per
marked node.
"""
function central_part(rep::IrrepLevi)
  sf = central_scaling_factor(marked_dynkin_type(rep))
  Rational{Int}[c // sf for c in rep.central]
end

_trivial_semisimple_weight(mdt::MarkedDynkinType) = _mdt_data(mdt).levi_zero_weight

# The coordinates of a weight as a vector, and the weight of the type of
# `prototype` with given coordinates. The fields that hold weights are abstractly
# typed: each of these is one dispatch, after which the rank is static.
_coordinates(w::WeightLatticeElem{DT,R}) where {DT,R} = Vector{Int}(coefficients(w))
_weight_like(::WeightLatticeElem{DT,R}, coordinates::Vector{Int}) where {DT,R} =
  WeightLatticeElem{DT,R}(SVector{R,Int}(coordinates))

function IrrepLevi(mdt::MarkedDynkinType, λ::WeightLatticeElem)
  data = _mdt_data(mdt)
  λ_ivec = _coordinates(λ)
  central = data.central_matrix * λ_ivec

  semisimple = if data.levi === nothing
    data.levi_zero_weight
  else
    _weight_like(data.levi_zero_weight, λ_ivec[data.levi_nodes])
  end

  IrrepLevi(mdt, λ, central, semisimple, λ_ivec)
end

function IrrepLevi(
  mdt::MarkedDynkinType, central::AbstractVector{Int}, semisimple::WeightLatticeElem
)
  data = _mdt_data(mdt)
  length(central) == length(data.marked_nodes) || throw(
    ArgumentError(
      "Expected $(length(data.marked_nodes)) central coordinates, got $(length(central))."
    ),
  )

  coordinates = data.ambient_from_central * central
  if !isempty(data.levi_nodes)
    coordinates .+= data.ambient_from_semisimple * _coordinates(semisimple)
  end
  coordinates .÷= data.ambient_denominator

  IrrepLevi(
    mdt, _weight_like(data.zero_weight, coordinates), Vector{Int}(central), semisimple,
    coordinates,
  )
end

function IrrepLevi(
  mdt::MarkedDynkinType, central::Vector{Rational{Int}}, semisimple::WeightLatticeElem
)
  sf = central_scaling_factor(mdt)
  central_scaled = Int.(central .* sf)
  IrrepLevi(mdt, central_scaled, semisimple)
end

"""
    to_ambient_weight(rep::IrrepLevi) -> WeightLatticeElem

Return the ambient ``\\mathrm{P}``-dominant weight of `rep` in the fundamental weight basis
of the ambient Lie algebra.
"""
to_ambient_weight(rep::IrrepLevi) = p_dominant_weight(rep)

function to_ambient_weight(mdt::MarkedDynkinType, rep::IrrepLevi)
  marked_dynkin_type(rep) == mdt ||
    throw(ArgumentError("Representation belongs to a different marked Dynkin type."))
  p_dominant_weight(rep)
end

"""
    degree(rep::IrrepLevi) -> Int

Return the dimension of the representation `rep`, by the Weyl dimension formula
applied to its [`semisimple_part`](@ref). This extends `Semisimple.degree` from
a weight to the representation it labels, and is the fibre dimension of the
equivariant bundle that `rep` defines.

Zero for a weight that is not [`is_p_dominant`](@ref), which labels no
representation at all; `CompletelyReducibleBundle` rejects those, so every
summand of a bundle has positive degree.
"""
function degree(rep::IrrepLevi)::Int
  is_borel(marked_dynkin_type(rep)) && return 1
  ss = semisimple_part(rep)
  iszero(ss) && return 1
  is_dominant(ss) || return 0
  Int(degree(ss))
end

"""
    is_p_dominant(rep::IrrepLevi) -> Bool

Whether the weight of `rep` is dominant for ``\\mathrm{P}``, equivalently
whether its [`semisimple_part`](@ref) is dominant for the Levi. Only then is it
the highest weight of a representation, so only then does `rep` describe
anything: a non-dominant weight is the highest weight of nothing, rather than of
a zero-dimensional something.

This is what [`CompletelyReducibleBundle`](@ref) checks of every summand, so it
runs once per summand per bundle constructed. It therefore tests dominance
directly rather than asking [`degree(::IrrepLevi)`](@ref) for a number, which would
run the Weyl dimension formula only to learn the answer is nonzero.

The full flag variety needs no special case: there the semisimple part is the
zero weight of the `TypeA{1}` stand-in, which is dominant.
"""
is_p_dominant(rep::IrrepLevi) = is_dominant(semisimple_part(rep))

function Base.show(io::IO, rep::IrrepLevi)
  print(io, "(", sprint(show, p_dominant_weight(rep)), ")")
end

# ─── Cached tensor product ──────────────────────────────────────────────────

"""
Canonical order for an unordered cache key: tensor products of Levi
representations are symmetric (``V ⊗ W ≅ W ⊗ V``, and every consumer treats
the decomposition as a multiset), so both orders share one cache entry.
"""
function _unordered_pair(a::IrrepLevi, b::IrrepLevi)
  hash(a) <= hash(b) ? (a, b) : (b, a)
end

# What is computed over and over on one variety. The variety owns these caches,
# so they are released with it, and a lookup is a dictionary access.
struct _VarietyCaches
  lock::Base.Threads.SpinLock
  tensor_products::Dict{Tuple{IrrepLevi,IrrepLevi},Vector{Pair{IrrepLevi,Int}}}
  cohomology_of_products::Dict{Tuple{IrrepLevi,IrrepLevi},Vector{Pair{Int,BigInt}}}
  # degree and dimension of the cohomology of an irreducible bundle; degree -1 if acyclic
  cohomology_of_summands::Dict{IrrepLevi,Tuple{Int,BigInt}}
end

_new_variety_caches() = _VarietyCaches(
  Base.Threads.SpinLock(),
  Dict{Tuple{IrrepLevi,IrrepLevi},Vector{Pair{IrrepLevi,Int}}}(),
  Dict{Tuple{IrrepLevi,IrrepLevi},Vector{Pair{Int,BigInt}}}(),
  Dict{IrrepLevi,Tuple{Int,BigInt}}(),
)

_caches(mdt::MarkedDynkinType) = _mdt_data(mdt).caches::_VarietyCaches

# The value is computed outside the lock, so `compute` may use the caches itself.
function _memoize!(compute, caches::_VarietyCaches, cache::Dict{K,V}, key::K) where {K,V}
  value = Base.@lock caches.lock get(cache, key, nothing)
  value === nothing || return value
  value = compute()::V
  Base.@lock caches.lock cache[key] = value
  value
end

function _tensor_product_terms(a::IrrepLevi, b::IrrepLevi)
  caches = _caches(marked_dynkin_type(a))
  _memoize!(caches, caches.tensor_products, _unordered_pair(a, b)) do
    _tensor_product_terms_uncached(a, b)
  end
end

# The following wrappers deliberately @nospecialize on the rank-parametric
# WeightLatticeElem{DT,R}: they keep the callers from being recompiled once
# per ambient rank (same latency pattern as in Cohomology.jl).
_dual_semisimple_generic(@nospecialize(ss::WeightLatticeElem)) = dual(ss)
_tensor_product_character_generic(
  @nospecialize(a::WeightLatticeElem), @nospecialize(b::WeightLatticeElem)
) = tensor_product(a, b)
_exterior_power_character_generic(@nospecialize(ss::WeightLatticeElem), k::Int) =
  exterior_power(
    ss, k
  )
_symmetric_power_character_generic(@nospecialize(ss::WeightLatticeElem), k::Int) =
  symmetric_power(
    ss, k
  )

"""
    tensor_product(a::IrrepLevi, b::IrrepLevi) -> Vector{IrrepLevi}

Return the tensor product of two irreducible Levi representations as a list
of irreducible summands (with multiplicity).

Results are cached by the variety, to avoid redundant Lie decomposition calls.
"""
function tensor_product(a::IrrepLevi, b::IrrepLevi)
  terms = _tensor_product_terms(a, b)

  IrrepLevi[rep for (rep, mult) in terms for _ in 1:mult]
end

function _tensor_product_terms_uncached(a::IrrepLevi, b::IrrepLevi)
  marked_dynkin_type(a) == marked_dynkin_type(b) || throw(
    ArgumentError(
      "tensor_product requires Levi representations with the same marked Dynkin type."
    ),
  )

  mdt = marked_dynkin_type(a)
  new_central = a.central + b.central

  ss_a = semisimple_part(a)
  ss_b = semisimple_part(b)
  if is_borel(mdt) || (iszero(ss_a) && iszero(ss_b))
    return Pair{IrrepLevi,Int}[IrrepLevi(mdt, new_central, ss_a) => 1]
  end
  if iszero(ss_a)
    return Pair{IrrepLevi,Int}[IrrepLevi(mdt, new_central, ss_b) => 1]
  end
  if iszero(ss_b)
    return Pair{IrrepLevi,Int}[IrrepLevi(mdt, new_central, ss_a) => 1]
  end

  χ = _tensor_product_character_generic(ss_a, ss_b)
  Pair{IrrepLevi,Int}[IrrepLevi(mdt, new_central, hw) => Int(mult) for (hw, mult) in χ]
end

"""
    dual(rep::IrrepLevi) -> IrrepLevi

Return the dual (contragredient) representation of `rep`.
"""
function dual(rep::IrrepLevi)
  mdt = marked_dynkin_type(rep)
  new_central = -rep.central
  ss = semisimple_part(rep)
  if is_borel(mdt) || iszero(ss)
    return IrrepLevi(mdt, new_central, ss)
  end
  IrrepLevi(mdt, new_central, _dual_semisimple_generic(ss))
end

"""
    exterior_power(rep::IrrepLevi, k::Integer) -> Vector{IrrepLevi}

Return the `k`-th exterior power of the irreducible Levi representation `rep`
as a list of irreducible summands.
"""
function exterior_power(rep::IrrepLevi, k::Integer)
  k = Int(k)
  mdt = marked_dynkin_type(rep)

  k < 0 && return IrrepLevi[]
  k == 0 && return [
    IrrepLevi(mdt, zeros(Int, length(rep.central)), _trivial_semisimple_weight(mdt))
  ]
  k == 1 && return [rep]

  new_central = k .* rep.central
  ss = semisimple_part(rep)

  if is_borel(mdt) || iszero(ss)
    return IrrepLevi[]
  end

  dim_ss = Int(degree(ss))
  k > dim_ss && return IrrepLevi[]

  χ = _exterior_power_character_generic(ss, k)
  IrrepLevi[IrrepLevi(mdt, new_central, hw) for (hw, mult) in χ for _ in 1:mult]
end

"""
    symmetric_power(rep::IrrepLevi, k::Integer) -> Vector{IrrepLevi}

Return the `k`-th symmetric power of the irreducible Levi representation `rep`
as a list of irreducible summands.
"""
function symmetric_power(rep::IrrepLevi, k::Integer)
  k = Int(k)
  mdt = marked_dynkin_type(rep)

  k < 0 && return IrrepLevi[]
  k == 0 && return [
    IrrepLevi(mdt, zeros(Int, length(rep.central)), _trivial_semisimple_weight(mdt))
  ]
  k == 1 && return [rep]

  new_central = k .* rep.central
  ss = semisimple_part(rep)
  if is_borel(mdt) || iszero(ss)
    return [IrrepLevi(mdt, new_central, ss)]
  end

  χ = _symmetric_power_character_generic(ss, k)
  IrrepLevi[IrrepLevi(mdt, new_central, hw) for (hw, mult) in χ for _ in 1:mult]
end

"""
    IrrepLevi(mdt::MarkedDynkinType, coeffs::AbstractVector{<:Integer})

Convenience constructor: build an irreducible Levi representation from a
vector of fundamental-weight coefficients ``(\\lambda_1, \\ldots, \\lambda_r)``
in the ambient weight lattice.
"""
function IrrepLevi(mdt::MarkedDynkinType, coeffs::AbstractVector{<:Integer})
  IrrepLevi(mdt, WeightLatticeElem(dynkin_type(mdt), Vector{Int}(coeffs)))
end

# Weights of one type are equal exactly when they are identical, and `===` on the
# abstractly typed field needs no dispatch.
Base.:(==)(a::IrrepLevi, b::IrrepLevi) =
  a.hash == b.hash && a.λ === b.λ && marked_dynkin_type(a) == marked_dynkin_type(b)

# Equal representations have equal weights; the variety is hashed once per bundle.
Base.hash(a::IrrepLevi, h::UInt) = hash(a.hash, h)
