# ═══════════════════════════════════════════════════════════════════════════════
#  CompletelyReducibleBundle — a completely reducible equivariant bundle on G/P
#
#  A completely reducible equivariant bundle on G/P is an equivariant bundle
#  whose underlying P-representation is completely reducible (semisimple).
#  It is encoded as a direct sum of irreducible Levi representations,
#  together with a reference to the underlying partial flag variety.
# ═══════════════════════════════════════════════════════════════════════════════

export Bundle
export CompletelyReducibleBundle
export components, variety
export tangent_bundle, cotangent_bundle
export structure_sheaf, O, zero_bundle, line_bundle, canonical_bundle, anticanonical_bundle
export T, E  # shorthands for tangent_bundle and the CompletelyReducibleBundle constructors
export det, determinant
export picard_degrees
export is_globally_generated
export fano_index

# Names from Lie, StaticArrays, Combinatorics are available via the parent module.

# ═══════════════════════════════════════════════════════════════════════════════
#  Abstract Bundle type
# ═══════════════════════════════════════════════════════════════════════════════

"""
  Bundle

Abstract supertype for vector bundles supported by the package.

Concrete subtypes:
- [`CompletelyReducibleBundle`](@ref): semisimple equivariant bundles
- [`FilteredBundle`](@ref): bundles with a filtration by equivariant subbundles
- [`ZeroLocusBundle`](@ref): bundles on a [`ZeroLocus`](@ref), represented by
  ambient presentations
"""
abstract type Bundle end

# ═══════════════════════════════════════════════════════════════════════════════
#  Type definition
# ═══════════════════════════════════════════════════════════════════════════════

"""
  CompletelyReducibleBundle

A completely reducible equivariant vector bundle on a partial flag variety.

Stored as its distinct irreducible Levi representations with their
multiplicities, together with the underlying [`PartialFlagVariety`](@ref).
Equality compares the base variety and the multiset of irreducible summands,
so the order of summands is ignored but multiplicities are retained.
[`iszero`](@ref) holds exactly when that multiset is empty.

# Fields
- `variety::PartialFlagVariety`: the partial flag variety
- `summands::Vector{Pair{IrrepLevi,Int}}`: the distinct irreducible summands with
  their multiplicities; [`components`](@ref) lists them with repetition

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> T = tangent_bundle(X);

julia> rank(T)
4
```
"""
struct CompletelyReducibleBundle <: Bundle
  variety::PartialFlagVariety
  summands::Vector{Pair{IrrepLevi,Int}}

  function CompletelyReducibleBundle(
    variety::PartialFlagVariety,
    components::Vector{IrrepLevi},
  )
    bundle_mdt = marked_dynkin_type(variety)
    for (idx, component) in enumerate(components)
      marked_dynkin_type(component) == bundle_mdt || throw(
        ArgumentError(
          "Bundle component $idx belongs to $(marked_dynkin_type(component)), expected $bundle_mdt."
        ),
      )
      # A non-dominant Levi weight is the highest weight of nothing, so it
      # defines no bundle. Rejecting it here keeps every summand a genuine
      # representation, rather than leaving an invalid symbol that some consumers
      # read as zero and others happily push through Borel–Weil–Bott.
      is_p_dominant(component) || throw(
        ArgumentError(
          "Bundle component $idx has weight $(p_dominant_weight(component)), which is not dominant for the Levi of $bundle_mdt."
        ),
      )
    end
    new(variety, _collect_summands(components))
  end

  # Summands that are known to be distinct and valid, as the operations on
  # bundles produce them.
  global _bundle(variety::PartialFlagVariety, summands::Vector{Pair{IrrepLevi,Int}}) =
    new(variety, summands)
end

# Collects summands with multiplicities and merges equal ones, keeping the
# order of first occurrence.
struct _SummandCollector
  summands::Vector{Pair{IrrepLevi,Int}}
  positions::Dict{IrrepLevi,Int}
end
_SummandCollector() = _SummandCollector(Pair{IrrepLevi,Int}[], Dict{IrrepLevi,Int}())

# The multiplicities in a high power of a large bundle outgrow `Int`: fail
# rather than wrap around.
_times(a::Int, b::Int) = Base.checked_mul(a, b)
_times(a::Int, b::Int, c::Int) = _times(_times(a, b), c)

function _add!(collector::_SummandCollector, component::IrrepLevi, multiplicity::Int)
  summands = collector.summands
  position = get!(collector.positions, component, length(summands) + 1)
  if position > length(summands)
    push!(summands, component => multiplicity)
  else
    total = Base.checked_add(summands[position].second, multiplicity)
    summands[position] = component => total
  end
  collector
end

function _add!(collector::_SummandCollector, summands::Vector{Pair{IrrepLevi,Int}})
  for (component, multiplicity) in summands
    _add!(collector, component, multiplicity)
  end
  collector
end

function _collect_summands(components::Vector{IrrepLevi})
  length(components) == 1 && return Pair{IrrepLevi,Int}[only(components) => 1]
  collector = _SummandCollector()
  for component in components
    _add!(collector, component, 1)
  end
  collector.summands
end

_cache_bytes(E::CompletelyReducibleBundle) = _cache_bytes(E.summands)

# A direct sum is unordered, so equality compares the summands as a multiset.
# The ordered comparison is tried first: bundles built the same way agree
# summand by summand, and that is the common case.
function Base.:(==)(E::CompletelyReducibleBundle, F::CompletelyReducibleBundle)
  E.variety == F.variety || return false
  E.summands == F.summands && return true
  length(E.summands) == length(F.summands) && _to_counts(E) == _to_counts(F)
end

# Summing the summand hashes is commutative and keeps multiplicities, so equal
# bundles hash equally whatever order they were built in.
Base.hash(E::CompletelyReducibleBundle, h::UInt) =
  hash(sum(hash, E.summands; init=zero(UInt)), hash(E.variety, h))

"""
    CompletelyReducibleBundle(X::PartialFlagVariety, λ::WeightLatticeElem) -> CompletelyReducibleBundle

Construct the equivariant bundle on the partial flag variety `X``
corresponding to the Levi representation of highest weight `λ`.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(3, 6);

julia> λ = WeightLatticeElem(dynkin_type(X), [0, 1, -1, 0, 0]);

julia> E = CompletelyReducibleBundle(X, λ);

julia> components(E) == components(universal_subbundle(X))
true
```
"""
function CompletelyReducibleBundle(X::PartialFlagVariety, λ::WeightLatticeElem)
  CompletelyReducibleBundle(X, [λ])
end

"""
    CompletelyReducibleBundle(X::PartialFlagVariety, weights::AbstractVector{<:WeightLatticeElem})

Convenience constructor: build the direct sum of the equivariant bundles on
`X` corresponding to the ambient highest weights in `weights`.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(3, 6);

julia> weights = [WeightLatticeElem(dynkin_type(X), [0, 1, -1, 0, 0]), WeightLatticeElem(dynkin_type(X))];

julia> E = CompletelyReducibleBundle(X, weights);

julia> components(E) == vcat(components(universal_subbundle(X)), components(structure_sheaf(X)))
true
```
"""
function CompletelyReducibleBundle(
  X::PartialFlagVariety, weights::AbstractVector{<:WeightLatticeElem}
)
  mdt = marked_dynkin_type(X)
  components = [IrrepLevi(mdt, λ) for λ in weights]
  CompletelyReducibleBundle(X, components)
end

"""
    CompletelyReducibleBundle(X::PartialFlagVariety, coeffs::AbstractVector{<:Integer})

Convenience constructor: build the equivariant bundle on `X` corresponding to
the Levi representation whose ambient highest weight has the given
fundamental-weight coefficients.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(3, 6);

julia> U = CompletelyReducibleBundle(X, [0, 1, -1, 0, 0]);

julia> components(U) == components(universal_subbundle(X))
true

julia> rank(U)
3
```
"""
function CompletelyReducibleBundle(X::PartialFlagVariety, coeffs::AbstractVector{<:Integer})
  CompletelyReducibleBundle(X, WeightLatticeElem(dynkin_type(X), Vector{Int}(coeffs)))
end

"""
    CompletelyReducibleBundle(X::PartialFlagVariety, coeffs_list::AbstractVector{<:AbstractVector{<:Integer}})

Convenience constructor: build the direct sum of the equivariant bundles on
`X` corresponding to the ambient highest weights given by the vectors of
fundamental-weight coefficients in `coeffs_list`.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(3, 6);

julia> E = CompletelyReducibleBundle(X, [[0, 1, -1, 0, 0], [0, 0, 0, 0, 0]]);

julia> components(E) == vcat(components(universal_subbundle(X)), components(structure_sheaf(X)))
true

julia> rank(E)
4
```
"""
function CompletelyReducibleBundle(
  X::PartialFlagVariety, coeffs_list::AbstractVector{<:AbstractVector{<:Integer}}
)
  mdt = marked_dynkin_type(X)
  components = [IrrepLevi(mdt, coeffs) for coeffs in coeffs_list]
  CompletelyReducibleBundle(X, components)
end

"""
    E(X::PartialFlagVariety, weights) -> CompletelyReducibleBundle

Shorthand for the [`CompletelyReducibleBundle`](@ref) constructors: build the
equivariant bundle on `X` from `weights`, which may be a single
`WeightLatticeElem`, a vector of them, a vector of fundamental-weight
coefficients, or a list of such vectors.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(3, 6);

julia> components(E(X, [0, 1, -1, 0, 0])) == components(universal_subbundle(X))
true
```
"""
E(X::PartialFlagVariety, weights) = CompletelyReducibleBundle(X, weights)

# ─── Accessors ───────────────────────────────────────────────────────────────

"""
    variety(E::CompletelyReducibleBundle) -> PartialFlagVariety

Return the partial flag variety on which this bundle lives.
"""
variety(E::CompletelyReducibleBundle) = E.variety

"""
    components(E::CompletelyReducibleBundle) -> Vector{<:IrrepLevi}

Return the irreducible summands, each repeated according to its multiplicity.
"""
components(E::CompletelyReducibleBundle) = IrrepLevi[
  component for (component, multiplicity) in E.summands for _ in 1:multiplicity
]

"""
    n_components(E::CompletelyReducibleBundle) -> Int

Return the number of irreducible summands.
"""
n_components(E::CompletelyReducibleBundle) = sum(last, E.summands; init=0)

"""
    rank(E::CompletelyReducibleBundle) -> Int

Return the total rank (fiber dimension) of the bundle.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = partial_flag_variety(TypeA{4}, (1,));

julia> rank(structure_sheaf(X))
1
```
"""
function rank(E::CompletelyReducibleBundle)
  ranks = (
    _times(multiplicity, degree(component)) for (component, multiplicity) in E.summands
  )
  reduce(Base.checked_add, ranks; init=0)
end

# ═══════════════════════════════════════════════════════════════════════════════
#  Standard bundles
# ═══════════════════════════════════════════════════════════════════════════════

"""
    O(X::PartialFlagVariety) -> CompletelyReducibleBundle
    structure_sheaf(X::PartialFlagVariety) -> CompletelyReducibleBundle

The trivial line bundle ``\\mathcal{O}_{\\mathrm{G}/\\mathrm{P}}``.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> rank(structure_sheaf(X))
1
```
"""
function O(X::PartialFlagVariety)
  CompletelyReducibleBundle(X, WeightLatticeElem(dynkin_type(X)))
end

"""
    O(X::PartialFlagVariety, d::Integer) -> CompletelyReducibleBundle

The line bundle ``\\mathcal{O}(d)`` on `X`. Shorthand for
[`line_bundle(X, d)`](@ref); requires Picard rank 1.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> rank(O(Gr(2, 4), 3))
1
```
"""
O(X::PartialFlagVariety, d::Integer) = line_bundle(X, d)

"""
    O(X::PartialFlagVariety, degrees::Vector{<:Integer}) -> CompletelyReducibleBundle

The line bundle ``\\mathcal{O}(d_1, \\ldots, d_r)`` on `X`, one degree per marked
node. Shorthand for [`line_bundle(X, degrees)`](@ref).

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = partial_flag_variety(TypeA{3}, (1, 3));

julia> rank(O(X, [2, 1]))
1
```
"""
O(X::PartialFlagVariety, degrees::Vector{<:Integer}) = line_bundle(X, degrees)

"""
    structure_sheaf(X::PartialFlagVariety) -> CompletelyReducibleBundle

The trivial line bundle ``\\mathcal{O}_{\\mathrm{G}/\\mathrm{P}}``. Alias for `O`.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> rank(structure_sheaf(X))
1
```
"""
structure_sheaf(X::PartialFlagVariety) = O(X)

"""
    zero_bundle(X::PartialFlagVariety) -> CompletelyReducibleBundle

The zero bundle on `X` (the empty direct sum).

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> E = zero_bundle(X);

julia> rank(E)
0

julia> n_components(E)
0
```
"""
function zero_bundle(X::PartialFlagVariety)
  CompletelyReducibleBundle(X, IrrepLevi[])
end

"""
    line_bundle(X::PartialFlagVariety, i::Integer) -> CompletelyReducibleBundle

The line bundle ``\\mathcal{O}(i)`` on `X`.

When the Picard rank of `X` is 1 (generalized Grassmannian), `i` is the
degree. When the Picard rank is greater than 1, this method raises an
error — use [`line_bundle(X, degrees)`](@ref) instead.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> L = line_bundle(X, 1);

julia> rank(L)
1
```
"""
function line_bundle(X::PartialFlagVariety, i::Integer)
  picard_rank(X) == 1 || throw(
    ArgumentError(
      "line_bundle(X, i::Integer) requires Picard rank 1, but X has Picard rank $(picard_rank(X)). " *
      "Use line_bundle(X, degrees::Vector{<:Integer}) instead.",
    ),
  )

  line_bundle(X, [i])
end

"""
    line_bundle(X::PartialFlagVariety, degrees::Vector{<:Integer}) -> CompletelyReducibleBundle

The line bundle ``\\mathcal{O}(d_1, \\ldots, d_r)`` on `X`, where ``d_j`` is the
degree at the ``j``-th marked node.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = partial_flag_variety(TypeA{3}, (1, 3));

julia> L = line_bundle(X, [2, 1]);

julia> rank(L)
1
```
"""
function line_bundle(X::PartialFlagVariety, degrees::Vector{<:Integer})
  marked = marked_nodes(X)
  length(degrees) == length(marked) || throw(
    ArgumentError(
      "Expected $(length(marked)) degrees (one per marked node), got $(length(degrees))."
    ),
  )

  coeffs = zeros(Int, rank(dynkin_type(X)))
  coeffs[collect(marked)] .= degrees

  λ = WeightLatticeElem(dynkin_type(X), coeffs)
  CompletelyReducibleBundle(X, λ)
end

"""
    picard_degrees(E::CompletelyReducibleBundle) -> Vector{Int}

Return the Picard-group coordinates of the rank-1 bundle `E`: the
fundamental-weight degrees at each marked node, i.e. the vector `d` such
that `E == line_bundle(variety(E), d)`.

Throws an `ArgumentError` if `E` does not have rank 1.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> picard_degrees(anticanonical_bundle(X))
1-element Vector{Int64}:
 4

julia> X2 = partial_flag_variety(TypeA{3}, (1, 3));

julia> picard_degrees(line_bundle(X2, [3, 2]))
2-element Vector{Int64}:
 3
 2
```
"""
function picard_degrees(E::CompletelyReducibleBundle)
  rank(E) == 1 || throw(
    ArgumentError("picard_degrees requires a rank-1 bundle, got rank $(rank(E)).")
  )
  X = variety(E)
  v = coefficients(p_dominant_weight(only(components(E))))
  Int[v[m] for m in marked_nodes(X)]
end

"""
    is_ample(E::CompletelyReducibleBundle) -> Bool

Whether `E` is ample. Each irreducible summand must have strictly positive
ambient highest-weight coordinates at every marked Dynkin node. Its
coordinates at the unmarked nodes are already nonnegative by Levi dominance.
For a line bundle these coordinates are its [`picard_degrees`](@ref).
The zero bundle is ample by convention.

This is the completely reducible case of Snow's ampleness criterion
(*Homogeneous vector bundles*, Corollary 8.5). Sufficiency follows by twisting
a globally generated bundle by the ample line bundle with degree one at each
marked node. Necessity follows by restricting to the simple Schubert curves:
the minimum splitting degree on the curve for node `i` is the `i`th coordinate
of the summand's highest weight.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 5); Udual = dual(universal_subbundle(X));

julia> is_ample(Udual)
false

julia> is_ample(twist(Udual, 1))
true

julia> is_ample(tangent_bundle(projective_space(3)))
true
```
"""
function is_ample(E::CompletelyReducibleBundle)
  marked = marked_nodes(variety(E))
  all(components(E)) do component
    weight = coefficients(p_dominant_weight(component))
    all(i -> weight[i] > 0, marked)
  end
end

"""
    ampleness_index(E::CompletelyReducibleBundle) -> Int

Return the least nonnegative integer `k` for which `E` is `k`-ample in the
sense of Sommese. Throw `ArgumentError` unless the bundle is
[`is_globally_generated`](@ref).
The zero bundle has index zero by convention.

For an irreducible summand of highest weight ``\\lambda``, Snow's formula
reduces to counting positive non-Levi roots ``\\alpha`` with
``\\langle\\lambda,\\alpha^\\vee\\rangle=0``. The index of a direct sum is the
maximum of the indices of its summands. In particular, index zero is
equivalent to [`is_ample`](@ref), and a nonzero trivial bundle has index
[`dimension`](@ref) of its base.

This uses [Snow's *On the ampleness of homogeneous vector bundles*](https://doi.org/10.1090/S0002-9947-1986-0825723-9),
Section 2 (1986), equivalently *Homogeneous vector bundles*, Theorem 8.3, specialized
to completely reducible globally generated bundles. Here `k` bounds the
fiber dimensions of the morphism defined by the tautological line bundle on
the projective bundle.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 5);

julia> ampleness_index(dual(universal_subbundle(X)))
3

julia> ampleness_index(universal_quotient_bundle(X))
4

julia> ampleness_index(tangent_bundle(X))
2

julia> ampleness_index(twist(dual(universal_subbundle(X)), 1))
0
```
"""
function ampleness_index(E::CompletelyReducibleBundle)
  is_globally_generated(E) || throw(
    ArgumentError(
      "ampleness_index requires a globally generated bundle: " *
      "every summand must have a dominant ambient highest weight.",
    ),
  )
  roots = positive_nonparabolic_roots(marked_dynkin_type(variety(E)))
  maximum(components(E); init=0) do component
    weight = coefficients(p_dominant_weight(component))
    count(roots) do root
      support = coefficients(root)
      # Dominance makes the coroot pairing nonnegative. It vanishes exactly
      # when the weight is zero on the support of the root (or its coroot).
      all(i -> iszero(support[i]) || iszero(weight[i]), eachindex(weight))
    end
  end
end

"""
    is_globally_generated(E::CompletelyReducibleBundle) -> Bool

Whether the evaluation map from global sections generates every fibre of `E`.
A completely reducible equivariant bundle on a partial flag variety is
globally generated precisely when the ambient highest weight of each
irreducible Levi summand is dominant for the full group.
The zero bundle is globally generated.

This criterion applies to completely reducible bundles. Applying it to the
associated graded of a filtered bundle does not in general decide global
generation of the extension, so the method for a [`FilteredBundle`](@ref)
can return `missing`.

# References

The criterion follows from Borel–Weil and equivariance of evaluation; see
Biliotti–Ghigi, *Homogeneous bundles and the first eigenvalue of symmetric
spaces*, Theorem 3.3 and the first proof of Theorem 1.1,
[arXiv:0709.2104](https://arxiv.org/abs/0709.2104),
[*Ann. Inst. Fourier* **58** (2008), 2315–2331](https://doi.org/10.5802/aif.2415).

For general homogeneous bundles, Snow's
[*Spanning homogeneous vector bundles*, *Comment. Math. Helv.* **64**
(1989), 395–400](https://doi.org/10.1007/BF02564684) must be read with its
[erratum, **67** (1992), 498](https://doi.org/10.1007/BF02566515):
the nonnegative alpha-index condition in Theorem 2 and its corollary is
necessary but not sufficient. This function uses only the completely
reducible criterion above.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 5);

julia> is_globally_generated(universal_subbundle(X))
false

julia> is_globally_generated(dual(universal_subbundle(X)))
true

julia> is_globally_generated(universal_quotient_bundle(X))
true
```
"""
is_globally_generated(E::CompletelyReducibleBundle) =
  all(rep -> is_dominant(p_dominant_weight(rep)), components(E))

"""
    _product_factor_range(total_rank, factor_rank, offset) -> UnitRange{Int}

Return the block of ambient coordinates occupied by a factor embedded into a
product ambient of rank `total_rank`.
"""
function _product_factor_range(total_rank::Int, factor_rank::Int, offset::Int)
  0 <= offset <= total_rank || throw(ArgumentError("Offset $offset is out of range."))

  last_index = offset + factor_rank
  last_index <= total_rank || throw(
    ArgumentError(
      "A factor of rank $factor_rank does not fit in an ambient rank $total_rank at offset $offset."
    ),
  )
  (offset + 1):last_index
end

"""
    _embed_ambient_weight(DT, λ, offset) -> WeightLatticeElem

Embed the weight `λ` into the ambient weight lattice of `DT` by placing its
coefficients into the coordinate block determined by `offset`.
"""
function _embed_ambient_weight(
  ::Type{DT}, λ::WeightLatticeElem, offset::Int
) where {DT<:DynkinType}
  weight_coefficients = collect(Int, coefficients(λ))
  coordinate_range = _product_factor_range(rank(DT), length(weight_coefficients), offset)
  ambient_coefficients = zeros(Int, rank(DT))
  ambient_coefficients[coordinate_range] = weight_coefficients
  WeightLatticeElem(DT, ambient_coefficients)
end

"""
    _lift_irrep_to_product(X, rep, offset) -> IrrepLevi

Lift an irreducible Levi representation from a factor ambient into the product
ambient `X` by embedding its ambient highest weight at the specified offset.
"""
function _lift_irrep_to_product(
  X::PartialFlagVariety, representation::IrrepLevi, offset::Int
)
  weight = _embed_ambient_weight(
    dynkin_type(X), p_dominant_weight(representation), offset
  )
  IrrepLevi(marked_dynkin_type(X), weight)
end

"""
    _lift_bundle_to_product(X, E, offset) -> CompletelyReducibleBundle

Lift a completely reducible bundle from one factor of a product ambient into the
product ambient `X`, embedding each irreducible summand into the coordinate
block starting at `offset`.
"""
function _lift_bundle_to_product(
  X::PartialFlagVariety, E::CompletelyReducibleBundle, offset::Int
)
  # validates the fit
  _product_factor_range(rank(dynkin_type(X)), rank(dynkin_type(variety(E))), offset)
  lifted_components = map(components(E)) do component
    _lift_irrep_to_product(X, component, offset)
  end
  CompletelyReducibleBundle(X, lifted_components)
end

# ─── Type-level caches for tangent/cotangent rep lists ───────────────────────
# These avoid repeatedly computing tangent_weights + IrrepLevi decomposition
# for the same MDT.  The caches store only the IrrepLevi component vectors;
# fresh CompletelyReducibleBundle wrappers are created with the correct parent.

const _tangent_reps_cache = let b = _default_cache_budget()
  LRU{MarkedDynkinType,Vector{IrrepLevi}}(;
    maxsize=_cache_maxsize(b, _DEFAULT_STRUCTURAL_FRAC * 0.3),
    by=_cache_bytes,
  )
end
const _cotangent_reps_cache = let b = _default_cache_budget()
  LRU{MarkedDynkinType,Vector{IrrepLevi}}(;
    maxsize=_cache_maxsize(b, _DEFAULT_STRUCTURAL_FRAC * 0.3),
    by=_cache_bytes,
  )
end

function _tangent_reps(mdt::MarkedDynkinType)
  get!(_tangent_reps_cache, mdt) do
    IrrepLevi[IrrepLevi(mdt, w) for w in tangent_weights(mdt)]
  end
end

function _cotangent_reps(mdt::MarkedDynkinType)
  get!(_cotangent_reps_cache, mdt) do
    IrrepLevi[dual(r) for r in _tangent_reps(mdt)]
  end
end

"""
    tangent_bundle(X::PartialFlagVariety) -> CompletelyReducibleBundle

The tangent bundle ``\\mathrm{T}_{\\mathrm{G}/\\mathrm{P}}`` as its associated graded: the completely
reducible bundle with one irreducible Levi summand per maximal nonparabolic
root class.

Its K-theory class (hence every Euler characteristic) is exact, but reading
individual cohomology group dimensions off the graded summands assumes the
tangent filtration degenerates: correct on cominuscule ``X``, an overcount in
general.  Use [`filtered_tangent_bundle`](@ref) for the genuine filtered bundle
whose cohomology goes through the spectral sequence of the filtration.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> T = tangent_bundle(X);

julia> n_components(T)
1

julia> rank(T)
4
```
"""
tangent_bundle(X::PartialFlagVariety) =
  CompletelyReducibleBundle(X, _tangent_reps(marked_dynkin_type(X)))

"""
    T(X::PartialFlagVariety) -> CompletelyReducibleBundle

Shorthand for [`tangent_bundle`](@ref): the tangent bundle ``\\mathrm{T}_{\\mathrm{G}/\\mathrm{P}}``.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> rank(T(Gr(2, 4)))
4
```
"""
T(X::PartialFlagVariety) = tangent_bundle(X)

"""
    cotangent_bundle(X::PartialFlagVariety) -> CompletelyReducibleBundle

The cotangent bundle ``\\Omega^1_{\\mathrm{G}/\\mathrm{P}} = \\mathrm{T}^\\vee_{\\mathrm{G}/\\mathrm{P}}`` as its associated
graded.  See [`tangent_bundle`](@ref) for what "associated graded" entails, and
[`filtered_cotangent_bundle`](@ref) for the genuine filtered bundle.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> rank(cotangent_bundle(X)) == rank(tangent_bundle(X))
true
```
"""
cotangent_bundle(X::PartialFlagVariety) =
  CompletelyReducibleBundle(X, _cotangent_reps(marked_dynkin_type(X)))

"""
    canonical_bundle(X::PartialFlagVariety) -> CompletelyReducibleBundle

The canonical line bundle ``\\omega_{\\mathrm{G}/\\mathrm{P}} = K_{\\mathrm{G}/\\mathrm{P}}``.

This is computed directly from the formula

```math
K_{\\mathrm{G}/\\mathrm{P}} = -\\sum_{i \\in \\mathrm{marked}} a_i\\,\\omega_i,
\\qquad a_i = \\langle 2(\\rho_{\\mathrm{G}} - \\rho_{\\mathrm{P}}),\\,\\alpha_i^\\vee\\rangle,
```

without constructing the (co)tangent bundle.  See `anticanonical_degrees`.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(1);

julia> K = canonical_bundle(X);

julia> rank(K)
1

julia> cohomology(K)[1]
1

julia> K2 = canonical_bundle(projective_space(4));

julia> cohomology(K2)[4]
1
```
"""
function canonical_bundle(X::PartialFlagVariety)
  degs = anticanonical_degrees(X)
  line_bundle(X, Vector{Int}(-degs))
end

"""
    anticanonical_bundle(X::PartialFlagVariety) -> CompletelyReducibleBundle

The anticanonical line bundle ``\\omega_{\\mathrm{G}/\\mathrm{P}}^\\vee = -K_{\\mathrm{G}/\\mathrm{P}}``.

This is computed directly from the formula

```math
-K_{\\mathrm{G}/\\mathrm{P}} = \\sum_{i \\in \\mathrm{marked}} a_i\\,\\omega_i,
\\qquad a_i = \\langle 2(\\rho_{\\mathrm{G}} - \\rho_{\\mathrm{P}}),\\,\\alpha_i^\\vee\\rangle.
```

See `anticanonical_degrees`.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(1);

julia> L = anticanonical_bundle(X);

julia> rank(L)
1

julia> cohomology(L)[0]
3

julia> L2 = anticanonical_bundle(projective_space(4));

julia> cohomology(L2)[0]
126
```
"""
function anticanonical_bundle(X::PartialFlagVariety)
  line_bundle(X, anticanonical_degrees(X))
end

"""
    fano_index(X::PartialFlagVariety) -> Int

The Fano index of the partial flag variety ``\\mathrm{G}/\\mathrm{P}``, defined as the gcd of the
anticanonical degrees.

For Picard-rank-1 varieties this is the unique positive integer ``r`` such that

```math
-K_{\\mathrm{G}/\\mathrm{P}} = r\\,\\omega_m
```

where ``\\omega_m`` is the ample generator of ``\\mathrm{Pic}(\\mathrm{G}/\\mathrm{P}) \\cong \\mathbb{Z}``.

All partial flag varieties are Fano (the anticanonical bundle is ample), so
the Fano index is always a positive integer.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> fano_index(projective_space(4))
5

julia> fano_index(Gr(2, 5))
5

julia> fano_index(quadric(4))
4
```
"""
function fano_index(X::PartialFlagVariety)
  gcd(anticanonical_degrees(X))
end

_trivial_semisimple_weight(X::PartialFlagVariety) =
  _trivial_semisimple_weight(marked_dynkin_type(X))

# ═══════════════════════════════════════════════════════════════════════════════
#  Monoidal operations on bundles
# ═══════════════════════════════════════════════════════════════════════════════

"""
    dual(E::CompletelyReducibleBundle) -> CompletelyReducibleBundle

The dual bundle ``\\mathcal{E}^\\vee``.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> E = tangent_bundle(X);

julia> rank(dual(E)) == rank(E)
true
```
"""
function dual(E::CompletelyReducibleBundle)
  _bundle(
    variety(E),
    Pair{IrrepLevi,Int}[
      dual(component) => multiplicity for (component, multiplicity) in E.summands
    ],
  )
end

"""
    tensor_product(E::CompletelyReducibleBundle, F::CompletelyReducibleBundle)

The tensor product ``\\mathcal{E} \\otimes \\mathcal{F}``.

Uses bilinearity: ``(\\bigoplus_i V_i) \\otimes (\\bigoplus_j \\mathrm{W}_j) = \\bigoplus_{i,j} V_i \\otimes \\mathrm{W}_j``

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = partial_flag_variety(TypeA{4}, (1,));

julia> E = tangent_bundle(X);

julia> S = structure_sheaf(X);

julia> rank(tensor_product(E, S)) == rank(E)
true
```
"""
function tensor_product(E::CompletelyReducibleBundle, F::CompletelyReducibleBundle)
  X = variety(E)
  Y = variety(F)
  Y == X || throw(
    ArgumentError(
      "tensor_product requires bundles on the same partial flag variety type."
    ),
  )

  collector = _SummandCollector()
  for (a, multiplicity_a) in E.summands, (b, multiplicity_b) in F.summands
    for (c, multiplicity_c) in _tensor_product_terms(a, b)
      _add!(collector, c, _times(multiplicity_a, multiplicity_b, multiplicity_c))
    end
  end
  _bundle(X, collector.summands)
end

"""Multiplicity dict of the irreducible summands of `E`."""
_to_counts(E::CompletelyReducibleBundle) = Dict{IrrepLevi,Int}(E.summands)

"""
    exterior_power(E::CompletelyReducibleBundle, k::Int) -> CompletelyReducibleBundle

The k-th exterior power ``\\bigwedge\\nolimits^k \\mathcal{E}``.

For a direct sum ``\\mathcal{E} = \\bigoplus_i V_i``, we use:
``\\bigwedge\\nolimits^k \\mathcal{E} = \\bigoplus_{|\\alpha| = k} \\bigotimes_i \\bigwedge\\nolimits^{\\alpha_i} V_i``

where ``\\alpha`` runs over compositions (multiexponents) of ``k`` in
``n = n_{\\rm components}`` parts.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = partial_flag_variety(TypeA{4}, (1,));

julia> E = tangent_bundle(X);

julia> rank(exterior_power(E, 0))
1

julia> rank(exterior_power(E, 1)) == rank(E)
true
```
"""
function exterior_power(E::CompletelyReducibleBundle, k::Integer)
  k = Int(k)
  r = rank(E)
  (k < 0 || k > r) && return zero_bundle(E.variety)
  k == 0 && return structure_sheaf(E.variety)
  k == r && return det(E)
  k == 1 && return E

  # Perfect pairing shortcut: ∧^k E ≅ det(E) ⊗ ∧^{r-k} E∨ when k > r/2
  2k > r && return tensor_product(det(E), exterior_power(dual(E), r - k))

  _bundle(E.variety, last(_powers_of_direct_sum(exterior_power, E, k)))
end

"""
The powers ``P^0, \\ldots, P^k`` of a direct sum for ``P = \\wedge`` or
``\\mathrm{Sym}``, as lists of summands. One pass over the summands gives all of
them, by

```math
P^j(\\mathcal{A} \\oplus \\mathcal{B}) = \\bigoplus_{i} P^{j-i}(\\mathcal{A}) \\otimes P^i(\\mathcal{B}).
```
"""
function _powers_of_direct_sum(power, E::CompletelyReducibleBundle, k::Int)
  result = [Pair{IrrepLevi,Int}[] for _ in 0:k]
  result[1] = structure_sheaf(E.variety).summands
  for (component, multiplicity) in E.summands
    result = _convolve_powers(
      result, _powers_of_multiple(power, component, multiplicity, k)
    )
  end
  result
end

# The powers of 𝒜 ⊕ ℬ from those of 𝒜 and of ℬ, in every degree.
function _convolve_powers(
  a::Vector{Vector{Pair{IrrepLevi,Int}}}, b::Vector{Vector{Pair{IrrepLevi,Int}}}
)
  map(0:(length(a) - 1)) do j
    collector = _SummandCollector()
    for i in 0:j, (x, multiplicity_x) in a[j - i + 1], (y, multiplicity_y) in b[i + 1]
      for (z, multiplicity_z) in _tensor_product_terms(x, y)
        _add!(collector, z, _times(multiplicity_x, multiplicity_y, multiplicity_z))
      end
    end
    collector.summands
  end
end

# The powers 0, …, k of the direct sum of `multiplicity` copies of one
# irreducible summand.
function _powers_of_multiple(power, component::IrrepLevi, multiplicity::Int, k::Int)
  if degree(component) == 1
    # The powers of ℒ^{⊕m} are multiples of the powers of the line bundle ℒ.
    return map(0:k) do j
      count =
        if power === exterior_power
          binomial(multiplicity, j)
        else
          binomial(multiplicity + j - 1, j)
        end
      if count == 0
        Pair{IrrepLevi,Int}[]
      else
        Pair{IrrepLevi,Int}[only(symmetric_power(component, j)) => count]
      end
    end
  end
  single = [_collect_summands(power(component, j)) for j in 0:k]
  powers = single
  for _ in 2:multiplicity
    powers = _convolve_powers(powers, single)
  end
  powers
end

"""
All exterior powers ``\\wedge^0 \\mathcal{E}, \\ldots, \\wedge^r \\mathcal{E}``
for ``r`` the rank: the lower half in one pass, and the upper half from
``\\wedge^j \\mathcal{E} = \\det \\mathcal{E} \\otimes (\\wedge^{r-j} \\mathcal{E})^\\vee``.
"""
function _exterior_powers(E::CompletelyReducibleBundle)
  X = variety(E)
  r = rank(E)
  half = r ÷ 2
  powers = CompletelyReducibleBundle[
    _bundle(X, summands) for summands in _powers_of_direct_sum(exterior_power, E, half)
  ]
  determinant = det(E)
  for j in (half + 1):r
    push!(powers, tensor_product(determinant, dual(powers[r - j + 1])))
  end
  powers
end

"""
    symmetric_power(E::CompletelyReducibleBundle, k::Int) -> CompletelyReducibleBundle

The k-th symmetric power ``\\mathrm{Sym}^k \\mathcal{E}``.

For a direct sum ``\\mathcal{E} = \\bigoplus_i V_i``, we use:
``\\mathrm{Sym}^k \\mathcal{E} = \\bigoplus_{|\\alpha| = k} \\bigotimes_i \\mathrm{Sym}^{\\alpha_i} V_i``

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = partial_flag_variety(TypeA{4}, (1,));

julia> E = tangent_bundle(X);

julia> rank(symmetric_power(E, 0))
1

julia> rank(symmetric_power(E, 1)) == rank(E)
true
```
"""
function symmetric_power(E::CompletelyReducibleBundle, k::Integer)
  k = Int(k)
  k < 0 && return zero_bundle(E.variety)
  k == 0 && return structure_sheaf(E.variety)
  k == 1 && return E
  _bundle(E.variety, last(_powers_of_direct_sum(symmetric_power, E, k)))
end

"""
    det(E::CompletelyReducibleBundle) -> CompletelyReducibleBundle
    determinant(E::CompletelyReducibleBundle) -> CompletelyReducibleBundle

The determinant line bundle ``\\det(\\mathcal{E}) = \\bigwedge\\nolimits^{\\mathrm{rk}(\\mathcal{E})} \\mathcal{E}``.

Each summand of `E` is the homogeneous bundle attached to an irreducible
representation ``V`` of the Levi ``\\mathrm{L}``, and ``\\det`` distributes over direct
sums, ``\\det\\bigl(\\bigoplus_i V_i\\bigr) = \\bigotimes_i \\det V_i``, so the
weights add. For a single ``d``-dimensional irreducible representation ``V`` we
use the factorisation
``\\mathrm{L} = Z(\\mathrm{L})\\cdot [\\mathrm{L},\\mathrm{L}]`` of the reductive Levi into its central torus ``Z(\\mathrm{L})``
and semisimple part ``[\\mathrm{L},\\mathrm{L}]``:

- By Schur's lemma ``Z(\\mathrm{L})`` acts on ``V`` through a single character ``\\chi``,
  so it acts on ``\\det V = \\bigwedge\\nolimits^d V`` through ``\\chi^d``; the central
  charge of ``\\det V`` is therefore that of ``V`` scaled by ``d``.
- ``[\\mathrm{L},\\mathrm{L}]`` equals its own derived subgroup, so it carries no nontrivial
  characters. The determinant of any ``[\\mathrm{L},\\mathrm{L}]``-representation is therefore
  trivial, and the semisimple highest weight of ``\\det V`` vanishes.

Hence ``\\det V`` is the line bundle with central charge ``d\\,\\chi`` and
trivial semisimple weight, and ``\\det \\mathcal{E}`` is the sum of these over the summands.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> rank(det(tangent_bundle(X)))
1
```
"""
function det(E::CompletelyReducibleBundle)
  X = variety(E)
  mdt = marked_dynkin_type(X)
  triv_ss = _trivial_semisimple_weight(X)
  λ = WeightLatticeElem(dynkin_type(X))
  for (component, multiplicity) in E.summands
    fiber_rank = degree(component)
    det_rep = IrrepLevi(mdt, (multiplicity * fiber_rank) .* component.central, triv_ss)
    λ += p_dominant_weight(det_rep)
  end
  CompletelyReducibleBundle(X, λ)
end

"""Alias for [`det`](@ref)."""
determinant(E::CompletelyReducibleBundle) = det(E)

"""
    direct_sum(E::CompletelyReducibleBundle, F::CompletelyReducibleBundle)

The direct sum ``\\mathcal{E} \\oplus \\mathcal{F}``.
"""
function direct_sum(E::CompletelyReducibleBundle, F::CompletelyReducibleBundle)
  X = variety(E)
  Y = variety(F)
  Y == X || throw(
    ArgumentError(
      "direct_sum requires bundles on the same partial flag variety type."
    ),
  )
  _bundle(X, _add!(_add!(_SummandCollector(), E.summands), F.summands).summands)
end

Base.:+(E::CompletelyReducibleBundle, F::CompletelyReducibleBundle) = direct_sum(E, F)

"""
    is_summand(E::CompletelyReducibleBundle, F::CompletelyReducibleBundle) -> Bool

Return whether ``\\mathcal{E}`` is isomorphic to a direct summand of
``\\mathcal{F}``.

The comparison respects the multiplicities of irreducible summands. Bundles
on different partial flag variety types are not comparable and return `false`.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(3);

julia> L = line_bundle(X, 1);

julia> F = direct_sum(L, line_bundle(X, 2));

julia> is_summand(L, F)
true

julia> is_summand(direct_sum(L, L), F)
false
```
"""
function is_summand(
  E::CompletelyReducibleBundle, F::CompletelyReducibleBundle
)
  variety(E) == variety(F) || return false
  multiplicities = _to_counts(F)
  all(
    multiplicity <= get(multiplicities, component, 0) for
    (component, multiplicity) in E.summands
  )
end

# ─── Twist ───────────────────────────────────────────────────────────────────

"""
    twist(E::CompletelyReducibleBundle, i::Int, k::Int=1) -> CompletelyReducibleBundle

Twist ``\\mathcal{E}`` by ``\\mathcal{O}(k)`` at the `i`-th marked node:
``E(k) = \\mathcal{E} \\otimes \\mathcal{L}(k \\omega_{m_i})``.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = partial_flag_variety(TypeA{4}, (1,));

julia> E = structure_sheaf(X);

julia> rank(twist(E, 1, 3))
1
```
"""
function twist(E::CompletelyReducibleBundle, i::Integer, k::Integer=1)
  i, k = Int(i), Int(k)
  mdt = marked_dynkin_type(E.variety)
  marked = marked_nodes(mdt)
  1 <= i <= length(marked) || throw(ArgumentError(
    "Index $i out of range. MDT has $(length(marked)) marked node(s)."
  ))

  m = marked[i]
  ω = fundamental_weight(dynkin_type(mdt), m)
  λ = k * ω
  twist_rep = IrrepLevi(mdt, λ)

  tensor_product(E, _bundle(E.variety, Pair{IrrepLevi,Int}[twist_rep => 1]))
end

"""
    twist(E::CompletelyReducibleBundle, degrees::Vector{<:Integer})

Twist `E` by the line bundle with the given Picard degrees.
"""
function twist(E::CompletelyReducibleBundle, degrees::Vector{<:Integer})
  tensor_product(E, line_bundle(variety(E), degrees))
end

# ─── Arithmetic operators ───────────────────────────────────────────────────

Base.:*(E::CompletelyReducibleBundle, F::CompletelyReducibleBundle) = tensor_product(E, F)

"""
    n * E -> CompletelyReducibleBundle

The `n`-fold direct sum ``\\mathcal{E} \\oplus \\cdots \\oplus \\mathcal{E}`` (n ≥ 1).
Returns the zero bundle when `n == 0` and throws for `n < 0`.
"""
function Base.:*(n::Integer, E::CompletelyReducibleBundle)
  n < 0 && throw(ArgumentError("Cannot multiply a bundle by a negative integer ($n)"))
  n == 0 && return zero_bundle(E.variety)
  _bundle(
    E.variety,
    Pair{IrrepLevi,Int}[
      component => _times(Int(n), multiplicity) for (component, multiplicity) in E.summands
    ],
  )
end
Base.:*(E::CompletelyReducibleBundle, n::Integer) = n * E

const ⊕ = direct_sum
const ⊗ = tensor_product

export ⊕, ⊗

# ─── iszero ──────────────────────────────────────────────────────────

"""
    iszero(E::CompletelyReducibleBundle) -> Bool

Return `true` if `E` is the zero bundle, i.e. if it has no summands.

Every summand carries a genuine representation, since the constructor rejects a
non-dominant Levi weight, so having no summands and having no fibres are the
same thing.
"""
Base.iszero(E::CompletelyReducibleBundle) = isempty(E.summands)

# ─── Display ─────────────────────────────────────────────────────────────────

function Base.show(io::IO, E::CompletelyReducibleBundle)
  summands = components(E)
  if isempty(summands)
    print(io, "0")
  elseif length(summands) == 1
    print(io, "E", summands[1])
  else
    parts = ["E" * sprint(show, component) for component in summands]
    print(io, join(parts, " ⊕ "))
  end
end
