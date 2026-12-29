# ═══════════════════════════════════════════════════════════════════════════════
#  Bundles on zero loci
#
#  A ZeroLocusBundle is represented by the terms of a bounded ambient
#  presentation. Its implicit differential makes the presentation exact away
#  from degree zero, where its cohomology is the represented bundle. These
#  presentations are closed under direct sums, tensor products and duals.
#  Derived exterior and symmetric powers are computed in the graded symmetric
#  monoidal category of complexes.
# ═══════════════════════════════════════════════════════════════════════════════

export ZeroLocusBundle, restrict
export is_restriction_surjective, is_locally_complete

"""Terms of a bounded ambient presentation which is exact away from degree zero."""
struct _AmbientBundlePresentation
  terms::Dict{Int,Vector{_AmbientBundle}}

  function _AmbientBundlePresentation(
    terms::AbstractDict{Int,<:AbstractVector{<:_AmbientBundle}}
  )
    cleaned = Dict{Int,Vector{_AmbientBundle}}()
    for (degree, summands) in terms
      kept = _AmbientBundle[summand for summand in summands if rank(summand) != 0]
      isempty(kept) || (cleaned[degree] = kept)
    end
    new(cleaned)
  end
end

# Wrap one ambient bundle as a one-term presentation in the requested degree.
_AmbientBundlePresentation(degree::Int, bundle::_AmbientBundle) =
  _AmbientBundlePresentation(
    Dict{Int,Vector{_AmbientBundle}}(degree => _AmbientBundle[bundle])
  )

# Compare summand multisets; their order within one presentation degree carries
# no mathematical information.
function _same_summands(left::Vector{_AmbientBundle}, right::Vector{_AmbientBundle})
  length(left) == length(right) || return false
  unmatched = trues(length(right))
  for summand in left
    index = findfirst(i -> unmatched[i] && summand == right[i], eachindex(right))
    index === nothing && return false
    unmatched[index] = false
  end
  true
end

function Base.:(==)(
  left::_AmbientBundlePresentation, right::_AmbientBundlePresentation
)
  keys(left.terms) == keys(right.terms) || return false
  all(
    degree -> _same_summands(left.terms[degree], right.terms[degree]),
    keys(left.terms),
  )
end

Base.isequal(
  left::_AmbientBundlePresentation, right::_AmbientBundlePresentation
) = left == right

function Base.hash(presentation::_AmbientBundlePresentation, h::UInt)
  term_hash = sum(
    hash((degree, sum(hash, summands; init=zero(UInt)))) for
    (degree, summands) in presentation.terms;
    init=zero(UInt),
  )
  hash(term_hash, h)
end

"""
    ZeroLocusBundle

A vector bundle on a [`ZeroLocus`](@ref), represented by the terms of a bounded
ambient presentation which is exact away from degree zero. The presentation
maps are implicit: the package records the data needed for bundle operations,
additive invariants, and symbolic long-exact-sequence calculations.

Equality is structural: two `ZeroLocusBundle`s compare equal when they have the
same recorded zero locus and the same ambient presentation terms, including
multiplicities. It does not try to prove that different presentations represent
isomorphic bundles. In contrast, [`iszero`](@ref) tests the represented vector
bundle through its rank, so a nonempty rank-zero presentation can be zero
without comparing equal to [`zero_bundle`](@ref).

Use [`restrict`](@ref) for restrictions of ambient bundles and constructors
such as [`tangent_bundle`](@ref), [`cotangent_bundle`](@ref),
[`normal_bundle`](@ref), and [`conormal_bundle`](@ref) for intrinsic bundles.
"""
struct ZeroLocusBundle <: Bundle
  locus::ZeroLocus
  presentation::_AmbientBundlePresentation
end

Base.:(==)(F::ZeroLocusBundle, G::ZeroLocusBundle) =
  variety(F) == variety(G) && F.presentation == G.presentation
Base.isequal(F::ZeroLocusBundle, G::ZeroLocusBundle) = F == G
Base.hash(F::ZeroLocusBundle, h::UInt) = hash(F.presentation, hash(F.locus, h))

"""Return the zero locus on which `F` lives."""
variety(F::ZeroLocusBundle) = F.locus

"""Return the ambient partial flag variety of the base of `F`."""
ambient_variety(F::ZeroLocusBundle) = ambient_variety(variety(F))

# Guard binary bundle operations against mixing different zero loci.
function _check_same_locus(F::ZeroLocusBundle, G::ZeroLocusBundle, operation::String)
  variety(F) == variety(G) || throw(
    ArgumentError("$operation requires bundles on the same zero locus.")
  )
  nothing
end

"""
    restrict(Z::ZeroLocus, F) -> ZeroLocusBundle

Restrict an ambient [`CompletelyReducibleBundle`](@ref) or
[`FilteredBundle`](@ref) `F` to `Z`.

If `F` already lives on a zero locus cut out by `E`, it can be restricted
again to a zero locus in the same ambient variety whose defining bundle
contains `E` as a direct summand. Thus a bundle on `Z(E)` restricts naturally to
`Z(E ⊕ E′)`. Since [`ZeroLocus`](@ref) does not store individual sections,
containment is understood through [`is_sublocus`](@ref).
"""
function restrict(Z::ZeroLocus, F::_AmbientBundle)
  variety(F) == ambient_variety(Z) || throw(
    ArgumentError("restrict requires a bundle on the ambient variety of the zero locus.")
  )
  ZeroLocusBundle(Z, _AmbientBundlePresentation(0, F))
end

function restrict(Z::ZeroLocus, F::ZeroLocusBundle)
  source = variety(F)
  source === Z && return F
  is_sublocus(Z, source) || throw(
    ArgumentError(
      "restrict requires the target defining bundle to contain the source defining bundle."
    ),
  )
  ZeroLocusBundle(Z, _AmbientBundlePresentation(F.presentation.terms))
end

"""
    rank(F::ZeroLocusBundle) -> Int

Return the rank of `F`, computed as the alternating sum of the ranks in its
ambient presentation.
"""
function rank(F::ZeroLocusBundle)
  result = sum(
    (
      (isodd(degree) ? -1 : 1) * sum(rank, summands; init=0) for
      (degree, summands) in F.presentation.terms
    );
    init=0,
  )
  result >= 0 || error("The ambient presentation has negative virtual rank $result.")
  result
end

"""
    direct_sum(F::ZeroLocusBundle, G::ZeroLocusBundle) -> ZeroLocusBundle

Return the direct sum of two bundles on the same zero locus by taking the
degreewise direct sum of their ambient presentations.
"""
function direct_sum(F::ZeroLocusBundle, G::ZeroLocusBundle)
  _check_same_locus(F, G, "direct_sum")
  terms = Dict{Int,Vector{_AmbientBundle}}(
    degree => copy(summands) for (degree, summands) in F.presentation.terms
  )
  for (degree, summands) in G.presentation.terms
    append!(get!(terms, degree, _AmbientBundle[]), summands)
  end
  ZeroLocusBundle(variety(F), _AmbientBundlePresentation(terms))
end

Base.:+(F::ZeroLocusBundle, G::ZeroLocusBundle) = direct_sum(F, G)

# Lift the ambient presentation of `F` to one factor of `product_locus`.
function _lift_bundle_to_product(
  product_locus::ZeroLocus, F::ZeroLocusBundle, offset::Int
)
  product_ambient = ambient_variety(product_locus)
  terms = Dict{Int,Vector{_AmbientBundle}}(
    degree => _AmbientBundle[
      _lift_bundle_to_product(product_ambient, summand, offset) for
      summand in summands
    ] for (degree, summands) in F.presentation.terms
  )
  ZeroLocusBundle(product_locus, _AmbientBundlePresentation(terms))
end

# Lift two presentations to their common product zero locus, placing the right
# presentation after the left ambient Dynkin block.
function _lift_external_factors(F::ZeroLocusBundle, G::ZeroLocusBundle)
  product_locus = product(variety(F), variety(G))
  right_offset = rank(dynkin_type(ambient_variety(F)))
  (
    _lift_bundle_to_product(product_locus, F, 0),
    _lift_bundle_to_product(product_locus, G, right_offset),
  )
end

"""
    external_direct_sum(F::ZeroLocusBundle, G::ZeroLocusBundle) -> ZeroLocusBundle

Return ``p_Z^*\\mathcal{F} \\oplus p_W^*\\mathcal{G}`` on
``Z \\times W``. The two ambient presentations are lifted to the product
ambient, then combined by [`direct_sum`](@ref).

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> Z = zero_locus(line_bundle(projective_space(2), 1));

julia> W = zero_locus(line_bundle(projective_space(2), 2));

julia> F = external_direct_sum(line_bundle(Z, 1), line_bundle(W, 2));

julia> rank(F)
2

julia> variety(F) == product(Z, W)
true
```
"""
function external_direct_sum(F::ZeroLocusBundle, G::ZeroLocusBundle)
  lifted_F, lifted_G = _lift_external_factors(F, G)
  direct_sum(lifted_F, lifted_G)
end

"""
    tensor_product(F::ZeroLocusBundle, G::ZeroLocusBundle) -> ZeroLocusBundle

Return the tensor product of two bundles on the same zero locus. The resulting
ambient presentation is the total complex of the two input presentations.
"""
function tensor_product(F::ZeroLocusBundle, G::ZeroLocusBundle)
  _check_same_locus(F, G, "tensor_product")
  terms = Dict{Int,Vector{_AmbientBundle}}()
  for (degree_F, summands_F) in F.presentation.terms
    for (degree_G, summands_G) in G.presentation.terms
      degree = degree_F + degree_G
      degree_summands = get!(terms, degree, _AmbientBundle[])
      for summand_F in summands_F, summand_G in summands_G
        push!(degree_summands, tensor_product(summand_F, summand_G))
      end
    end
  end
  ZeroLocusBundle(variety(F), _AmbientBundlePresentation(terms))
end

Base.:*(F::ZeroLocusBundle, G::ZeroLocusBundle) = tensor_product(F, G)

"""
    external_tensor_product(F::ZeroLocusBundle, G::ZeroLocusBundle) -> ZeroLocusBundle

Return the external tensor product
``p_Z^*\\mathcal{F} \\otimes p_W^*\\mathcal{G}`` on ``Z \\times W``.
The two ambient presentations are lifted to the product ambient, then
[`tensor_product`](@ref) totalizes them.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> Z = zero_locus(line_bundle(projective_space(2), 1));

julia> W = zero_locus(line_bundle(projective_space(2), 2));

julia> L = external_tensor_product(line_bundle(Z, 1), line_bundle(W, 2));

julia> L == line_bundle(product(Z, W), [1, 2])
true
```
"""
function external_tensor_product(F::ZeroLocusBundle, G::ZeroLocusBundle)
  lifted_F, lifted_G = _lift_external_factors(F, G)
  tensor_product(lifted_F, lifted_G)
end

"""
    dual(F::ZeroLocusBundle) -> ZeroLocusBundle

Return the dual bundle. Dualizing reverses the bounded ambient complex, so it
negates presentation degrees and dualizes each ambient summand. For example,
a kernel presentation in degrees `0, 1` becomes a cokernel presentation in
degrees `-1, 0`.

The presentation is required to be exact away from degree zero, but it need
not be concentrated on either side of degree zero. Since all its terms are
vector bundles, dualization is exact, and [`cohomology`](@ref) handles the
positive and negative halves through kernels and cokernels respectively.
"""
function dual(F::ZeroLocusBundle)
  terms = Dict{Int,Vector{_AmbientBundle}}(
    -degree => _AmbientBundle[dual(summand) for summand in summands] for
    (degree, summands) in F.presentation.terms
  )
  ZeroLocusBundle(variety(F), _AmbientBundlePresentation(terms))
end

"""
    _derived_power(F, k, even_power, odd_power) -> ZeroLocusBundle

Construct a derived power of the ambient presentation of `F`. Each ambient
summand is paired with its cohomological degree. A multiexponent distributes
the total exponent `k` among those graded summands, and the resulting factors
are tensored in the sum of their weighted degrees.

Koszul signs exchange exterior and symmetric powers in odd degree. For a
derived exterior power, `even_power` is therefore `exterior_power` and
`odd_power` is `symmetric_power`; the derived symmetric power uses the reverse
assignment. The induced differentials are implicit, just as in the original
ambient presentation.
"""
function _derived_power(F::ZeroLocusBundle, k::Int, even_power, odd_power)
  k == 0 && return structure_sheaf(variety(F))

  presentation = F.presentation
  graded_summands = Tuple{Int,_AmbientBundle}[
    (degree, summand) for degree in sort!(collect(keys(presentation.terms))) for
    summand in presentation.terms[degree]
  ]
  isempty(graded_summands) && return zero_bundle(variety(F))

  terms = Dict{Int,Vector{_AmbientBundle}}()
  for multiplicities in multiexponents(length(graded_summands), k)
    factors = _AmbientBundle[]
    target_degree = 0
    for (multiplicity, (degree, summand)) in zip(multiplicities, graded_summands)
      multiplicity == 0 && continue
      target_degree += multiplicity * degree
      power_operation = iseven(degree) ? even_power : odd_power
      factor = power_operation(summand, multiplicity)
      rank(factor) == 0 && (empty!(factors); break)
      push!(factors, factor)
    end
    isempty(factors) && continue
    term = reduce(tensor_product, factors)
    push!(get!(terms, target_degree, _AmbientBundle[]), term)
  end
  ZeroLocusBundle(variety(F), _AmbientBundlePresentation(terms))
end

"""
    exterior_power(F::ZeroLocusBundle, k::Integer) -> ZeroLocusBundle

The `k`-th exterior power. For an arbitrary ambient presentation this uses
the derived exterior-power presentation, with symmetric powers on odd-degree
terms and exterior powers on even-degree terms. When `k` is greater than half
the rank, the perfect-pairing identity computes the complementary exterior
power of the dual and tensors it with [`det`](@ref).
"""
function exterior_power(F::ZeroLocusBundle, k::Integer)
  k = Int(k)
  r = rank(F)
  (k < 0 || k > r) && return zero_bundle(variety(F))
  k == 1 && return F
  k == r && return det(F)
  2k > r && return tensor_product(det(F), exterior_power(dual(F), r - k))
  _derived_power(F, k, exterior_power, symmetric_power)
end

"""
    symmetric_power(F::ZeroLocusBundle, k::Integer) -> ZeroLocusBundle

The `k`-th symmetric power. For an arbitrary ambient presentation this uses
the derived symmetric-power complex, with exterior powers on odd-degree terms
and symmetric powers on even-degree terms.
"""
function symmetric_power(F::ZeroLocusBundle, k::Integer)
  k = Int(k)
  k < 0 && return zero_bundle(variety(F))
  k == 1 && return F
  _derived_power(F, k, symmetric_power, exterior_power)
end

"""
    det(F::ZeroLocusBundle) -> ZeroLocusBundle

Compute the determinant line directly from the ambient presentation. A
summand in even cohomological degree contributes its determinant, while a
summand in odd degree contributes the dual of its determinant.
"""
function det(F::ZeroLocusBundle)
  factors = CompletelyReducibleBundle[]
  for degree in sort!(collect(keys(F.presentation.terms)))
    summands = F.presentation.terms[degree]
    for summand in summands
      factor = det(summand)
      push!(factors, isodd(degree) ? dual(factor) : factor)
    end
  end
  ambient_determinant =
    isempty(factors) ?
    structure_sheaf(ambient_variety(F)) :
    reduce(tensor_product, factors)
  restrict(variety(F), ambient_determinant)
end

determinant(F::ZeroLocusBundle) = det(F)

function Base.:*(n::Integer, F::ZeroLocusBundle)
  n < 0 && throw(ArgumentError("Cannot multiply a bundle by a negative integer ($n)"))
  n == 0 && return zero_bundle(variety(F))
  reduce(direct_sum, Iterators.repeated(F, n))
end

Base.:*(F::ZeroLocusBundle, n::Integer) = n * F

"""
    iszero(F::ZeroLocusBundle) -> Bool

Return whether `F` has rank zero and hence represents the zero vector bundle.

This is a semantic test, whereas `==` compares ambient presentations. Thus a
nonempty exact presentation of the zero bundle satisfies `iszero(F)` even
though it need not compare equal to `zero_bundle(variety(F))`.
"""
Base.iszero(F::ZeroLocusBundle) = iszero(rank(F))

"""
    structure_sheaf(Z::ZeroLocus) -> ZeroLocusBundle

Return the structure sheaf ``\\mathcal{O}_Z``.
"""
structure_sheaf(Z::ZeroLocus) = restrict(Z, structure_sheaf(ambient_variety(Z)))
O(Z::ZeroLocus) = structure_sheaf(Z)

"""
    zero_bundle(Z::ZeroLocus) -> ZeroLocusBundle

Return the rank-zero vector bundle on `Z`.
"""
zero_bundle(Z::ZeroLocus) =
  ZeroLocusBundle(
    Z, _AmbientBundlePresentation(Dict{Int,Vector{_AmbientBundle}}())
  )

"""
    line_bundle(Z::ZeroLocus, degree::Integer) -> ZeroLocusBundle
    line_bundle(Z::ZeroLocus, degrees::Vector{<:Integer}) -> ZeroLocusBundle

Restrict the ambient line bundle with the specified Picard degree or degrees
to `Z`.
"""
line_bundle(Z::ZeroLocus, degree::Integer) =
  restrict(Z, line_bundle(ambient_variety(Z), degree))
line_bundle(Z::ZeroLocus, degrees::Vector{<:Integer}) =
  restrict(Z, line_bundle(ambient_variety(Z), degrees))
O(Z::ZeroLocus, degree::Integer) = line_bundle(Z, degree)
O(Z::ZeroLocus, degrees::Vector{<:Integer}) = line_bundle(Z, degrees)

"""
    normal_bundle(Z::ZeroLocus) -> ZeroLocusBundle

Return the normal bundle ``\\mathcal{N}_{Z/X} = \\mathcal{E}|_Z`` of `Z` in its
ambient partial flag variety, where ``\\mathcal{E}`` is the defining bundle.
"""
normal_bundle(Z::ZeroLocus) = restrict(Z, defining_bundle(Z))

"""
    conormal_bundle(Z::ZeroLocus) -> ZeroLocusBundle

Return the conormal bundle ``\\mathcal{N}_{Z/X}^\\vee``.
"""
conormal_bundle(Z::ZeroLocus) = dual(normal_bundle(Z))

"""
    tangent_bundle(Z::ZeroLocus) -> ZeroLocusBundle

Return the tangent bundle of a smooth zero locus. Its ambient
presentation is the normal sequence
``0 \\to \\mathrm{T}_Z \\to \\mathrm{T}_X|_Z \\to \\mathcal{E}|_Z \\to 0``.
"""
function tangent_bundle(Z::ZeroLocus)
  ambient_tangent = filtered_tangent_bundle(ambient_variety(Z))
  n_filtration_steps(ambient_tangent) == 1 &&
    (ambient_tangent = total_bundle(ambient_tangent))
  terms = Dict{Int,Vector{_AmbientBundle}}(
    0 => _AmbientBundle[ambient_tangent],
    1 => _AmbientBundle[defining_bundle(Z)],
  )
  ZeroLocusBundle(Z, _AmbientBundlePresentation(terms))
end

T(Z::ZeroLocus) = tangent_bundle(Z)

"""
    cotangent_bundle(Z::ZeroLocus) -> ZeroLocusBundle

Return the cotangent bundle of a smooth zero locus, represented by the
conormal sequence dual to the tangent presentation.
"""
function cotangent_bundle(Z::ZeroLocus)
  dual(tangent_bundle(Z))
end

"""
    canonical_bundle(Z::ZeroLocus) -> ZeroLocusBundle

Return the canonical bundle computed by adjunction,
``\\omega_Z = (\\omega_X \\otimes \\det \\mathcal{E})|_Z``.
"""
function canonical_bundle(Z::ZeroLocus)
  X = ambient_variety(Z)
  restrict(Z, tensor_product(canonical_bundle(X), det(defining_bundle(Z))))
end

"""Return the dual of [`canonical_bundle(Z)`](@ref)."""
anticanonical_bundle(Z::ZeroLocus) = dual(canonical_bundle(Z))

"""
    twist(F::ZeroLocusBundle, i::Integer, k::Integer=1) -> ZeroLocusBundle
    twist(F::ZeroLocusBundle, degrees::Vector{<:Integer}) -> ZeroLocusBundle

Twist `F` by `O(k)` at the `i`-th marked node of its ambient partial flag
variety, or by the line bundle with the given Picard degrees, matching the
ambient-bundle interface.
"""
function twist(F::ZeroLocusBundle, i::Integer, k::Integer=1)
  X = ambient_variety(F)
  1 <= i <= picard_rank(X) || throw(
    ArgumentError(
      "Index $i out of range. The ambient has $(picard_rank(X)) marked node(s)."
    ),
  )
  degrees = zeros(Int, picard_rank(X))
  degrees[Int(i)] = Int(k)
  tensor_product(F, line_bundle(variety(F), degrees))
end

function twist(F::ZeroLocusBundle, degrees::Vector{<:Integer})
  tensor_product(F, line_bundle(variety(F), degrees))
end

# ═══════════════════════════════════════════════════════════════════════════════
#  Additive invariants and cohomology
# ═══════════════════════════════════════════════════════════════════════════════

# Evaluate the Euler characteristic of an ambient bundle after restriction;
# a filtration contributes the sum of its graded pieces.
_euler_characteristic_on_restriction(Z::ZeroLocus, F::CompletelyReducibleBundle) =
  _euler_characteristic_from_counts(Z, _to_counts(F))

_euler_characteristic_on_restriction(Z::ZeroLocus, F::FilteredBundle) = sum(
  piece -> _euler_characteristic_on_restriction(Z, piece),
  graded_pieces(F);
  init=BigInt(0),
)

"""
    euler_characteristic(F::ZeroLocusBundle) -> BigInt

Compute the Euler characteristic of `F` as the alternating sum of the Euler
characteristics of its ambient presentation. This is exact even when the
individual cohomology groups are not determined by the induced maps.
"""
function euler_characteristic(F::ZeroLocusBundle)
  Z = variety(F)
  sum(
    (isodd(degree) ? -1 : 1) *
    _euler_characteristic_on_restriction(Z, summand) for
    (degree, summands) in F.presentation.terms for summand in summands;
    init=BigInt(0),
  )
end

chi(F::ZeroLocusBundle) = euler_characteristic(F)

# Dispatch an ambient summand to the appropriate restriction LES backend.
function _restriction_cohomology(
  Z::ZeroLocus, F::CompletelyReducibleBundle, var_counter::Ref{Int}
)
  _restrict_to_zero_locus_les(Z, _to_counts(F), var_counter)
end

function _restriction_cohomology(
  Z::ZeroLocus, F::FilteredBundle, var_counter::Ref{Int}
)
  _restrict_to_zero_locus_les(Z, F, var_counter)
end

# Add the restriction cohomologies of all ambient summands in one presentation
# degree; the presentation overload supplies an empty degree when necessary.
function _presentation_term_cohomology(
  Z::ZeroLocus, summands::Vector{_AmbientBundle}, var_counter::Ref{Int}
)
  isempty(summands) && return AffineExpr[AffineExpr(0) for _ in 0:dimension(Z)]
  entries = _restriction_cohomology(Z, first(summands), var_counter)
  for summand in Iterators.drop(summands, 1)
    summand_entries = _restriction_cohomology(Z, summand, var_counter)
    for i in eachindex(entries)
      entries[i] += summand_entries[i]
    end
  end
  entries
end

function _presentation_term_cohomology(
  Z::ZeroLocus, presentation::_AmbientBundlePresentation, degree::Int,
  var_counter::Ref{Int},
)
  _presentation_term_cohomology(
    Z, get(presentation.terms, degree, _AmbientBundle[]), var_counter
  )
end

"""
Compute cohomology from a complex which is exact away from degree zero.

The positive-degree half is reduced to its degree-zero kernel from right to
left. The negative-degree half is reduced to its image in degree zero from
left to right, and the requested bundle is the resulting cokernel.
"""
function _cohomology_from_presentation(F::ZeroLocusBundle, var_counter::Ref{Int})
  Z = variety(F)
  presentation = F.presentation
  isempty(presentation.terms) && return (
    AffineExpr[AffineExpr(0) for _ in 0:dimension(Z)],
    AffineExpr[],
  )

  minimum_degree = min(0, minimum(keys(presentation.terms)))
  maximum_degree = max(0, maximum(keys(presentation.terms)))
  inequalities = AffineExpr[]

  # K_0 = ker(C^0 -> C^1), computed through all positive degrees.
  kernel = _presentation_term_cohomology(
    Z, presentation, maximum_degree, var_counter
  )
  for degree in (maximum_degree - 1):-1:0
    term = _presentation_term_cohomology(Z, presentation, degree, var_counter)
    kernel = les_kernel(term, kernel, var_counter; inequalities)
  end

  minimum_degree == 0 && return (kernel, inequalities)

  # I_0 = im(C^-1 -> C^0), computed as the final cokernel of the negative
  # half. Then 0 -> I_0 -> K_0 -> F -> 0.
  image = _presentation_term_cohomology(Z, presentation, minimum_degree, var_counter)
  for degree in (minimum_degree + 1):-1
    term = _presentation_term_cohomology(Z, presentation, degree, var_counter)
    image = les_cokernel(image, term, var_counter; inequalities)
  end
  (les_cokernel(image, kernel, var_counter; inequalities), inequalities)
end

"""
    cohomology(F::ZeroLocusBundle) -> Cohomology{AffineExpr}

Compute dimension-valued sheaf cohomology from the ambient presentation.
For a smooth complete intersection in projective space, the tangent bundle
cohomology is given by the row of polyvector degree one in
[`hochschild_cohomology`](@ref).
Entries are exact integers where exactness and the available geometric
constraints determine them, and symbolic affine expressions otherwise.

When the zero locus splits as a product and the presentation is
structurally a direct sum of external tensor products, this method first tries
the Künneth formula. Recognition uses the current locus and presentation, not
the constructors that produced them. If no unambiguous factorization is found,
or factor cohomology remains symbolic, computation falls back to the generic
long-exact-sequence backend.

Character-valued cohomology is not defined: a section cutting out a zero locus
is generally not invariant under the ambient group.
"""
function cohomology(F::ZeroLocusBundle)
  Z = variety(F)
  d = dimension(Z)
  is_tangent = F == tangent_bundle(Z)

  if is_tangent && (n_factors(Z) >= 2 || _is_projective_complete_intersection(Z))
    V = hochschild_cohomology(Z)
    tangent_row = AffineExpr[V[1, q] for q in 0:d]
    all(is_determined, tangent_row) && return Cohomology{AffineExpr}(tangent_row, d)
  end

  # Even a single restricted bundle, such as O_Z, can split as an external product.
  kunneth_cohomology = _kunneth_cohomology(F)
  kunneth_cohomology === nothing || return kunneth_cohomology

  # A degree-zero presentation is just a direct sum of restricted ambient
  # bundles, so no presentation LES or extra constraints are needed.
  var_counter = Ref(0)
  if length(F.presentation.terms) == 1 && haskey(F.presentation.terms, 0)
    entries = _presentation_term_cohomology(Z, F.presentation.terms[0], var_counter)
    _normalize_parameters!(entries)
    return Cohomology{AffineExpr}(entries, d)
  end

  entries, inequalities = _cohomology_from_presentation(F, var_counter)
  entry_count = length(entries)
  system = vcat(entries, inequalities)

  # The presentation determines the Euler characteristic in K-theory.
  chi_equation =
    _alternating_sum(@view system[1:entry_count]) - AffineExpr(euler_characteristic(F))
  is_zero_expr(chi_equation) || _apply_equation!(system, chi_equation)
  _propagate_intervals!(system)

  # For a strict Calabi--Yau, H^0(T_Z) = H^0(Omega_Z^{d-1}) = 0.
  if is_tangent && d >= 2 && !is_zero_expr(system[1]) && is_strict_calabi_yau(Z) === true
    _apply_equation!(system, system[1])
    _propagate_intervals!(system)
  end

  entries = system[1:entry_count]
  _normalize_parameters!(entries)
  Cohomology{AffineExpr}(entries, d)
end

"""
    is_restriction_surjective(Z::ZeroLocus, F::CompletelyReducibleBundle) -> Union{Bool,Missing}

Check whether every global section of ``\\mathcal{F}|_Z`` extends to the ambient
variety ``X``, where `F` is a bundle on ``X``.
Returns `true` or `false` when the available cohomology determines
surjectivity, and `missing` when it is inconclusive.

Vanishing of ``\\mathrm{H}^1(X, \\mathcal{F} \\otimes \\mathcal{I}_Z)`` certifies
surjectivity immediately.
Restriction cannot be surjective if
``\\mathrm{h}^1(X, \\mathcal{F} \\otimes \\mathcal{I}_Z) > \\mathrm{h}^1(X, \\mathcal{F})``.
Nonvanishing of the ideal-sheaf group alone does not imply failure.

The kernel of restriction is
``\\mathrm{H}^0(X, \\mathcal{F} \\otimes \\mathcal{I}_Z)``.
When the source, kernel, and target dimensions are determined, rank–nullity
decides surjectivity without assuming ``\\mathrm{H}^1(X, \\mathcal{F}) = 0``.

This uses the same section-free data as [`restrict`](@ref).
It makes no generic maximal-rank assumption.
For a line bundle ``\\mathcal{F}``, it checks that the ambient sections cut out
the complete linear system on `Z`.
[`is_locally_complete`](@ref) applies this check to the defining bundle.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(1); Z = zero_locus(line_bundle(X, 2));

julia> is_restriction_surjective(Z, line_bundle(X, 1))  # linear interpolation at two points
true

julia> is_restriction_surjective(Z, structure_sheaf(X))  # constants do not interpolate
false

julia> X = product(projective_space(1), projective_space(1));

julia> Z = zero_locus(line_bundle(X, [1, 0]));

julia> is_restriction_surjective(Z, line_bundle(X, [1, -2]))
missing
```

In the last example, the divisor of bidegree ``(1,0)`` is a fibre
``Z = \\{p\\} \\times \\mathbb{P}^1`` of the first projection.
The bundle ``\\mathcal{O}_X(1,-2)`` restricts to
``\\mathcal{O}_{\\mathbb{P}^1}(-2)``.
Both spaces of global sections vanish, so restriction is surjective.
The Koszul calculation leaves the dimensions on ``Z`` in the form
``(\\mathrm{h}^0, \\mathrm{h}^1) = (x-1,x)``.
It cannot determine that ``x = 1``, hence the result `missing`.
"""
function is_restriction_surjective(Z::ZeroLocus, F::CompletelyReducibleBundle)
  variety(F) == ambient_variety(Z) || throw(
    ArgumentError("is_restriction_surjective requires a bundle on the ambient variety.")
  )
  codimension(Z) == 0 && return true

  # The cokernel of restriction is the kernel of H¹(X, F ⊗ I_Z) → H¹(X, F).
  ideal_cohomology = _ideal_sheaf_cohomology(Z, F)
  ideal_cohomology[1] == 0 && return true

  # A nonzero kernel is forced if even the lower bound for h¹(F ⊗ I_Z)
  # exceeds h¹(F). All free cohomology parameters are nonnegative.
  H = cohomology(F)
  ideal_cohomology[1].constant > H[1] &&
    all(>=(0), values(ideal_cohomology[1].coeffs)) && return false

  target_dimension = cohomology(restrict(Z, F))[0]
  target_dimension == 0 && return true

  # A larger target rules out surjectivity even if the kernel dimension is unknown.
  is_determined(target_dimension) && target_dimension.constant > H[0] && return false

  # The kernel of restriction consists of the sections vanishing on Z.
  image_dimension = H[0] - ideal_cohomology[0]
  # The two cohomology computations assign their symbolic parameters independently.
  is_determined(image_dimension) && is_determined(target_dimension) || return missing
  image_dimension == target_dimension
end

"""
    is_locally_complete(Z::ZeroLocus) -> Union{Bool,Missing}

Check whether varying the defining section induces every abstract
infinitesimal deformation of the smooth regular zero locus `Z`.

Returns `true` when ``\\mathrm{H}^1(Z, \\mathrm{T}_X|_Z) = 0`` and
[`is_restriction_surjective`](@ref) certifies that sections of the defining
bundle ``\\mathcal{E}`` restrict surjectively to `Z`.
A sufficient condition for the latter is
``\\mathrm{H}^1(X, \\mathcal{E} \\otimes \\mathcal{I}_Z) = 0``, where ``X`` is the ambient variety.
Returns `false` when both dimensions are determined and
``\\mathrm{h}^1(Z, \\mathrm{T}_X|_Z) > \\mathrm{h}^1(Z, \\mathcal{E}|_Z)``.
The normal sequence then forces a nonzero cokernel of the Kodaira–Spencer map,
so some abstract infinitesimal deformations cannot come from varying sections.
If these tests are inconclusive, returns `true` when [`is_rigid`](@ref)
proves that `Z` has no infinitesimal deformations, and `missing` otherwise.
Zero-dimensional smooth loci and the ambient flag variety itself are rigid.

The restriction and normal sequences give the Kodaira–Spencer map

```math
\\begin{equation}
\\mathrm{H}^0(X, \\mathcal{E})
\\longrightarrow \\mathrm{H}^0(Z, \\mathcal{E}|_Z)
\\longrightarrow \\mathrm{H}^1(Z, \\mathrm{T}_Z).
\\end{equation}
```

When both arrows are surjective, the
[Kodaira–Spencer completeness theorem](https://doi.org/10.1007/s13373-015-0070-1)
(Corollary 157) applies to the smooth base of regular sections.
For the negative certificate, the cokernel of the second arrow is the kernel of
``\\mathrm{H}^1(Z, \\mathrm{T}_X|_Z) \\to \\mathrm{H}^1(Z, \\mathcal{E}|_Z)``.
The strict dimension inequality forces that kernel to be nonzero without
determining the map's rank.
The ideal-sheaf twist is computed from the Koszul resolution with its
``\\mathcal{E}`` term omitted, in the full ambient cohomological range.
The actual filtered tangent bundle is used on a general partial flag variety.

The tests require no chosen section, generic maximal-rank assumption, or
unobstructedness assumption. They apply to every smooth regular section
for which the required cohomology is forced by the recorded data.
Smoothness and regularity of the zero locus are assumed, as for
[`tangent_bundle(::ZeroLocus)`](@ref).

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> Z = zero_locus(line_bundle(projective_space(4), 5));

julia> is_locally_complete(Z)
true

julia> K3 = zero_locus(line_bundle(projective_space(3), 4));

julia> is_locally_complete(K3)
false

julia> X = OGr(2, 7); Y = zero_locus(symmetric_power(spinor_bundle(X), 2));

julia> is_locally_complete(Y)
false
```
"""
function is_locally_complete(Z::ZeroLocus)
  # Both a finite smooth scheme and the ambient flag variety are rigid.
  (dimension(Z) == 0 || codimension(Z) == 0) && return true

  X = ambient_variety(Z)
  ambient_h1 = cohomology(restrict(Z, filtered_tangent_bundle(X)))[1]
  if ambient_h1 == 0
    is_restriction_surjective(Z, defining_bundle(Z)) === true && return true
  elseif is_determined(ambient_h1)
    normal_h1 = cohomology(normal_bundle(Z))[1]
    is_determined(normal_h1) && ambient_h1.constant > normal_h1.constant && return false
  end

  # Even if some sections do not extend, the Kodaira–Spencer map is
  # surjective whenever its target H¹(Z, T_Z) vanishes.
  is_rigid(Z) === true && return true
  return missing
end

"""
    is_rigid(X::PartialFlagVariety) -> Bool
    is_rigid(Z::ZeroLocus) -> Union{Bool,Missing}

Test infinitesimal rigidity. Return `true` if the tangent cohomology in
degree one vanishes, `false` if it is provably nonzero, and `missing` if
the computation is inconclusive. A nonzero first-order deformation may be
obstructed in higher order.

Partial flag varieties are infinitesimally rigid by Bott's theorem.
For a smooth regular zero locus in an ambient variety of Picard rank one,
`fano_index(Z) >= dimension(Z)` identifies projective spaces and smooth
quadrics by the [Kobayashi–Ochiai theorem](https://doi.org/10.1215/kjm/1250523432).

Otherwise the test uses [`cohomology`](@ref) of the tangent bundle.
For smooth complete intersections in projective space,
[`twisted_hodge_numbers`](@ref) determines this cohomology exactly.
When the result is symbolic, a positive lower bound for h¹(T) or
h¹(T) − h⁰(T) also certifies `false`.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> is_rigid(Gr(2, 5))
true

julia> P = projective_space(4);

julia> is_rigid(zero_locus(line_bundle(P, 2)))
true

julia> is_rigid(zero_locus(line_bundle(P, 3)))
false

julia> S = spinor_bundle(OGr(3, 10), :plus);

julia> is_rigid(zero_locus(S + S))
missing
```

Frassineti and Manivel list the last example in Table 2 of
[*Spinorial Fano manifolds*](https://arxiv.org/abs/2605.28712) and prove
its local rigidity in Theorem A. Here the computation leaves the rank of
the map on global sections in the normal sequence undetermined.
"""
function is_rigid(::PartialFlagVariety)
  return true
end

function is_rigid(Z::ZeroLocus)
  (dimension(Z) == 0 || codimension(Z) == 0) && return true

  # Adjunction gives a multiple of the restricted ample generator.
  # Kobayashi–Ochiai applies even if the Picard rank jumps on Z.
  if picard_rank(ambient_variety(Z)) == 1 && fano_index(Z) >= dimension(Z)
    return true
  end

  H = cohomology(tangent_bundle(Z))
  is_determined(H[1]) && return H[1] == 0

  # Both h⁰(T) and every free cohomology parameter are nonnegative.
  for lower_bound in (H[1], H[1] - H[0])
    lower_bound.constant > 0 && all(>=(0), values(lower_bound.coeffs)) && return false
  end
  return missing
end

function Base.show(io::IO, F::ZeroLocusBundle)
  print(io, "Bundle(rank $(rank(F)) on ")
  show(io, variety(F))
  print(io, ")")
end
