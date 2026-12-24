# ═══════════════════════════════════════════════════════════════════════════════
#  ExceptionalCollections — exceptional objects on G/P and its zero loci
#
#  Implements predicates for exceptionality and standard constructions:
#
#   Predicates
#   - is_exceptional            check Ext*(E, E) = k in degree 0
#   - is_exceptional_pair       check RHom(F, E) = 0
#   - is_strong_exceptional_pair  check Hom(E,F) free + Ext^{>0}(E,F)=0
#   - is_exceptional_sequence   pairwise exceptionality
#   - is_strong_exceptional_sequence  pairwise strong exceptionality
#   - is_full_length_exceptional_sequence  exceptional of length χ(X)
#
#   Standard collections
#   - beilinson_collection      O, O(1), ..., O(n) on ℙⁿ
#   - kapranov_collection       Kapranov's collection on Q^n and Gr(k,n)
#   - schur_functor             Σ^α(E) for an irreducible E (Type A, Gr)
#   - kapranov_bundles_grassmannian  all Σ^α U^∨ bundles on Gr(k,n)
# ═══════════════════════════════════════════════════════════════════════════════

export is_exceptional, is_exceptional_pair, is_strong_exceptional_pair
export is_exceptional_sequence, is_strong_exceptional_sequence
export is_full_length_exceptional_sequence
export beilinson_collection, beilinson_collection_dual
export kapranov_collection
export schur_functor, kapranov_bundles_grassmannian

const _SEQUENCE_STATUS_CACHE = let b = _default_cache_budget()
  LRU{Vector{Bundle},NTuple{2,Union{Bool,Missing}}}(;
    maxsize=_cache_maxsize(b, _DEFAULT_STRUCTURAL_FRAC * 0.1),
    by=Base.summarysize,
  )
end

# ═══════════════════════════════════════════════════════════════════════════════
#  Exceptionality predicates
# ═══════════════════════════════════════════════════════════════════════════════

"""
    is_exceptional(E::Bundle) -> Union{Bool,Missing}

Check whether `E` is an exceptional object on its base variety.
Accept a completely reducible or filtered homogeneous bundle, or a bundle
already defined on a zero locus.

An object `E` is **exceptional** if:
- ``\\operatorname{Hom}(\\mathcal{E}, \\mathcal{E}) = \\mathbb{C}``  (i.e., ``\\mathrm{h}^0(\\mathcal{E}^\\vee \\otimes \\mathcal{E}) = 1``), and
- ``\\operatorname{Ext}^i(\\mathcal{E}, \\mathcal{E}) = 0`` for all ``i > 0``  (i.e., ``\\mathrm{h}^i(\\mathcal{E}^\\vee \\otimes \\mathcal{E}) = 0``).

Uses Borel–Weil–Bott to compute cohomology of ``\\mathcal{E}^\\vee \\otimes \\mathcal{E}``.
For a [`FilteredBundle`](@ref), use the spectral sequence of the filtration,
and for a [`ZeroLocusBundle`](@ref) its ambient presentation and the Koszul
resolution. Return `true` when the required dimensions are certified, `false`
when they are ruled out and `missing` when the computation is inconclusive.
A [`CompletelyReducibleBundle`](@ref) never gives `missing`.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(3);

julia> is_exceptional(structure_sheaf(X))
true

julia> is_exceptional(line_bundle(X, 2))
true
```
"""
is_exceptional(E::Bundle) = _matches_cohomology(cohomology(dual(E) ⊗ E).entries, 1)

"""
    is_exceptional_pair(E::Bundle, F::Bundle) -> Union{Bool,Missing}

Check whether `(E, F)` is an **exceptional pair**: ``\\operatorname{RHom}(\\mathcal{F}, \\mathcal{E}) = 0``,
i.e., ``\\mathrm{H}^i(X,\\, \\mathcal{F}^\\vee \\otimes \\mathcal{E}) = 0`` for all ``i \\geq 0``,
where ``X`` is their common base variety.

Note: this is the orthogonality condition; the pair is ordered so that
``(\\mathcal{E}_i, \\mathcal{E}_j)`` is an exceptional pair for ``i < j`` in an exceptional
sequence ``\\langle \\mathcal{E}_1, \\ldots, \\mathcal{E}_n \\rangle``.
The bundles must live on the same variety. Ambient bundles must be explicitly
restricted before pairing them with bundles on a zero locus.
Return `missing` if [`is_acyclic`](@ref) cannot decide vanishing.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(3);

julia> O0 = structure_sheaf(X);

julia> O1 = line_bundle(X, 1);

julia> is_exceptional_pair(O0, O1)
true
```
"""
function is_exceptional_pair(E::Bundle, F::Bundle)
  variety(E) == variety(F) ||
    throw(ArgumentError("Exceptionality requires bundles on the same variety."))
  # Ext^i(F, E) = H^i(F^∨ ⊗ E)
  return is_acyclic(dual(F) ⊗ E)
end

"""
    is_strong_exceptional_pair(E::Bundle, F::Bundle) -> Union{Bool,Missing}

Check whether `(E, F)` is a **strong exceptional pair**:
- ``\\operatorname{Ext}^i(\\mathcal{F}, \\mathcal{E}) = 0`` for all ``i`` (i.e., ``(\\mathcal{E}, \\mathcal{F})`` is an exceptional pair), and
- ``\\operatorname{Ext}^i(\\mathcal{E}, \\mathcal{F}) = 0`` for all ``i > 0`` (only ``\\operatorname{Hom}(\\mathcal{E}, \\mathcal{F})`` can be nonzero).

Both bundles must live on the same variety. Return `false` if either condition
fails and `missing` if neither fails but at least one is undecided.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(3);

julia> O0 = structure_sheaf(X);

julia> O1 = line_bundle(X, 1);

julia> is_strong_exceptional_pair(O0, O1)
true
```
"""
function is_strong_exceptional_pair(E::Bundle, F::Bundle)
  pair = is_exceptional_pair(E, F)
  pair === false && return false
  return pair & _has_no_positive_exts(E, F)
end

_has_no_positive_exts(E::Bundle, F::Bundle) =
  _matches_cohomology(@view(cohomology(dual(E) ⊗ F).entries[2:end]), 0)

"""
    is_exceptional_sequence(Es::Vector{<:CompletelyReducibleBundle}) -> Bool

Check whether `Es = [E₁, ..., Eₙ]` is an **exceptional sequence**:
- Each ``\\mathcal{E}_i`` is exceptional (``\\operatorname{Ext}^\\bullet(\\mathcal{E}_i, \\mathcal{E}_i) = \\mathbb{C}``), and
- ``(\\mathcal{E}_i, \\mathcal{E}_j)`` is an exceptional pair (``\\operatorname{RHom}(\\mathcal{E}_j, \\mathcal{E}_i) = 0``) for all ``i < j``.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(3);

julia> Es = [line_bundle(X, k) for k in 0:3];

julia> is_exceptional_sequence(Es)
true
```
"""
function is_exceptional_sequence(Es::Vector{<:CompletelyReducibleBundle})
  n = length(Es)
  all(is_exceptional, Es) &&
    all(is_exceptional_pair(Es[i], Es[j]) for i in 1:n for j in (i + 1):n)
end

"""
    is_strong_exceptional_sequence(Es::Vector{<:CompletelyReducibleBundle}) -> Bool

Check whether `Es = [E₁, ..., Eₙ]` is a **strong exceptional sequence**:
- Each ``\\mathcal{E}_i`` is exceptional, and
- ``(\\mathcal{E}_i, \\mathcal{E}_j)`` is a strong exceptional pair for all ``i < j``.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(3);

julia> Es = [line_bundle(X, k) for k in 0:3];

julia> is_strong_exceptional_sequence(Es)
true
```
"""
function is_strong_exceptional_sequence(Es::Vector{<:CompletelyReducibleBundle})
  n = length(Es)
  all(is_exceptional, Es) &&
    all(is_strong_exceptional_pair(Es[i], Es[j]) for i in 1:n for j in (i + 1):n)
end

"""
    is_full_length_exceptional_sequence(Es::AbstractVector{<:Bundle}) -> Union{Bool,Missing}

Check whether `Es` is an exceptional sequence that has the length of a full
one on the variety ``X`` on which the bundles live. A full exceptional sequence
exists only if the Hodge diamond of ``X`` is diagonal, and its length is then
the topological Euler characteristic
``\\chi(X) = \\sum_p \\mathrm{h}^{p,p}(X)``. For ``\\mathrm{G}/\\mathrm{P}`` the
Hodge diamond is diagonal and ``\\chi(X)`` is the number of Schubert cells,
the rank of the Grothendieck group.

The test does not certify fullness in the derived category.

Return `false` if the length differs from ``\\chi(X)``, if an off-diagonal
Hodge number of a zero locus is nonzero, or if the sequence is not
exceptional. Otherwise return `missing` if the Hodge numbers or exceptionality
are undecided, and `true` if both are certified. The bundles must live on the
same variety. The sequence must not be empty, since an empty sequence does not
determine its variety.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(3);

julia> Es = [line_bundle(X, k) for k in 0:3];

julia> is_full_length_exceptional_sequence(Es)
true
```
"""
function is_full_length_exceptional_sequence(Es::AbstractVector{<:Bundle})
  isempty(Es) &&
    throw(ArgumentError("An empty sequence does not determine its variety."))
  X = _common_variety(Es)
  length(Es) == euler_characteristic(X) || return false
  diagonal = _has_diagonal_hodge_diamond(X)
  diagonal === false && return false
  return diagonal & is_exceptional_sequence(Es)
end

# Off-diagonal Hodge numbers rule out a full exceptional sequence, and make
# the Euler characteristic differ from the sum of the diagonal.
_has_diagonal_hodge_diamond(::PartialFlagVariety) = true
function _has_diagonal_hodge_diamond(Z::ZeroLocus)
  H = hodge_numbers(Z)
  all(_has_dimension(H[p, q], 0) for p in axes(H, 1), q in axes(H, 2) if p != q)
end

# The variety on which all bundles of a nonempty sequence live.
function _common_variety(Es::AbstractVector{<:Bundle})
  X = variety(first(Es))
  all(E -> variety(E) == X, Es) ||
    throw(ArgumentError("An exceptional sequence requires bundles on the same variety."))
  return X
end

# ═══════════════════════════════════════════════════════════════════════════════
#  Beilinson collection on ℙⁿ
# ═══════════════════════════════════════════════════════════════════════════════

"""
    beilinson_collection(X::PartialFlagVariety) -> Vector{CompletelyReducibleBundle}

The **Beilinson exceptional collection** on projective space ``\\mathbb{P}^n``:

``\\langle \\mathcal{O}, \\mathcal{O}(1), \\ldots, \\mathcal{O}(n) \\rangle``

This is a full strong exceptional collection on ``\\mathbb{P}^n``.

`X` must be a **type-A** projective space, i.e. ``\\mathrm{A}_n/\\mathrm{P}_1`` or
``\\mathrm{A}_n/\\mathrm{P}_n``. Beilinson's construction is intrinsically type A, so the
other models of ``\\mathbb{P}^n`` recognised by `is_projective_space`
(``\\mathrm{C}_n/\\mathrm{P}_1``, ``\\mathrm{B}_2/\\mathrm{P}_2``, ``\\mathrm{D}_3/\\mathrm{P}_2``,
``\\mathrm{D}_3/\\mathrm{P}_3``) are rejected.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(3);

julia> Es = beilinson_collection(X);

julia> length(Es)
4

julia> all(is_exceptional, Es)
true
```
"""
function beilinson_collection(X::PartialFlagVariety)
  is_projective_space(X) || throw(ArgumentError(
    "beilinson_collection requires a projective space ℙⁿ"))
  dynkin_type(X) <: TypeA || throw(
    ArgumentError(
      "beilinson_collection is only implemented for type-A ℙⁿ; got a non-type-A " *
      "model of projective space (Cₙ/P₁, B₂/P₂, D₃/P₂, or D₃/P₃)"),
  )
  n = dimension(X)   # = rank(DT) = n for ℙⁿ
  [line_bundle(X, k) for k in 0:n]
end

"""
    beilinson_collection_dual(X::PartialFlagVariety) -> Vector{CompletelyReducibleBundle}

The **dual Beilinson exceptional collection** on ``\\mathbb{P}^n``:

``\\langle \\Omega^n(n), \\Omega^{n-1}(n-1), \\ldots, \\Omega^1(1), \\mathcal{O} \\rangle``

where ``\\Omega^k(k) = \\bigwedge\\nolimits^k \\Omega^1_{\\mathbb{P}^n} \\otimes \\mathcal{O}(k)``.

`X` must be a **type-A** projective space, i.e. ``\\mathrm{A}_n/\\mathrm{P}_1`` or
``\\mathrm{A}_n/\\mathrm{P}_n``. The construction is intrinsically type A: for the other
models of ``\\mathbb{P}^n`` recognised by `is_projective_space`
(``\\mathrm{C}_n/\\mathrm{P}_1``, ``\\mathrm{B}_2/\\mathrm{P}_2``, ``\\mathrm{D}_3/\\mathrm{P}_2``,
``\\mathrm{D}_3/\\mathrm{P}_3``) the homogeneous cotangent bundle does not reproduce
``\\Omega^k(k)``, so they are rejected.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(3);

julia> Es = beilinson_collection_dual(X);

julia> length(Es)
4

julia> all(is_exceptional, Es)
true
```
"""
function beilinson_collection_dual(X::PartialFlagVariety)
  is_projective_space(X) || throw(ArgumentError(
    "beilinson_collection_dual requires a projective space ℙⁿ"))
  dynkin_type(X) <: TypeA || throw(
    ArgumentError(
      "beilinson_collection_dual is only implemented for type-A ℙⁿ; got a " *
      "non-type-A model of projective space (Cₙ/P₁, B₂/P₂, D₃/P₂, or D₃/P₃)"),
  )
  n = dimension(X)
  Omega = cotangent_bundle(X)
  # Omega^k(k) = ∧^k Omega ⊗ O(k) for k = n, …, 1, followed by O.
  collection = CompletelyReducibleBundle[
    twist(exterior_power(Omega, k), 1, k) for k in n:-1:1
  ]
  push!(collection, structure_sheaf(X))
end

# ═══════════════════════════════════════════════════════════════════════════════
#  Kapranov collection on quadrics
# ═══════════════════════════════════════════════════════════════════════════════

"""
    kapranov_collection(X::PartialFlagVariety) -> Vector{CompletelyReducibleBundle}

The **Kapranov exceptional collection** on a smooth quadric ``Q^n``.

- **Odd quadric** ``Q^{2m-1}`` (``\\mathrm{B}_m/\\mathrm{P}_1``):
  ``\\langle \\mathcal{O},\\; \\Sigma,\\; \\mathcal{O}(1),\\; \\ldots,\\; \\mathcal{O}(n-1) \\rangle``
  where ``\\Sigma`` is the spinor bundle.
- **Even quadric** ``Q^{n}`` (``\\mathrm{D}_{n/2+1}/\\mathrm{P}_1``):
  ``\\langle \\mathcal{O},\\; \\Sigma^+,\\; \\Sigma^-,\\; \\mathcal{O}(1),\\; \\ldots,\\; \\mathcal{O}(n-1) \\rangle``
  where ``\\Sigma^\\pm`` are the two half-spinor bundles.

`X` must be a quadric (``\\mathrm{B}_m/\\mathrm{P}_1`` or ``\\mathrm{D}_m/\\mathrm{P}_1``).

# References
- M. Kapranov, *On the derived categories of coherent sheaves on some homogeneous
  spaces*, Invent. Math. 92 (1988), 479–508.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = quadric(5);  # Q^5 = B_3/P_1

julia> Es = kapranov_collection(X);

julia> length(Es)
6

julia> is_full_length_exceptional_sequence(Es)
true
```
"""
function kapranov_collection(X::PartialFlagVariety)
  is_quadric(X) || throw(ArgumentError(
    "kapranov_collection requires a quadric (B_m/P_1 or D_m/P_1)"
  ))
  DT = dynkin_type(X)
  n = dimension(X)
  result = CompletelyReducibleBundle[]

  if DT <: TypeB
    # Q^{2m-1}: ⟨O, Σ, O(1), ..., O(n-1)⟩  (n+1 bundles = χ(Q^n))
    push!(result, structure_sheaf(X))
    push!(result, spinor_bundle(X))
    for k in 1:(n - 1)
      push!(result, line_bundle(X, k))
    end
  elseif DT <: TypeD
    # Q^n (n even): ⟨O, Σ⁺, Σ⁻, O(1), ..., O(n-1)⟩  (n+2 bundles = χ(Q^n))
    push!(result, structure_sheaf(X))
    push!(result, spinor_bundle(X, :plus))
    push!(result, spinor_bundle(X, :minus))
    for k in 1:(n - 1)
      push!(result, line_bundle(X, k))
    end
  end
  result
end

# ═══════════════════════════════════════════════════════════════════════════════
#  Schur functor on Type-A Grassmannians
# ═══════════════════════════════════════════════════════════════════════════════

"""
    schur_functor(X::PartialFlagVariety, partition::Vector{<:Integer})
        -> CompletelyReducibleBundle

The Schur functor ``\\Sigma^\\alpha \\mathcal{U}^\\vee`` on the Grassmannian
``\\mathrm{Gr}(k, n) = \\mathrm{A}_{n-1}/\\mathrm{P}_k``, where ``\\alpha`` is a Young diagram
with rows given by `partition`.

The partition must fit in a ``k \\times (n-k)`` box:
rows ``\\alpha_1 \\geq \\alpha_2 \\geq \\ldots \\geq \\alpha_k \\geq 0``, all ``\\leq n-k``.

The ambient weight in ``\\mathrm{A}_{n-1}`` is
```math
\\lambda = \\sum_{i=1}^{k-1} (\\alpha_i - \\alpha_{i+1})\\,\\omega_i + \\alpha_k\\,\\omega_k
```
where ``\\omega_1, \\ldots, \\omega_k`` are the first ``k`` fundamental weights of
``\\mathrm{A}_{n-1}`` (corresponding to the semisimple ``\\mathrm{A}_{k-1}``-part of the Levi at nodes
``1, \\ldots, k-1`` and the central character at the marked node ``k``).

`X` must be a Type-A generalized Grassmannian.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> # Σ^{(1,0)} U^∨ = U^∨  (rank 2)
       E = schur_functor(X, [1, 0]);

julia> rank(E)
2

julia> # Σ^{(1,1)} U^∨ = det(U^∨) = O(1)  (rank 1)
       L1 = schur_functor(X, [1, 1]);

julia> rank(L1)
1
```
"""
function schur_functor(
  X::PartialFlagVariety,
  partition::Vector{<:Integer},
)
  DT = dynkin_type(X)
  marked = marked_nodes(X)
  DT <: TypeA || throw(ArgumentError(
    "schur_functor is only implemented for Type A Grassmannians"
  ))
  length(marked) == 1 || throw(
    ArgumentError(
      "schur_functor requires a generalized Grassmannian (one marked node)"
    ),
  )

  k = Int(marked[1])     # Gr(k, n) → marked node k
  n = rank(DT) + 1       # = n  (since rank(A_{n-1}) = n-1)
  nk = n - k             # n - k

  # Pad/truncate partition to length k
  α = zeros(Int, k)
  for i in 1:min(length(partition), k)
    α[i] = Int(partition[i])
  end

  # Validate
  issorted(α; rev=true) || throw(ArgumentError(
    "Partition must be weakly decreasing, got $partition"
  ))
  all(>=(0), α) || throw(ArgumentError("Partition entries must be ≥ 0"))
  α[1] <= nk || throw(
    ArgumentError(
      "Partition $(partition) does not fit in a $k × $nk box (max row length = $(α[1]) > $nk)"
    ),
  )

  # Compute ambient weight using the GL(k) Schur functor formula.
  # The Levi of P_k in A_{n-1} has semisimple part A_{k-1} sitting at nodes 1,...,k-1,
  # with central character at the marked node k.
  # For partition α = (α₁ ≥ ... ≥ α_k ≥ 0), the ambient weight is:
  #   λ = Σᵢ₌₁ᵏ⁻¹ (αᵢ - αᵢ₊₁) · ωᵢ  +  α_k · ω_k
  # (nodes 1,...,k of A_{n-1})
  R = rank(DT)  # = n-1
  coeffs = zeros(Int, R)
  for i in 1:(k - 1)
    diff = α[i] - α[i + 1]
    if diff != 0
      coeffs[i] = diff  # node i of A_{n-1}
    end
  end
  if α[k] != 0
    coeffs[k] = α[k]    # marked node k (central character = α_k · ω_k)
  end

  CompletelyReducibleBundle(X, coeffs)
end

"""
    schur_functor(X::PartialFlagVariety, partition::NTuple) -> CompletelyReducibleBundle

Schur functor accepting a tuple partition. See also the vector version.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> rank(schur_functor(X, (2, 0)))  # Sym²(U^∨)
3
```
"""
function schur_functor(X::PartialFlagVariety, partition::NTuple{K,<:Integer}) where {K}
  schur_functor(X, collect(Int, partition))
end

# Zero-length partition = structure sheaf
function schur_functor(X::PartialFlagVariety, partition::Tuple{})
  structure_sheaf(X)
end

# ═══════════════════════════════════════════════════════════════════════════════
#  Kapranov collection on Grassmannians
# ═══════════════════════════════════════════════════════════════════════════════

"""
    kapranov_bundles_grassmannian(X::PartialFlagVariety) -> Vector{CompletelyReducibleBundle}

All Schur functor bundles ``\\Sigma^\\alpha \\mathcal{U}^\\vee``
on ``\\mathrm{Gr}(k, n)``, ordered by ``|\\alpha| = 0, 1, 2, \\ldots``
(lexicographically within each degree).

These form **Kapranov's full exceptional collection** on ``\\mathrm{Gr}(k, n)``:
the ``\\binom{n}{k}`` bundles indexed by all Young diagrams fitting in a
``k \\times (n-k)`` box.

`X` must be a Type-A generalized Grassmannian.

# References
- M. Kapranov, *On the derived categories of coherent sheaves on some
  homogeneous spaces*, 1988.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 4);

julia> Es = kapranov_bundles_grassmannian(X);

julia> length(Es)
6

julia> euler_characteristic(X)
6
```
"""
function kapranov_bundles_grassmannian(
  X::PartialFlagVariety
)
  DT = dynkin_type(X)
  marked = marked_nodes(X)
  DT <: TypeA || throw(ArgumentError(
    "kapranov_bundles_grassmannian requires a Type-A Grassmannian"
  ))
  length(marked) == 1 || throw(
    ArgumentError(
      "kapranov_bundles_grassmannian requires a generalized Grassmannian"
    ),
  )

  k = Int(marked[1])
  n = rank(DT) + 1
  nk = n - k

  # Enumerate all Young diagrams fitting in k × (n-k) box
  partitions = _partitions_in_box(k, nk)

  [schur_functor(X, α) for α in partitions]
end

"""
    _partitions_in_box(k::Int, m::Int) -> Vector{Vector{Int}}

All weakly-decreasing integer sequences ``\\alpha_1 \\geq \\ldots \\geq \\alpha_k \\geq 0``
with ``\\alpha_1 \\leq m``, enumerated in lexicographic order of the tuple.
These are all Young diagrams fitting in a ``k \\times m`` box.
"""
function _partitions_in_box(k::Int, m::Int)
  result = Vector{Int}[]
  _partitions_in_box_helper!(result, Int[], k, m)
  result
end

function _partitions_in_box_helper!(
  result::Vector{Vector{Int}},
  current::Vector{Int},
  remaining::Int,
  max_val::Int,
)
  if remaining == 0
    push!(result, copy(current))
    return nothing
  end
  for v in 0:max_val
    push!(current, v)
    _partitions_in_box_helper!(result, current, remaining - 1, v)
    pop!(current)
  end
end

# ═══════════════════════════════════════════════════════════════════════════════
#  Exceptionality predicates on zero loci
#
#  These methods take bundles on the ambient variety X and check
#  exceptionality of their restrictions to the zero locus Z ⊂ X,
#  using the Koszul resolution to compute Ext groups on Z.
# ═══════════════════════════════════════════════════════════════════════════════

"""
    is_exceptional(E::CompletelyReducibleBundle, Z::ZeroLocus) -> Union{Bool,Missing}

Check whether the restriction ``\\mathcal{E}|_Z`` is an exceptional object on the
zero locus ``Z``.

Return `true` if the self-Ext groups have dimensions ``(1,0,\\ldots,0)``,
`false` if these dimensions are ruled out, and `missing` if the Koszul
computation is inconclusive.
"""
function is_exceptional(E::CompletelyReducibleBundle, Z::ZeroLocus)
  is_exceptional(restrict(Z, E))
end

"""
    is_exceptional_pair(E::CompletelyReducibleBundle, F::CompletelyReducibleBundle,
                        Z::ZeroLocus) -> Union{Bool,Missing}

Check whether ``(\\mathcal{E}|_Z, \\mathcal{F}|_Z)`` is an exceptional pair on the zero locus ``Z``:
``\\operatorname{RHom}(\\mathcal{F}|_Z, \\mathcal{E}|_Z) = 0``.

Return `missing` if [`is_acyclic`](@ref) cannot decide vanishing.
"""
function is_exceptional_pair(
  E::CompletelyReducibleBundle,
  F::CompletelyReducibleBundle,
  Z::ZeroLocus,
)
  is_exceptional_pair(restrict(Z, E), restrict(Z, F))
end

"""
    is_strong_exceptional_pair(E::CompletelyReducibleBundle, F::CompletelyReducibleBundle,
                                Z::ZeroLocus) -> Union{Bool,Missing}

Check whether ``(\\mathcal{E}|_Z, \\mathcal{F}|_Z)`` is a strong exceptional pair on ``Z``:
``\\operatorname{RHom}(\\mathcal{F}|_Z, \\mathcal{E}|_Z) = 0`` and
``\\operatorname{Ext}^{>0}(\\mathcal{E}|_Z, \\mathcal{F}|_Z) = 0``.

Return `false` if either condition fails and `missing` if neither fails
but at least one is undecided.
"""
function is_strong_exceptional_pair(
  E::CompletelyReducibleBundle,
  F::CompletelyReducibleBundle,
  Z::ZeroLocus,
)
  is_strong_exceptional_pair(restrict(Z, E), restrict(Z, F))
end

function _exceptional_sequence_status(Es::AbstractVector{<:Bundle})
  isempty(Es) || _common_variety(Es)
  # The key includes each bundle and its variety. Copy the vector so
  # reordering the caller's collection cannot mutate a stored cache key.
  key = collect(Bundle, Es)
  get!(_SEQUENCE_STATUS_CACHE, key) do
    _exceptional_sequence_status_uncached(key)
  end
end

function _exceptional_sequence_status_uncached(Es::Vector{Bundle})
  objects = all(is_exceptional, Es)
  objects === false && return (false, false)

  pairs = ((Es[i], Es[j]) for i in eachindex(Es) for j in (i + 1):length(Es))
  exceptional = objects & all(is_exceptional_pair(E, F) for (E, F) in pairs)
  exceptional === false && return (false, false)

  strong = exceptional & all(_has_no_positive_exts(E, F) for (E, F) in pairs)
  return (exceptional, strong)
end

"""
    is_exceptional_sequence(Es::Vector{<:CompletelyReducibleBundle},
                            Z::ZeroLocus) -> Union{Bool,Missing}

Check whether the restrictions ``\\mathcal{E}_i|_Z`` form an exceptional sequence on ``Z``.
If any object or pair fails its test, return `false`. Otherwise return
`true` if all tests succeed and `missing` if any is undecided.
"""
function is_exceptional_sequence(
  Es::Vector{<:CompletelyReducibleBundle},
  Z::ZeroLocus,
)
  is_exceptional_sequence(ZeroLocusBundle[restrict(Z, E) for E in Es])
end

"""
    is_strong_exceptional_sequence(Es::Vector{<:CompletelyReducibleBundle},
                                    Z::ZeroLocus) -> Union{Bool,Missing}

Check whether the restrictions ``\\mathcal{E}_i|_Z`` form a strong exceptional sequence on ``Z``.
Return `false` if exceptionality fails or a higher forward Ext group is
provably nonzero. Return `missing` if the remaining checks are inconclusive.
"""
function is_strong_exceptional_sequence(
  Es::Vector{<:CompletelyReducibleBundle},
  Z::ZeroLocus,
)
  is_strong_exceptional_sequence(ZeroLocusBundle[restrict(Z, E) for E in Es])
end

"""
    is_exceptional_sequence(Es::AbstractVector{<:Bundle}) -> Union{Bool,Missing}

Check whether bundles on one variety form an exceptional sequence. They may be
filtered bundles or bundles already defined on a zero locus. All bundles must
live on the same variety; restrict ambient bundles explicitly with
[`restrict`](@ref).

Return `false` if an object or pair fails its test. Otherwise return `missing`
if any test is undecided and `true` if all tests succeed.
The empty sequence is exceptional.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> Z = zero_locus(line_bundle(projective_space(4), 3));

julia> is_exceptional_sequence([structure_sheaf(Z), line_bundle(Z, 1)])
true
```
"""
function is_exceptional_sequence(Es::AbstractVector{<:Bundle})
  first(_exceptional_sequence_status(Es))
end

"""
    is_strong_exceptional_sequence(Es::AbstractVector{<:Bundle}) -> Union{Bool,Missing}

Check whether bundles on one variety form a strong exceptional sequence.
In addition to exceptionality, all forward higher Ext groups must vanish.
A nonzero higher Ext group rules out strong exceptionality even when another
test returns `missing`. The empty sequence is strong exceptional.
"""
function is_strong_exceptional_sequence(Es::AbstractVector{<:Bundle})
  last(_exceptional_sequence_status(Es))
end
