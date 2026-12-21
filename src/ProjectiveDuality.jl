export projective_dual_degree, projective_dual_codimension, projective_dual_defect

struct _ProjectiveDualData
  degree::Union{Nothing,BigInt}
  defect::Union{Nothing,Int}
end

const _EMPTY_DUAL = _ProjectiveDualData(nothing, nothing)

# Key by the defining bundle and the embedding. Keeping the ZeroLocus itself
# would retain its lazily computed Koszul exterior powers as well.
const _PROJECTIVE_DUAL_CACHE = LRU{
  NTuple{2,CompletelyReducibleBundle},Tuple{_ProjectiveDualData,Int}
}(;
  maxsize=_cache_maxsize(_default_cache_budget(), _DEFAULT_STRUCTURAL_FRAC * 0.05), by=last
)

function _compute_projective_dual_data(X, E, L)
  n = dimension(X)
  # A general section of codimension j > n is empty.
  section_euler(j) = j > n ? BigInt(0) : euler_characteristic(zero_locus(E + j * L))
  e0, e1 = euler_characteristic(X), section_euler(1)
  for k in 0:n
    # The class formula uses three consecutive topological Euler characteristics.
    # The first nonzero polar degree is the dual degree, and its index is the defect.
    e2 = section_euler(k + 2)
    a = (-1)^(n - k) * (e0 - 2 * e1 + e2)
    a < 0 && throw(
      ArgumentError(
        "Negative polar degree a[$k] = $a. Check smoothness and regularity of the source and its sections."
      ),
    )
    # A linear space in its own span has only the last polar degree, equal to one.
    k == n && isone(a) && return _EMPTY_DUAL
    !iszero(a) && return _ProjectiveDualData(a, k)
    e0, e1 = e1, e2
  end
  return _EMPTY_DUAL
end

function _projective_dual_data(
  X::Union{PartialFlagVariety,ZeroLocus}, L::CompletelyReducibleBundle
)
  E = X isa ZeroLocus ? defining_bundle(X) : zero_bundle(X)
  _check_polarization(variety(E), L)
  is_ample_line_bundle(L) || throw(ArgumentError("The ambient polarization must be ample."))

  key = (E, L)
  data, _ = get!(_PROJECTIVE_DUAL_CACHE, key) do
    result = _compute_projective_dual_data(X, E, L)
    # LRUCache sizes only the value. Include both bundles in the byte estimate.
    result, Base.summarysize((key, result))
  end
  return data
end

"""
    projective_dual_degree(X[, L]) -> Union{BigInt,Nothing}

Return the degree of the projective dual of a smooth partial flag variety or
smooth regular zero locus `X`, including when the dual has positive defect.
Omitting `L` uses [`polarization`](@ref) of `X`. An explicit `L` must be an
ample ambient line bundle, or its recorded restriction on a zero locus.
Its restriction specifies a very ample embedding over the complex numbers.

The computation uses **topological** Euler characteristics of general linear
sections, via the classical class formula and the jet-bundle criterion in
Tevelev's *Projective Duality and Homogeneous Spaces*, Theorem 7.1 and
Example 7.5 ([arXiv numbering](https://arxiv.org/abs/math/0112028)).
Smoothness and regularity are assumed, as for [`zero_locus`](@ref).
The computation stops at the first nonzero polar degree.
The three functions share the cached degree and defect.

All three functions return `nothing` for an empty dual. A linear projective
space, including a point, is considered in its own linear span and has empty
dual. An empty regular zero locus also returns `nothing`.
See [`projective_dual_codimension`](@ref) and [`projective_dual_defect`](@ref).

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> projective_dual_degree(Gr(2, 5))
5

julia> projective_dual_degree(projective_space(2), line_bundle(projective_space(2), 3))
12

julia> X = projective_space(4); Z = zero_locus(line_bundle(X, 5));

julia> projective_dual_degree(Z)
320

julia> projective_dual_degree(projective_space(3)) === nothing
true
```
"""
projective_dual_degree(
  X::Union{PartialFlagVariety,ZeroLocus}, L::CompletelyReducibleBundle
) =
  _projective_dual_data(X, L).degree

"""
    projective_dual_codimension(X[, L]) -> Union{Int,Nothing}

Return the codimension of the projective dual in the dual projective space,
using [`polarization`](@ref) of `X` when `L` is omitted.
For a nonempty dual this is [`projective_dual_defect`](@ref) plus one.
The assumptions, allowed polarizations, cache, and empty-dual convention are
those of [`projective_dual_degree`](@ref).

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> projective_dual_codimension(Gr(2, 5))
3

julia> projective_dual_codimension(quadric(3))
1
```
"""
function projective_dual_codimension(
  X::Union{PartialFlagVariety,ZeroLocus}, L::CompletelyReducibleBundle
)
  defect = _projective_dual_data(X, L).defect
  defect === nothing ? nothing : defect + 1
end

"""
    projective_dual_defect(X[, L]) -> Union{Int,Nothing}

Return the dual defect: the codimension of the nonempty projective dual
minus one. A hypersurface dual has defect zero.
Omitting `L` uses [`polarization`](@ref) of `X`.
The assumptions, allowed polarizations, cache, and empty-dual convention are
those of [`projective_dual_degree`](@ref).

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> projective_dual_defect(OGr(5, 10))
4
```
"""
projective_dual_defect(
  X::Union{PartialFlagVariety,ZeroLocus}, L::CompletelyReducibleBundle
) =
  _projective_dual_data(X, L).defect

projective_dual_degree(X::Union{PartialFlagVariety,ZeroLocus}) =
  projective_dual_degree(X, _ambient_polarization(X))
projective_dual_codimension(X::Union{PartialFlagVariety,ZeroLocus}) =
  projective_dual_codimension(X, _ambient_polarization(X))
projective_dual_defect(X::Union{PartialFlagVariety,ZeroLocus}) =
  projective_dual_defect(X, _ambient_polarization(X))

projective_dual_degree(Z::ZeroLocus, L::ZeroLocusBundle) =
  projective_dual_degree(Z, _ambient_line_bundle(Z, L))
projective_dual_codimension(Z::ZeroLocus, L::ZeroLocusBundle) =
  projective_dual_codimension(Z, _ambient_line_bundle(Z, L))
projective_dual_defect(Z::ZeroLocus, L::ZeroLocusBundle) =
  projective_dual_defect(Z, _ambient_line_bundle(Z, L))
