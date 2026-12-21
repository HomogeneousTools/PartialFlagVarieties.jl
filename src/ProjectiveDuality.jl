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

_projective_dual_data(Z::ZeroLocus, L::ZeroLocusBundle) =
  _projective_dual_data(Z, _ambient_line_bundle(Z, L))

"""
    projective_dual_degree(X[, L]) -> Union{BigInt,Nothing}

Return the degree of the projective dual of a smooth partial flag variety
or smooth regular zero locus `X`. The dual parametrizes tangent hyperplanes
to the image of `X` in its linear span. Its degree is defined even when
the dual has codimension greater than one.

Omitting `L` uses [`polarization`](@ref) of `X`. An explicit `L` overrides it
for one call and must be an ample ambient line bundle or, on a zero locus,
its recorded restriction. Smoothness and regularity are assumed, as for
[`zero_locus`](@ref).

The computation uses topological Euler characteristics of general linear
sections and stops at the first nonzero polar degree. See
[Projective duality](@ref projective-duality) for the formula and a worked example.
The degree and defect are cached together.

Return `nothing` for an empty source or an empty dual. In particular, a
linear space in its span, including a single point, has empty dual.
[`projective_dual_codimension`](@ref) and [`projective_dual_defect`](@ref)
use the same convention.

# Examples
```jldoctest
julia> using PartialFlagVarieties

julia> projective_dual_degree(Gr(2, 5))
5

julia> P = projective_space(2);

julia> isnothing(projective_dual_degree(P))
true

julia> projective_dual_degree(P, line_bundle(P, 3))  # ternary cubic discriminant
12

julia> Z = zero_locus(line_bundle(projective_space(4), 5));

julia> projective_dual_degree(Z)
320
```
"""
projective_dual_degree(
  X::Union{PartialFlagVariety,ZeroLocus}, L=_ambient_polarization(X)
) = _projective_dual_data(X, L).degree

"""
    projective_dual_codimension(X[, L]) -> Union{Int,Nothing}

Return the codimension of the projective dual in the projective space dual
to the linear span of `X`. A hypersurface dual has codimension one.
For any nonempty dual the codimension is [`projective_dual_defect`](@ref)
plus one. Return `nothing` for an empty dual.

Use [`polarization`](@ref) of `X` by default. See [`projective_dual_degree`](@ref)
for the allowed embeddings and smoothness assumptions.

# Examples
The dual of the Segre embedding of the product of a line and a plane has
codimension two. Changing the polarization can make it a hypersurface.

```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(1) * projective_space(2);

julia> projective_dual_codimension(X)
2

julia> projective_dual_codimension(X, line_bundle(X, [1, 2]))
1
```
"""
function projective_dual_codimension(
  X::Union{PartialFlagVariety,ZeroLocus}, L=_ambient_polarization(X)
)
  defect = projective_dual_defect(X, L)
  return isnothing(defect) ? nothing : defect + 1
end

"""
    projective_dual_defect(X[, L]) -> Union{Int,Nothing}

Return the [`projective_dual_codimension`](@ref) of `X` minus one, or
`nothing` for an empty dual. Defect zero means that the dual is a
hypersurface. A positive defect is the dimension of the locus of contact
of a general tangent hyperplane.

Use [`polarization`](@ref) of `X` by default. See [`projective_dual_degree`](@ref)
for the allowed embeddings and smoothness assumptions.

# Examples
A general hyperplane section lowers a positive defect by one.

```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 5); L = line_bundle(X, 1);

julia> projective_dual_defect(X)
2

julia> projective_dual_defect(zero_locus(L))
1

julia> projective_dual_defect(zero_locus(2 * L))
0

julia> projective_dual_defect(OGr(5, 10))
4
```
"""
projective_dual_defect(
  X::Union{PartialFlagVariety,ZeroLocus}, L=_ambient_polarization(X)
) = _projective_dual_data(X, L).defect
