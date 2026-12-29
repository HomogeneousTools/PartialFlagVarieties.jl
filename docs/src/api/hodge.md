# Hodge, Betti & Hochschild

Hodge numbers, Betti numbers, twisted Hodge numbers, and Hochschild cohomology.

See the [mathematical background](../math.md#Hochschild-cohomology-of-zero-loci) for a detailed
description of the algorithm, including why both twisted Hodge matrices ``M_1`` and ``M_2``
are needed to resolve symbolic variables, how Euler characteristic constraints supplement
the Serre cross-constraints, and the distinction between ample and nef anticanonical bundles
in the Fano vanishing check.

There are two rather different regimes:

- for homogeneous varieties ``X = \mathrm{G}/\mathrm{P}``, Hodge-theoretic output is integer-valued;
- for zero loci ``Z``, the package may return symbolic affine expressions when
  the long exact sequences do not force all connecting-map ranks.

## Hodge numbers

Both `hodge_numbers(X)` and `twisted_hodge_numbers(X, L)` return an
`OffsetArrays.OffsetMatrix` with axes `0:dimension(X)` in both directions.
Thus `H[p, q]` is the Hodge number with indices `(p, q)`.
The aliases `hodge_numbers_symbolic` and `hodge_numbers_les` use the same convention.

Use `parent(H)` to access the underlying ordinary one-based matrix.

For a smooth projective zero locus of dimension ``d``, hard Lefschetz gives
``\mathrm{h}^{p,q} \leq \mathrm{h}^{p+1,q+1}`` whenever ``p+q < d``.
Indeed, cup product with an ample class is injective in those degrees.
This applies to the ordinary Hodge diamond regardless of the ampleness
of the defining bundle. The solver uses the differences as nonnegative
dimensions when bounding the variables and normalizing the result.

For instance, on the fourfold below the Euler characteristics and symmetries
allow ``\mathrm{h}^{1,1}=1+t`` and ``\mathrm{h}^{2,2}=2t``.
The inequality between them forces ``t \geq 1``, so the remaining
nonnegative parameter is ``x_0=t-1``.

```jldoctest
julia> using PartialFlagVarieties

julia> H = hodge_numbers(zero_locus("3141.AwA"));

julia> (H[1, 1], H[2, 2])
(2 + x_0, 2 + 2 * x_0)
```

For a smooth [complete intersection in projective space](../math.md#Complete-intersections-in-projective-space),
every entry is determined. For instance, on an intersection of two quadrics
in ``\mathbb{P}^5`` the tangent bundle is ``\Omega^2_Z(2)``.

```jldoctest
julia> using PartialFlagVarieties

julia> P = projective_space(5);

julia> Z = zero_locus(2 * line_bundle(P, 2));

julia> H = twisted_hodge_numbers(Z, 2);

julia> (H[2, 0], H[2, 1])
(0, 3)
```

```@docs
hodge_numbers
twisted_hodge_numbers
is_hodge_tate
print_hodge_diamond
```

## Betti numbers

[`betti_numbers`](@ref) returns a zero-based vector of all Betti numbers,
with `b[k]` equal to ``b_k(X)`` for `k` in `0:2*dimension(X)`.
For a partial flag variety, odd entries vanish.
For a smooth zero locus, the entries are sums of Hodge numbers with fixed total degree;
any unresolved parameters are retained as [`AffineExpr`](@ref)s.

## Hochschild cohomology

The Hochschild–Kostant–Rosenberg decomposition gives

```math
\mathrm{HH}^n(X) = \bigoplus_{p+q=n} \mathrm{H}^q(X, \bigwedge\nolimits^p \mathrm{T}_X)
```

The result is stored in a [`PolyvectorParallelogram`](@ref), which uses
0-based access: `P[p, q] = h^q(X, \bigwedge^p T_X)` for individual entries and
`P[n] = \dim \mathrm{HH}^n(X)` for the total dimension along the anti-diagonal.

```@docs
hochschild_cohomology
PolyvectorParallelogram
```

## Internals

The conormal restriction backends and the Lefschetz refinement used by
[`hodge_numbers`](@ref).

```@docs
PartialFlagVarieties.GradedConormal
PartialFlagVarieties.FilteredConormal
PartialFlagVarieties._lefschetz_inject!
```
