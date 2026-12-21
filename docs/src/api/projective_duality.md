# [Projective duality](@id projective-duality)

The projective dual of an embedded variety ``X`` is the closure of the set
of hyperplanes tangent to ``X``. For a smooth partial flag variety or smooth
regular zero locus, the following functions compute its degree, codimension,
and defect. For example, take the Plücker embedding of ``\mathrm{Gr}(2,5)``.

```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 5);

julia> projective_dual_degree(X)
5

julia> projective_dual_codimension(X)
3

julia> projective_dual_defect(X)
2
```

Here the dual is itself a Grassmannian of degree five in the dual projective
space. Its codimension is three, so its defect is two. A dual hypersurface
has defect zero.
All three functions reuse the [cached degree and defect](@ref dual-cache)
for the chosen embedding.

## Choosing the embedding

Omitting `L` uses [`polarization`](@ref) of the source.
An explicit `L` overrides this choice for one call.
For the plane, the quadratic and cubic Veronese embeddings give the
discriminants of ternary quadrics and cubics, respectively.

```jldoctest
julia> using PartialFlagVarieties

julia> P = projective_space(2); set_polarization!(P, 3);

julia> projective_dual_degree(P)
12

julia> projective_dual_degree(P, line_bundle(P, 2))
3

julia> projective_dual_degree(P)
12
```

For a zero locus, `L` can be an ambient line bundle or its recorded
restriction. Consider the del Pezzo surface cut out by two quadrics in
``\mathbb P^4``. Its anticanonical embedding has dual degree 12.
The embedding by ``-2K_S`` gives dual degree 40.

```jldoctest
julia> using PartialFlagVarieties

julia> P = projective_space(4); L = line_bundle(P, 2);

julia> S = zero_locus(2 * L);

julia> projective_dual_degree(S)
12

julia> projective_dual_degree(S, L)
40

julia> projective_dual_degree(S, restrict(S, L))
40
```

The implementation requires ampleness on the ambient partial flag variety.
This ensures that the restriction is very ample. It assumes that the defining
section is regular and its zero locus is smooth, without checking either condition.

## Empty duals and finite sets

The dual is understood in the source's linear span.
For a linear projective space, including a single point, its dual is empty.
All three functions then return `nothing`, as they do for an empty zero locus.
A reduced zero-dimensional locus of two or more points has a hypersurface dual
with one hyperplane for each point.

```jldoctest
julia> using PartialFlagVarieties

julia> P = projective_space(1);

julia> isnothing(projective_dual_degree(zero_locus(line_bundle(P, 1))))
true

julia> projective_dual_degree(zero_locus(line_bundle(P, 2)))
2

julia> isnothing(projective_dual_degree(zero_locus(structure_sheaf(P * P))))
true
```

## The computation

Let ``X_k`` be a general linear section of codimension ``k`` in an ``n``-dimensional
variety ``X`` embedded by ``L``. Write ``e_k=\chi_{\mathrm{top}}(X_k)``
and put ``e_{n+1}=e_{n+2}=0``.
Use `euler_characteristic(X_k)` here. Calling
`euler_characteristic(structure_sheaf(X_k))` computes the holomorphic
Euler characteristic, which would give a different formula.

The class formula on ``X_k`` computes the top Chern number of the first
jet bundle of ``L|_{X_k}``. The conormal bundle of ``X_k`` in ``X``
becomes trivial after twisting by ``L``, giving an exact sequence

```math
\begin{equation}
0 \longrightarrow \mathcal O_{X_k}^{\oplus k}
  \longrightarrow J_1(L)|_{X_k}
  \longrightarrow J_1(L|_{X_k})
  \longrightarrow 0.
\end{equation}
```

Thus the class formula gives the polar degrees of the original embedding

```math
\begin{equation}
a_k=(-1)^{n-k}(e_k-2e_{k+1}+e_{k+2})
    =\int_X c_{n-k}(J_1(L))c_1(L)^k.
\end{equation}
```

For a nonempty dual of defect ``\delta``, the jet-bundle criterion gives
``c_{n-k}(J_1(L))=0`` for ``k<\delta`` and ``a_\delta=\deg X^\vee``.
This explains why the computation stops at the first nonzero polar degree.
If the only nonzero polar degree is ``a_n=1``, the source is linear and its
dual in its span is empty.

See Theorem 7.1(b) and Example 7.5 of Tevelev's
[*Projective Duality and Homogeneous Spaces*](https://arxiv.org/pdf/math/0112028#page=111).
All references here use the numbering of the arXiv version.

### A defective Grassmannian

For ``X=Z(E)``, form ``X_k`` as `zero_locus(E + k * L)`, where `k * L`
is the direct sum of `k` copies of `L`. On the whole Grassmannian there
are no initial equations, so `k * L` alone suffices.

```jldoctest
julia> using PartialFlagVarieties

julia> X = Gr(2, 5); L = line_bundle(X, 1);

julia> e = Tuple(euler_characteristic(zero_locus(k * L)) for k in 0:4)
(10, 8, 6, 4, 7)

julia> Tuple((-1)^(dimension(X) - k) * (e[k+1] - 2 * e[k+2] + e[k+3]) for k in 0:2)
(0, 0, 5)
```

The first nonzero value occurs at ``k=2``. This gives defect two,
codimension three, and degree five. Each step needs just one new Euler
characteristic because the preceding two values can be reused.

## Examples from Tevelev

The regression tests cover more than sixty embeddings from these families,
including both hypersurface and defective duals.

| Variety and polarization | Dual degree | Defect | Reference |
|:--|--:|--:|:--|
| Veronese ``\mathbb P^n``, ``\mathcal O(d)``, ``d\geq2`` | ``(n+1)(d-1)^n`` | 0 | Example 7.9 |
| Plane curve of degree ``d\geq2``, ``\mathcal O(r)``, ``r\geq1`` | ``d(d+2r-3)`` | 0 | Example 7.6 |
| Smooth curve of genus ``g`` and degree ``d\geq2`` | ``2g-2+2d`` | 0 | Example 7.7 |
| Smooth hypersurface of degree ``d\geq2`` in ``\mathbb P^{n+1}`` | ``d(d-1)^n`` | 0 | Example 7.4 |
| Quartic K3 surface, ``\mathcal O(2)`` | 72 | 0 | Example 7.8 |
| Segre ``\mathbb P^m\times\mathbb P^n``, ``1\leq m\leq n`` | ``\binom{n+1}{m}`` | ``n-m`` | Example 2.18 |
| Segre ``\mathbb P^1\times\mathbb P^1\times\mathbb P^1`` | 4 | 0 | §6.2, §7.2 |
| Smooth quadric | 2 | 0 | Example 2.19 |
| ``\mathrm{Gr}(2,2m)``, ``m\geq2``, Plücker embedding | ``m`` | 0 | Example 2.20 |
| ``\mathrm{Gr}(2,5)``, Plücker embedding | 5 | 2 | Example 2.20 |
| Spinor tenfold ``\mathrm{OGr}_+(5,10)`` | 12 | 4 | Example 2.21 |
| Cayley plane | 3 | 0 | Example 2.22 |

`quadric(1)` is represented as a projective line with minimal polarization.
Use `line_bundle(quadric(1), 2)` for its conic embedding.

Example 7.18 also gives a formula for the full flag variety of ``\mathrm{SL}_3``
with positive Picard degrees ``a,b``.

```math
\begin{equation}
\deg X^\vee=12(a^2b+ab^2)-6(a^2+4ab+b^2)+12(a+b)-6.
\end{equation}
```

The tests check several pairs of degrees, as well as the drop in defect under
general hyperplane sections from Theorem 1.30.
They also reproduce the four degrees in issue [#38](https://github.com/HomogeneousTools/PartialFlagVarieties.jl/issues/38),
namely 120 for `Gr(3, 9)`, 126 for `Gr(4, 8)`, 240 for `OGr(8, 16)`, and 72 for `LGr(4, 8)`.

## API

```@docs
projective_dual_degree
projective_dual_codimension
projective_dual_defect
```
