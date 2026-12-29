# Zero Loci

Zero loci of sections of equivariant bundles on ``\mathrm{G}/\mathrm{P}``.

Given an equivariant bundle ``\mathcal{E}`` of rank ``r`` on ``X = \mathrm{G}/\mathrm{P}`` and a regular section
``s \in \mathrm{H}^0(X, \mathcal{E})``, the **zero locus** ``Z = Z(s) \subset X`` is a smooth
subvariety of codimension ``r``. Its structure sheaf is resolved by the
**Koszul complex**

```math
0 \to \bigwedge\nolimits^r \mathcal{E}^\vee \to \cdots \to \bigwedge\nolimits^2 \mathcal{E}^\vee \to \mathcal{E}^\vee \to \mathcal{O}_X \to \mathcal{O}_Z \to 0.
```

Twisting by any equivariant bundle ``\mathcal{F}`` on ``X`` and taking the long exact
sequence in cohomology, one recovers ``\mathrm{H}^\bullet(Z, \mathcal{F}|_Z)`` from computable data on
``X``. This is the basis for all invariants computed on zero loci:
cohomology of restrictions, Hodge numbers, Hilbert polynomials, and the
Calabi–Yau / Fano classification.

The constructor `zero_locus(E)` records the ambient variety and defining bundle,
but it does not choose or store a section. It represents the data of
a regular zero locus of `E`, assuming that a regular section exists.
Use `zero_locus(E; check_global_generation=true)` to check that the defining
bundle is globally generated. The check is opt-in because the constructor
also serves to record formal data. It does not certify nonemptiness or
regularity.
See [Global generation](@ref global-generation) for the criterion used by
this check and its literature references.

Accordingly, equality compares the ambient variety and defining bundle. It does
not compare sections, test containment, or recognize abstractly isomorphic
subvarieties.

See the [mathematical background](../math.md#Koszul-resolution-and-zero-loci)
for details on the Koszul resolution and the
[conormal filtration](../math.md#The-conormal-filtration) that reduces Hodge
number computations to data on the ambient variety.

If you need compact serialization for datasets or classifications, see
[Labels](labels.md).

!!! warning "Lefschetz caveat for higher-rank bundles"
    The **Grothendieck–Lefschetz theorem** guarantees ``\mathrm{Pic}(X) \xrightarrow{\sim} \mathrm{Pic}(Z)``
    when ``Z`` is a smooth complete intersection of ample divisors of dimension
    ``\ge 3`` (in particular for ample hypersurfaces). For zero loci of
    higher-rank bundles that do **not** split as sums of ample line bundles,
    the Picard rank of ``Z`` can exceed that of ``X``, so `hodge_numbers` may
    leave ``\mathrm{h}^{1,1}`` as an underdetermined symbolic variable — **this is
    correct behaviour**, not a bug.

## Type

```@docs
ZeroLocus
zero_locus
```

## Accessors

```@docs
ambient_variety
defining_bundle
codimension
dimension(::ZeroLocus)
normal_bundle
conormal_bundle
```

## Relations

```@docs
is_sublocus
```

## Products

The product of two recorded zero loci is formed in the product ambient variety.
Its defining bundle is the [`external_direct_sum`](@ref) of the two defining
bundles.

For example, the zero bundle imposes no equations, whereas a nonzero
section of the trivial line bundle has no zeros.

```jldoctest
julia> using PartialFlagVarieties

julia> X = projective_space(1) * projective_space(2);

julia> euler_characteristic(zero_locus(zero_bundle(X)))
6

julia> euler_characteristic(zero_locus(structure_sheaf(X)))
0
```

```@docs
product(::ZeroLocus, ::ZeroLocus, ::ZeroLocus...)
factors(::ZeroLocus)
n_factors(::ZeroLocus)
```

## Bundles on a zero locus

Bundles on a zero locus use the same public bundle interface as bundles on the
ambient partial flag variety. In particular, `variety`, `rank`, `dual`,
`tensor_product`, `exterior_power`, `symmetric_power`, `cohomology`, and
`euler_characteristic` work without a separate zero-locus API.

```@docs
ZeroLocusBundle
```

Use `restrict(Z, F)` to restrict an ambient bundle. Intrinsic tangent and
cotangent bundles are constructed directly from `Z`:

```julia
X = projective_space(4)
Z = zero_locus(line_bundle(X, 5))

L = restrict(Z, line_bundle(X, 1))
TZ = tangent_bundle(Z)

cohomology(TZ)
cohomology(tensor_product(TZ, L))
cohomology(exterior_power(TZ, 2))
euler_characteristic(TZ)
```

Bundles on different zero loci can be combined on the product using
[`external_tensor_product`](@ref) and [`external_direct_sum`](@ref). Both
operations lift the ambient presentations, so they also support intrinsic and
composite bundles such as tangent bundles and their tensor powers.

Restriction also composes when defining equations are added. If `Z1` is cut
out by `E` and `Z2` is cut out by `E ⊕ E′` in the same ambient variety, then
`restrict(Z2, F)` restricts a bundle `F` on `Z1` to `Z2`. This is precisely the
[`is_sublocus(Z2, Z1)`](@ref is_sublocus) relation. It uses [`is_summand`](@ref)
on the defining bundles because individual sections are not part of the data
model.

Internally, these bundles retain the terms of bounded ambient presentations;
the presentation maps are implicit. Tensor products totalize the terms.
Exterior and symmetric powers use the derived graded-power formula, so they
also work for arbitrary composite presentations rather than only for the
tangent and cotangent sequences.

Before invoking the generic long-exact-sequence solver, `cohomology` checks
whether the zero locus splits and whether the current presentation is a
direct sum of external tensor products. If so, and the factor cohomology is
determined, it applies the Künneth formula. This is structural recognition:
the optimization also applies when the locus and bundle merely have the
factorable form, regardless of whether `product` or an `external_*` constructor
created them. Concretely, the recognizer groups terms sharing a factor and
checks that each group forms the rectangular grid of an external tensor
product: its presentation degrees must split as sums of factor degrees and its
multiplicities as products of factor multiplicities. Ambiguous or nonfactorable
presentations safely use the generic solver.

!!! note "Generic bundle cohomology versus the Hodge engine"
    `cohomology(exterior_power(cotangent_bundle(Z), p))` evaluates that one
    bundle from its presentation. For a smooth complete intersection in
    projective space, [Flenner's formulas](../math.md#Complete-intersections-in-projective-space)
    give exact Hodge numbers and tangent bundle cohomology.
    In the general case, `hodge_numbers(Z)` caches terms shared by
    different values of `p`, replaces the top exterior power by adjunction,
    and combines rows using Serre duality, Lefschetz constraints, exact Euler
    characteristics, and Kodaira–Akizuki–Nakano vanishing. It can therefore
    be faster and can determine entries that an isolated bundle computation
    correctly leaves symbolic.

```@docs
restrict
structure_sheaf(::ZeroLocus)
zero_bundle(::ZeroLocus)
line_bundle(::ZeroLocus, ::Integer)
tangent_bundle(::ZeroLocus)
cotangent_bundle(::ZeroLocus)
canonical_bundle(::ZeroLocus)
anticanonical_bundle(::ZeroLocus)
rank(::ZeroLocusBundle)
dual(::ZeroLocusBundle)
tensor_product(::ZeroLocusBundle, ::ZeroLocusBundle)
exterior_power(::ZeroLocusBundle, ::Integer)
symmetric_power(::ZeroLocusBundle, ::Integer)
det(::ZeroLocusBundle)
euler_characteristic(::ZeroLocusBundle)
cohomology(::ZeroLocusBundle)
Base.iszero(::ZeroLocusBundle)
```

## Koszul complex

```@docs
koszul_terms
```

## Cohomological invariants

```@docs
hodge_numbers_symbolic
hodge_numbers_les
hilbert_polynomial(::ZeroLocus, ::CompletelyReducibleBundle)
fano_index(::ZeroLocus)
```

## Restriction of sections

[`is_restriction_surjective`](@ref) checks whether all sections of an ambient
bundle restricted to `Z` extend to the ambient variety.
It returns `true` or `false` when the computation decides surjectivity and
`missing` otherwise.
For ``\mathcal{F} = \mathcal{O}_X(m)``, this tests whether degree-``m`` ambient
sections give a complete linear system on `Z`.
The kernel consists of the sections of ``\mathcal{F} \otimes \mathcal{I}_Z``,
so its dimension determines the rank of restriction.
The cokernel is the kernel of the map
``\mathrm{H}^1(X, \mathcal{F} \otimes \mathcal{I}_Z) \to \mathrm{H}^1(X, \mathcal{F})``.
If the source of this map has larger dimension than its target, restriction
cannot be surjective.

```@docs
is_restriction_surjective
```

## Local completeness

[`is_locally_complete`](@ref) checks whether varying the defining section
induces every abstract infinitesimal deformation of a smooth regular zero
locus ``Z``. Equivalently, it tests surjectivity of the Kodaira–Spencer map
to ``\mathrm{H}^1(Z, \mathrm{T}_Z)``.
Surjectivity implies local completeness for the smooth family of regular sections.

The test combines ``\mathrm{H}^1(Z, \mathrm{T}_X|_Z) = 0`` with
[`is_restriction_surjective(Z, defining_bundle(Z))`](@ref is_restriction_surjective).
The vanishing makes the connecting map of the normal sequence surjective.
If restriction is also surjective, the composition is surjective and the
test returns `true`.
If [`is_rigid`](@ref) proves that the target vanishes, the test returns
`true` even when some normal sections do not extend.

The test returns `false` when
``\mathrm{h}^1(Z, \mathrm{T}_X|_Z) > \mathrm{h}^1(Z, \mathcal{E}|_Z)``.
The normal sequence then forces a nonzero cokernel of the Kodaira–Spencer map.
For example, the fourfold cut out by `symmetric_power(spinor_bundle(OGr(2, 7)), 2)`
has these dimensions equal to 1 and 0, so its section model misses an
infinitesimal deformation.
The test returns `missing` when the available cohomology is inconclusive.

The check uses only the ambient variety and defining bundle.
It makes no assumption that an unknown map has maximal rank for a general
section. The target includes deformations that do not preserve a chosen
polarization. For example, the test returns `false` for quartic K3 surfaces,
which have infinitesimal deformations outside their polarized family.

```@docs
is_locally_complete
```

## Classification predicates

The product ``Z = C \times S`` of an elliptic curve and a K3 surface has trivial canonical
bundle. Künneth gives ``\mathrm{h}^1(\mathcal{O}_Z) = \mathrm{h}^2(\mathcal{O}_Z) = 1``,
so [`is_strict_calabi_yau`](@ref) returns `false`.

```jldoctest
julia> using PartialFlagVarieties

julia> P = projective_space(3);

julia> C = zero_locus(2 * line_bundle(P, 2));

julia> S = zero_locus(line_bundle(P, 4));

julia> is_strict_calabi_yau(product(C, S))
false
```

The result is `missing` if the computed dimensions leave strictness undecided.
For example, consider the variety of projective 4-planes contained in a smooth
intersection of two quadrics in ``\mathbb{P}^{11}``.
The first quadric gives the orthogonal Grassmannian of isotropic 5-dimensional
subspaces of ``\mathbb{C}^{12}``, with both spinor nodes marked.
The second quadric gives a section of ``\operatorname{Sym}^2(\mathcal{U}^\vee)``.

```jldoctest
julia> using PartialFlagVarieties

julia> X = partial_flag_variety(TypeD{6}, (5, 6));

julia> U = universal_subbundle(X);

julia> Z = zero_locus(symmetric_power(dual(U), 2));

julia> is_calabi_yau(Z)
true

julia> is_strict_calabi_yau(Z)
missing
```

The Koszul calculation cannot rule out vanishing of all intermediate
cohomology of ``\mathcal{O}_Z``.
Geometrically, ``Z`` is the Jacobian of the genus-five hyperelliptic curve
associated to the pencil of quadrics
(see [Wang, §1](https://arxiv.org/abs/1302.2385)).
Thus ``\mathrm{h}^1(\mathcal{O}_Z) = 5``, so ``Z`` is not strict Calabi–Yau.

```@docs
is_complete_intersection
is_calabi_yau
is_strict_calabi_yau
is_strongly_fano
is_rigid
```

## Internals

```@docs
PartialFlagVarieties._AmbientBundlePresentation
PartialFlagVarieties._derived_power
```
