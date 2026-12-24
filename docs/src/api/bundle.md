# CompletelyReducibleBundle

Completely reducible equivariant vector bundles on ``\mathrm{G}/\mathrm{P}``.

An **equivariant vector bundle** on ``\mathrm{G}/\mathrm{P}`` corresponds to a representation
of the parabolic subgroup ``\mathrm{P}``. Because ``\mathrm{P}`` is not reductive (it has a
nontrivial unipotent radical ``\mathrm{U}``), such a representation need not be
completely reducible. However, the Levi factor ``\mathrm{L} = \mathrm{P}/\mathrm{U}`` **is** reductive,
so every finite-dimensional ``\mathrm{L}``-module is completely reducible — a direct sum
of irreducibles. Passing from ``\mathrm{P}``-representations to ``\mathrm{L}``-representations
amounts to taking the **semisimplification** of the bundle: one forgets the
extensions between the composition factors.

A [`CompletelyReducibleBundle`](@ref) stores a direct sum of
[`IrrepLevi`](@ref) components. This is enough for Borel–Weil–Bott calculations
on each graded piece and for tensor algebra, but individual cohomology groups
of a nonsplit extension can depend on its connecting maps. For ordered
filtration data, see [`FilteredBundle`](@ref); bundles on zero loci use
ambient presentations as described under [Zero Loci](zero_loci.md).

!!! note "Design note"
    [`AmbientBundle`](@ref) is the subtype of [`Bundle`](@ref) for homogeneous
    bundles on a [`PartialFlagVariety`](@ref). Its concrete subtypes are
    `CompletelyReducibleBundle` (the semisimplification — a direct sum), and
    [`FilteredBundle`](@ref) (a bundle with a filtration by subbundles,
    retaining the ordering). [`ZeroLocusBundle`](@ref) represents a bundle
    by an ambient presentation on a zero locus. Most ambient operations produce
    `CompletelyReducibleBundle`; filtered bundles arise from
    [`filtered_tangent_bundle`](@ref) and its derived operations.

    [`RelativeGrassmannianBundle`](@ref), [`RelativeZeroLocusBundle`](@ref), and
    [`DegeneracyLocusBundle`](@ref) represent bundles on the corresponding
    relative spaces and incidence resolutions. See
    [Relative Grassmann bundles](relative_bundles.md) and
    [Degeneracy loci](degeneracy_loci.md).

    Tensor products and exterior powers of `CompletelyReducibleBundle` are
    computed by decomposing into Semisimple.jl character arithmetic, then
    extracting dominant weights. Repeated summands remain represented with
    their multiplicities; expensive power calculations group equal summands
    internally before expanding them.

## Equality and zero bundles

Bundle equality is structural at the abstraction level being represented; it
is not an isomorphism test.

- `CompletelyReducibleBundle` compares the base and the multiset of irreducible
  summands. Summand order is ignored, while multiplicities are retained.
- [`FilteredBundle`](@ref) compares the base and the ordered graded pieces. It
  does not try to identify different filtrations with isomorphic total bundles.
- A bundle on a [`ZeroLocus`](@ref) or [`RelativeZeroLocus`](@ref) compares the
  recorded locus and all terms of its ambient presentation. It does not
  simplify quasi-isomorphic presentations. A [`DegeneracyLocusBundle`](@ref)
  also compares the degeneracy construction data.

`iszero(F)` asks whether `F` represents a rank-zero bundle at the corresponding
abstraction level. Consequently, `iszero(F)` can be `true` while
`F != zero_bundle(variety(F))`: examples include a filtered bundle with a
redundant zero layer and a nonempty exact ambient presentation of the zero
bundle. Use `==` when presentation identity matters and `iszero` when an
operation only needs semantic zeroness. `isequal` and `hash` follow the same
structural equality as `==`.

## Types

```@docs
Bundle
AmbientBundle
CompletelyReducibleBundle
```

## Constructors

When constructing a bundle manually from ambient highest weights, prefer these
constructors over assembling `IrrepLevi` summands by hand.

```@docs
CompletelyReducibleBundle(::PartialFlagVariety, ::WeightLatticeElem)
CompletelyReducibleBundle(::PartialFlagVariety, ::AbstractVector{<:WeightLatticeElem})
CompletelyReducibleBundle(::PartialFlagVariety, ::AbstractVector{<:Integer})
CompletelyReducibleBundle(::PartialFlagVariety, ::AbstractVector{<:AbstractVector{<:Integer}})
E
```

## Accessors

```@docs
variety
components
n_components
rank(::CompletelyReducibleBundle)
```

## Positivity

[`is_globally_generated`](@ref) tests dominance of the ambient highest weight
of every irreducible summand. See [Global generation](@ref global-generation)
for the Borel–Weil argument, literature references, and the scope of Snow's
erratum for general homogeneous bundles.

```@docs
picard_degrees
is_globally_generated
is_ample
ampleness_index
```

A filtered bundle is globally generated if all its graded pieces are, and not
globally generated if its top piece is not. Otherwise `is_globally_generated`
returns `missing`.

For a completely reducible bundle, `is_ample` checks that every irreducible
summand has strictly positive highest-weight coordinates at all marked Dynkin
nodes.
For example, the dual universal subbundle on a Grassmannian need not be ample,
while its twist by `line_bundle(X, 1)` is ample.
A filtered bundle is ample if all its graded pieces are, and not ample if its
top piece is not. Otherwise `is_ample` returns `missing`, because the
extension maps then affect ampleness.

For a globally generated completely reducible bundle, `ampleness_index(E)`
returns the least `k` for which `E` is `k`-ample in Sommese's sense.
It is zero exactly for ample bundles.
For example, on `Gr(2, 5)` the dual universal subbundle has index `3`,
the universal quotient bundle has index `4`, and the tangent bundle has
index `2`. Non-globally-generated bundles raise `ArgumentError`.
For a filtered bundle with several nonzero graded pieces the index is zero
if all pieces are ample and `missing` otherwise.

Snow's formula uses ordinary Weyl-group lengths. For a dominant highest
weight, the Levi Weyl group permutes the positive non-Levi roots, so the
minimum length in that formula counts those roots with positive coroot
pairing. Subtracting from the dimension of the base leaves precisely the
roots with zero pairing. The implementation counts these using their
supports, which also handles nonsimply laced Dynkin types without enumerating
weights of the representation.

## Standard bundles

```@docs
structure_sheaf
O
zero_bundle
line_bundle
tangent_bundle
T
cotangent_bundle
canonical_bundle
anticanonical_bundle
det
determinant
```

## Operations

[`schur_functor`](@ref) applies an integral dominant Schur weight to a
completely reducible or filtered bundle. For a filtered bundle it retains
the induced filtration.

```@docs
dual(::CompletelyReducibleBundle)
tensor_product(::CompletelyReducibleBundle, ::CompletelyReducibleBundle)
direct_sum
is_summand
exterior_power(::CompletelyReducibleBundle, ::Integer)
symmetric_power(::CompletelyReducibleBundle, ::Integer)
twist
```

## External operations

For bundles on different partial flag varieties, external operations pull both
bundles back to the product before applying the ordinary operation.

```@docs
external_tensor_product
external_direct_sum
```

## Arithmetic

```@docs
Base.:*(::Integer, ::CompletelyReducibleBundle)
Base.iszero(::CompletelyReducibleBundle)
```
