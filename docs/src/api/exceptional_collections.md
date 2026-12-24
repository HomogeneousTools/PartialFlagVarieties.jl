# Exceptional Collections

Exceptional objects, exceptional sequences, and standard exceptional collections
on partial flag varieties and their zero loci.

## Exceptionality predicates

An object ``\mathcal{E}`` on ``\mathrm{G}/\mathrm{P}`` is **exceptional** if ``\operatorname{RHom}(\mathcal{E},\mathcal{E}) \cong \mathbb{C}``
(concentrated in degree 0). A sequence ``\langle \mathcal{E}_1, \ldots, \mathcal{E}_r \rangle`` is an
**exceptional sequence** if each ``\mathcal{E}_i`` is exceptional and
``\operatorname{RHom}(\mathcal{E}_j, \mathcal{E}_i) = 0`` for all ``i < j``.

```@docs
is_exceptional
is_exceptional_pair
is_strong_exceptional_pair
is_exceptional_sequence
is_strong_exceptional_sequence
is_full_length_exceptional_sequence
```

## Filtered bundles

The predicates also accept a [`FilteredBundle`](@ref), alone or together with
completely reducible bundles on the same variety. Its cohomology comes from the
spectral sequence of the filtration, so a test returns `missing` if the graded
pieces do not decide it.

On ``\mathbb{P}^1`` the pieces ``\mathcal{O}(-2)`` and ``\mathcal{O}`` carry the
split extension and the Euler sequence with middle term
``\mathcal{O}(-1)^{\oplus 2}``. Only for the latter does
``\operatorname{RHom}(\mathcal{F}, \mathcal{O}(-2))`` vanish. Neither bundle is
exceptional, because ``\chi(\mathcal{F}^\vee \otimes \mathcal{F}) = 4``.

```jldoctest
julia> using PartialFlagVarieties

julia> P = projective_space(1);

julia> F = FilteredBundle(P, [line_bundle(P, -2), structure_sheaf(P)]);

julia> is_exceptional_pair(line_bundle(P, -2), F)
missing

julia> is_exceptional(F)
false
```

## Bundles on zero loci

Define bundles on a zero locus once and use the same exceptionality predicates.
Their base is inferred with [`variety`](@ref); there is no need to pass the
zero locus as an additional argument.

```jldoctest
julia> using PartialFlagVarieties

julia> G = Gr(3, 7);

julia> U = universal_subbundle(G);

julia> A = exterior_power(dual(U), 2);

julia> X = zero_locus(A ⊕ A);

julia> UX = restrict(X, U); UdX = dual(UX); OX = structure_sheaf(X);

julia> is_exceptional(UdX)
true

julia> is_exceptional_pair(OX, UdX)
true

julia> is_strong_exceptional_sequence([UX, OX, UdX])
true
```

The objects can be restrictions, intrinsic bundles such as
[`tangent_bundle(X)`](@ref tangent_bundle(::ZeroLocus)), or their tensor, dual,
exterior and symmetric constructions.
Every pair or sequence must live on the same recorded zero locus.
The sequence methods also accept views and other abstract vectors of
`ZeroLocusBundle`s.

The tangent bundle of a hyperplane ``\mathbb{P}^2 \subset \mathbb{P}^3``
is exceptional. Its ambient presentation gives self-Ext dimensions
``(1+x,x,0)`` and leaves ``x`` undetermined.

```jldoctest
julia> using PartialFlagVarieties

julia> Z = zero_locus(line_bundle(projective_space(3), 1));

julia> is_exceptional(tangent_bundle(Z))
missing
```

Fullness still requires a separate mathematical argument.

## Restrictions of ambient bundles

Given bundles ``\mathcal{E}_i`` on the ambient variety ``X = \mathrm{G}/\mathrm{P}`` and a zero locus ``Z \subset X``,
the following methods check exceptionality of the **restrictions** ``\mathcal{E}_i|_Z``, computing
``\operatorname{Ext}^\bullet(\mathcal{E}_i|_Z, \mathcal{E}_j|_Z) = \mathrm{H}^\bullet(Z,\, (\mathcal{E}_i^\vee \otimes \mathcal{E}_j)|_Z)``
via the Koszul resolution. These methods restrict the bundles to `Z` and
use the same checks as the direct methods above.

The tests on completely reducible bundles return `Bool`. For filtered bundles
and on a zero locus, the tests return `true`
if all required conditions hold, `false` if any condition provably fails,
and `missing` if the computation is inconclusive. An undecided pair does
not prevent a later pair from ruling out the sequence.

For example, let ``Z \subset \mathbb{P}^1 \times \mathbb{P}^1`` be a smooth curve
of bidegree ``(1,3)``. By adjunction its genus is ``(1-1)(3-1)=0``.
Projection onto the second factor identifies ``Z`` with ``\mathbb{P}^1``,
and projection onto the first has degree three. Hence
``\mathcal{O}(-1,2)|_Z \cong \mathcal{O}_{\mathbb{P}^1}(-3+2) = \mathcal{O}_{\mathbb{P}^1}(-1)``.

The restricted pair is therefore the strong exceptional pair
``(\mathcal{O}_{\mathbb{P}^1}(-1), \mathcal{O}_{\mathbb{P}^1})``.
The reverse Ext groups vanish and the forward Ext groups have dimensions
``(2,0)``. The Koszul computation gives ``(2+x,x)`` in the forward direction
and cannot deduce that ``x=0``, so the strong exceptionality test returns `missing`.

```jldoctest
julia> using PartialFlagVarieties

julia> P = projective_space(1);

julia> X = product(P, P);

julia> Z = zero_locus(line_bundle(X, [1, 3]));

julia> E = line_bundle(X, [-1, 2]);

julia> F = structure_sheaf(X);

julia> is_exceptional_sequence([E, F], Z)
true

julia> is_strong_exceptional_sequence([E, F], Z)
missing

julia> is_strong_exceptional_sequence([line_bundle(P, -1), structure_sheaf(P)])
true
```

```@docs
is_exceptional(::CompletelyReducibleBundle, ::ZeroLocus)
is_exceptional_pair(::CompletelyReducibleBundle, ::CompletelyReducibleBundle, ::ZeroLocus)
is_strong_exceptional_pair(::CompletelyReducibleBundle, ::CompletelyReducibleBundle, ::ZeroLocus)
is_exceptional_sequence(::Vector{<:CompletelyReducibleBundle}, ::ZeroLocus)
is_strong_exceptional_sequence(::Vector{<:CompletelyReducibleBundle}, ::ZeroLocus)
```

## Beilinson collection on ``\mathbb{P}^n``

Beilinson's theorem: the line bundles ``\langle \mathcal{O}, \mathcal{O}(1), \ldots, \mathcal{O}(n) \rangle``
form a full strong exceptional collection on ``\mathbb{P}^n``.

```@docs
beilinson_collection
beilinson_collection_dual
```

## Kapranov collection on quadrics

Kapranov's theorem: on the ``n``-dimensional quadric ``Q^n``, the spinor bundle(s)
together with ``\mathcal{O}, \mathcal{O}(1), \ldots, \mathcal{O}(n-1)`` form a
full exceptional collection.

```@docs
kapranov_collection
```

## Kapranov–Orlov collection on Grassmannians

On a Grassmannian ``\mathrm{Gr}(k,n)``, the Schur functors ``\Sigma^\alpha \mathcal{U}^\vee``
for all partitions ``\alpha`` fitting in a ``k \times (n-k)`` box form a full strong
exceptional collection (Kapranov, 1988).

```@docs
schur_functor
kapranov_bundles_grassmannian
```
