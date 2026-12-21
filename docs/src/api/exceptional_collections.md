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
is_full_exceptional_sequence
```

## Exceptionality on zero loci

Given bundles ``\mathcal{E}_i`` on the ambient variety ``X = \mathrm{G}/\mathrm{P}`` and a zero locus ``Z \subset X``,
the following methods check exceptionality of the **restrictions** ``\mathcal{E}_i|_Z``, computing
``\operatorname{Ext}^\bullet(\mathcal{E}_i|_Z, \mathcal{E}_j|_Z) = \mathrm{H}^\bullet(Z,\, (\mathcal{E}_i^\vee \otimes \mathcal{E}_j)|_Z)``
via the Koszul resolution.

The ambient tests return `Bool`. On a zero locus, the tests return `true`
if all required conditions hold, `false` if any condition provably fails,
and `nothing` if the computation is inconclusive. An undecided pair does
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
and cannot deduce that ``x=0``, so the strong exceptionality test returns `nothing`.

```jldoctest
julia> using PartialFlagVarieties

julia> P = projective_space(1);

julia> X = product(P, P);

julia> Z = zero_locus(line_bundle(X, [1, 3]));

julia> E = line_bundle(X, [-1, 2]);

julia> F = structure_sheaf(X);

julia> is_exceptional_sequence([E, F], Z)
true

julia> isnothing(is_strong_exceptional_sequence([E, F], Z))
true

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
