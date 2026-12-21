# Cache Configuration

Runtime management of the LRU caches that accelerate repeated computations.

The package caches five categories of data using in-memory LRU eviction
(via [LRUCache.jl](https://github.com/JuliaCollections/LRUCache.jl)):

| Cache | Contents |
|:------|:---------|
| `marked_dynkin` | Structural invariants of `MarkedDynkinType` values |
| `tangent_reps` | Tangent bundle decompositions into `IrrepLevi` |
| `cotangent_reps` | Cotangent bundle decompositions |
| `tensor_product` | Tensor products of `IrrepLevi` (the hot path) |
| `bwb_pair` | Borel–Weil–Bott pair lookups |

By default the total cache budget is determined automatically from available
system memory. Use [`PartialFlagVarieties.configure_caches!`](@ref) to override, or set persistent
preferences via `Preferences.set_preferences!`.

## API

```@docs
PartialFlagVarieties.configure_caches!
PartialFlagVarieties.clear_caches!
PartialFlagVarieties.cache_info
```

## Projective duality

The three [projective duality](@ref "Projective duality") functions share one
entry per defining bundle and ambient polarization. An ambient line bundle
and its recorded restriction select the same entry. Changing the polarization
selects a different entry.

The cache stores the degree and defect, including the empty-dual result.
Codimension follows from the defect. The size estimate in
`cache_info().projective_dual` includes the two bundles in the key.
The cache keeps neither the zero locus with its Koszul exterior powers
nor the Euler characteristics of the intermediate sections.
