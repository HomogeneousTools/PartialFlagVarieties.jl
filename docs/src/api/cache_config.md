# Cache Configuration

Runtime management of the LRU caches that accelerate repeated computations.

The package uses [LRUCache.jl](https://github.com/JuliaCollections/LRUCache.jl)
to evict the least recently used entries when a cache reaches its budget.
Each row corresponds to a field of `cache_info()`.

| Cache | Contents |
|:------|:---------|
| `marked_dynkin` | Structural invariants of `MarkedDynkinType` values |
| `tangent_reps` | Tangent bundle decompositions into `IrrepLevi` |
| `cotangent_reps` | Cotangent bundle decompositions |
| `cotangent_powers` | Exterior powers of completely reducible cotangent bundles |
| `filtered_cotangent_powers` | Exterior powers of filtered cotangent bundles |
| `sequence_status` | Exceptionality and strong exceptionality of restricted sequences |
| `projective_dual` | Degree and defect of the dual for a given embedding |
| `tensor_product` | Tensor products of `IrrepLevi` |
| `bwb_pair` | Borel–Weil–Bott pair lookups |
| `bwb_weight` | Borel–Weil–Bott results for individual weights |

By default the total cache budget is determined automatically from available
system memory. Use [`PartialFlagVarieties.configure_caches!`](@ref) to override, or set persistent
preferences via `Preferences.set_preferences!`.

## API

```@docs
PartialFlagVarieties.configure_caches!
PartialFlagVarieties.clear_caches!
PartialFlagVarieties.cache_info
```

## [Caching projective duals](@id dual-cache)

The three [projective duality](@ref projective-duality) functions share one
entry per defining bundle and ambient polarization. An ambient line bundle
and its recorded restriction select the same entry. Changing the polarization
selects a different entry.

The cache stores the degree and defect, including the empty-dual result.
Codimension follows from the defect. The size estimate in
`cache_info().projective_dual` includes the two bundles in the key.
The cache keeps neither the zero locus with its Koszul exterior powers
nor the Euler characteristics of the intermediate sections.
