# Cache Configuration

Runtime management of the caches that accelerate repeated computations.

Tensor products of `IrrepLevi` (the hot path) and the cohomology of such products
are cached by the variety they belong to, without a bound: these caches are
released with the variety, or by [`PartialFlagVarieties.clear_caches!`](@ref).

The other caches use in-memory LRU eviction
(via [LRUCache.jl](https://github.com/JuliaCollections/LRUCache.jl)):

| Cache | Contents |
|:------|:---------|
| `marked_dynkin` | Structural invariants of `MarkedDynkinType` values |
| `tangent_reps` | Tangent bundle decompositions into `IrrepLevi` |
| `cotangent_reps` | Cotangent bundle decompositions |
| `bwb_weight` | Borel–Weil–Bott for single weights |

By default the total budget of the LRU caches is determined automatically from available
system memory. Use [`PartialFlagVarieties.configure_caches!`](@ref) to override, or set persistent
preferences via `Preferences.set_preferences!`.

## API

```@docs
PartialFlagVarieties.configure_caches!
PartialFlagVarieties.clear_caches!
PartialFlagVarieties.cache_info
```
