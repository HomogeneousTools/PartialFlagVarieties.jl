# ═══════════════════════════════════════════════════════════════════════════════
#  CacheConfig.jl — LRU cache configuration and public management API
#
#  All global caches in PartialFlagVarieties use LRU{K,V} from LRUCache.jl
#  with memory-based eviction. This file provides:
#
#   - Preferences-based persistent configuration (read in __init__)
#   - Runtime API: configure_caches!, clear_caches!, cache_info
#
#  Included after all cache-defining source files so that the LRU constants exist.
# ═══════════════════════════════════════════════════════════════════════════════

# ─── Apply Preferences overrides ─────────────────────────────────────────────

"""
    _apply_cache_preferences!()

Read cache configuration from Preferences and resize caches accordingly.
Called from `__init__()`.

Supported preferences (set via `Preferences.set_preferences!`):
- `cache_budget_bytes::Int`: total cache budget in bytes
- `tensor_product_cache_fraction::Float64`: fraction for tensor product cache
- `bwb_pair_cache_fraction::Float64`: fraction for BWB pair cache
- `structural_cache_fraction::Float64`: fraction for structural caches
"""
function _apply_cache_preferences!()
  # Apply the same split at startup and on reconfiguration. The default
  # budget depends on the machine loading the package, even after precompilation.
  configure_caches!(;
    budget=Int(@load_preference("cache_budget_bytes", _default_cache_budget())),
    tensor_frac=Float64(
      @load_preference("tensor_product_cache_fraction", _DEFAULT_TENSOR_FRAC)
    ),
    bwb_frac=Float64(@load_preference("bwb_pair_cache_fraction", _DEFAULT_BWB_FRAC)),
    structural_frac=Float64(
      @load_preference("structural_cache_fraction", _DEFAULT_STRUCTURAL_FRAC)
    ),
  )
end

# ─── Public API ───────────────────────────────────────────────────────────────

"""
    configure_caches!(; budget::Integer=_default_cache_budget(),
                       tensor_frac::Real=0.70,
                       bwb_frac::Real=0.20,
                       structural_frac::Real=0.10)

Resize all LRU caches according to the given total memory budget and per-cache
fractions. The budget is in bytes. Fractions should sum to at most 1.

The structural caches share the structural budget. Marked Dynkin types take
30%, tangent and cotangent representations take 20% each, the two cotangent
power caches take 7.5% each, exceptional sequences take 10%, and projective
duality takes 5%.

# Examples
```julia
# Use 2 GiB total for caches
configure_caches!(budget = 2 * 1024^3)

# Use 500 MiB with more budget for tensor products
configure_caches!(budget = 500 * 1024^2, tensor_frac = 0.80, bwb_frac = 0.15,
                  structural_frac = 0.05)
```
"""
function configure_caches!(;
  budget::Integer=_default_cache_budget(),
  tensor_frac::Real=_DEFAULT_TENSOR_FRAC,
  bwb_frac::Real=_DEFAULT_BWB_FRAC,
  structural_frac::Real=_DEFAULT_STRUCTURAL_FRAC,
)
  b = Int(budget)
  tf = Float64(tensor_frac)
  bf = Float64(bwb_frac)
  sf = Float64(structural_frac)

  resize!(_TENSOR_PRODUCT_CACHE; maxsize=_cache_maxsize(b, tf))
  resize!(_BWB_PAIR_CACHE; maxsize=_cache_maxsize(b, bf * 0.8))
  resize!(_BWB_WEIGHT_CACHE; maxsize=_cache_maxsize(b, bf * 0.2))
  resize!(_marked_dynkin_cache; maxsize=_cache_maxsize(b, sf * 0.30))
  resize!(_tangent_reps_cache; maxsize=_cache_maxsize(b, sf * 0.20))
  resize!(_cotangent_reps_cache; maxsize=_cache_maxsize(b, sf * 0.20))
  resize!(_COTANGENT_POWER_CACHE; maxsize=_cache_maxsize(b, sf * 0.075))
  resize!(_FILTERED_COTANGENT_POWER_CACHE; maxsize=_cache_maxsize(b, sf * 0.075))
  resize!(_SEQUENCE_STATUS_CACHE; maxsize=_cache_maxsize(b, sf * 0.10))
  resize!(_PROJECTIVE_DUAL_CACHE; maxsize=_cache_maxsize(b, sf * 0.05))
  nothing
end

"""
    clear_caches!()

Empty all PartialFlagVarieties and Semisimple.jl LRU caches.
Resets hit/miss counters.
"""
function clear_caches!()
  empty!(_marked_dynkin_cache)
  empty!(_tangent_reps_cache)
  empty!(_cotangent_reps_cache)
  empty!(_COTANGENT_POWER_CACHE)
  empty!(_FILTERED_COTANGENT_POWER_CACHE)
  empty!(_SEQUENCE_STATUS_CACHE)
  empty!(_PROJECTIVE_DUAL_CACHE)
  empty!(_TENSOR_PRODUCT_CACHE)
  empty!(_BWB_PAIR_CACHE)
  empty!(_BWB_WEIGHT_CACHE)
  Semisimple.clear_all_caches!()
  nothing
end

"""
    cache_info() -> NamedTuple

Return a summary of all LRU cache statistics: hits, misses, current size,
and max size for each cache.

# Examples
```julia
julia> info = cache_info();

julia> info.tensor_product
CacheInfo(; hits=42, misses=10, currentsize=1234, maxsize=100000000)
```
"""
function cache_info()
  (
    marked_dynkin=LRUCache.cache_info(_marked_dynkin_cache),
    tangent_reps=LRUCache.cache_info(_tangent_reps_cache),
    cotangent_reps=LRUCache.cache_info(_cotangent_reps_cache),
    cotangent_powers=LRUCache.cache_info(_COTANGENT_POWER_CACHE),
    filtered_cotangent_powers=LRUCache.cache_info(_FILTERED_COTANGENT_POWER_CACHE),
    sequence_status=LRUCache.cache_info(_SEQUENCE_STATUS_CACHE),
    projective_dual=LRUCache.cache_info(_PROJECTIVE_DUAL_CACHE),
    tensor_product=LRUCache.cache_info(_TENSOR_PRODUCT_CACHE),
    bwb_pair=LRUCache.cache_info(_BWB_PAIR_CACHE),
    bwb_weight=LRUCache.cache_info(_BWB_WEIGHT_CACHE),
  )
end
