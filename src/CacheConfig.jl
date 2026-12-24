# ═══════════════════════════════════════════════════════════════════════════════
#  CacheConfig.jl — LRU cache configuration and public management API
#
#  The tensor products of Levi representations and their cohomology are cached
#  by the variety they belong to (see `_VarietyCaches`), without a bound: they are
#  released with the variety, or by clear_caches!.
#
#  All global caches in PartialFlagVarieties use LRU{K,V} from LRUCache.jl
#  with memory-based eviction (entry sizes are estimated by _cache_bytes). This file provides:
#
#   - Preferences-based persistent configuration (read in __init__)
#   - Runtime API: configure_caches!, clear_caches!, cache_info
#
#  Included after all cache-defining source files (MarkedDynkinType, IrrepLevi,
#  CompletelyReducibleBundle, ZeroLoci) so that the LRU constants exist.
# ═══════════════════════════════════════════════════════════════════════════════

# ─── Apply Preferences overrides ─────────────────────────────────────────────

"""
    _apply_cache_preferences!()

Read cache configuration from Preferences and resize caches accordingly.
Called from `__init__()`.

Supported preferences (set via `Preferences.set_preferences!`):
- `cache_budget_bytes::Int`: total cache budget in bytes
- `bwb_pair_cache_fraction::Float64`: fraction for the Borel–Weil–Bott cache
- `structural_cache_fraction::Float64`: fraction for structural caches
"""
function _apply_cache_preferences!()
  budget = @load_preference("cache_budget_bytes", nothing)
  budget === nothing && return nothing

  configure_caches!(;
    budget=Int(budget),
    bwb_frac=Float64(@load_preference("bwb_pair_cache_fraction", _DEFAULT_BWB_FRAC)),
    structural_frac=Float64(
      @load_preference("structural_cache_fraction", _DEFAULT_STRUCTURAL_FRAC)
    ),
  )
end

# ─── Public API ───────────────────────────────────────────────────────────────

"""
    configure_caches!(; budget::Integer=_default_cache_budget(),
                       bwb_frac::Real=0.20,
                       structural_frac::Real=0.10)

Resize all LRU caches according to the given total memory budget and per-cache
fractions. The budget is in bytes; fractions should sum to ≤ 1.0.

 The structural fraction is split among the marked-Dynkin, tangent-reps,
 cotangent-reps, and the two cotangent exterior power caches (35%, 25%, 25%,
 7.5%, 7.5% respectively).

# Examples
```julia
# Use 2 GiB total for caches
configure_caches!(budget = 2 * 1024^3)

# Use 500 MiB with more budget for Borel–Weil–Bott
configure_caches!(budget = 500 * 1024^2, bwb_frac = 0.50)
```
"""
function configure_caches!(;
  budget::Integer=_default_cache_budget(),
  bwb_frac::Real=_DEFAULT_BWB_FRAC,
  structural_frac::Real=_DEFAULT_STRUCTURAL_FRAC,
)
  b = Int(budget)
  bf = Float64(bwb_frac)
  sf = Float64(structural_frac)

  resize!(_BWB_WEIGHT_CACHE; maxsize=_cache_maxsize(b, bf))
  resize!(_marked_dynkin_cache; maxsize=_cache_maxsize(b, sf * 0.35))
  resize!(_tangent_reps_cache; maxsize=_cache_maxsize(b, sf * 0.25))
  resize!(_cotangent_reps_cache; maxsize=_cache_maxsize(b, sf * 0.25))
  resize!(_COTANGENT_POWER_CACHE; maxsize=_cache_maxsize(b, sf * 0.075))
  resize!(_FILTERED_COTANGENT_POWER_CACHE; maxsize=_cache_maxsize(b, sf * 0.075))
  nothing
end

"""
    clear_caches!()

Empty all PartialFlagVarieties and Semisimple.jl LRU caches, and release the
caches of the varieties. Resets hit/miss counters.
"""
function clear_caches!()
  # The caches of a variety are replaced, not emptied: emptying a dictionary costs
  # as much as its capacity, whatever it holds.
  for (_, data) in _marked_dynkin_cache
    data.caches = _new_variety_caches()
  end
  empty!(_marked_dynkin_cache)
  empty!(_tangent_reps_cache)
  empty!(_cotangent_reps_cache)
  empty!(_COTANGENT_POWER_CACHE)
  empty!(_FILTERED_COTANGENT_POWER_CACHE)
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

julia> info.bwb_weight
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
    bwb_weight=LRUCache.cache_info(_BWB_WEIGHT_CACHE),
  )
end
