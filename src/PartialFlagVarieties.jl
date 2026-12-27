# ═══════════════════════════════════════════════════════════════════════════════
#  PartialFlagVarieties.jl
#
#  A Julia package for computing with partial flag varieties G/P using
#  runtime marked Dynkin data built on Semisimple.jl.
#
#  Provides:
#   - MarkedDynkinType: runtime encoding of G/P
#   - PartialFlagVariety: named user-facing wrapper
#   - IrrepLevi: irreducible representations of the Levi subgroup
#   - CompletelyReducibleBundle: equivariant bundles on G/P
#   - Cohomology: sheaf cohomology via Borel–Weil–Bott
#   - Constructions: named constructors (Gr, OGr, SGr, ℙⁿ, etc.)
# ═══════════════════════════════════════════════════════════════════════════════

module PartialFlagVarieties

using Semisimple
using LRUCache
using OffsetArrays: OffsetMatrix, OffsetVector
using Preferences
using PrettyTables
using StaticArrays
using LinearAlgebra
using Combinatorics
using PrecompileTools
using Distributed: myid

# ─── Extend Semisimple.jl functions (avoids name collisions) ─────────────────

import Semisimple: dimension, dual, tensor_product, exterior_power, symmetric_power
import Semisimple: n_components
import Semisimple: rank, degree

# ─── Cache budget (computed before any cache is created) ─────────────────────

const _MIN_CACHE_BUDGET = 256 * 1024^2  # 256 MiB floor

_default_cache_budget() = max(div(Int(Sys.total_memory()), 10), _MIN_CACHE_BUDGET)

const _DEFAULT_TENSOR_FRAC = 0.70
const _DEFAULT_BWB_FRAC = 0.20
const _DEFAULT_STRUCTURAL_FRAC = 0.10

_cache_maxsize(budget::Int, fraction::Float64) = max(1, round(Int, budget * fraction))

# The size in bytes of a cache entry, estimated from its length. `Base.summarysize`
# walks the whole value at every insertion.
_cache_bytes(::Any) = 256
_cache_bytes(value::AbstractVector) = 64 + 256 * length(value)

# ─── Core types and infrastructure ───────────────────────────────────────────

include("MarkedDynkinType.jl")
include("PartialFlagVariety.jl")
include("IrrepLevi.jl")
include("CompletelyReducibleBundle.jl")
include("FilteredBundle.jl")
include("ExternalProducts.jl")
include("UniversalBundles.jl")
include("Cohomology.jl")
include("Projections.jl")
include("Constructions.jl")
include("Koszul.jl")
include("ZeroLoci.jl")
include("ZeroLocusBundles.jl")
include("Kunneth.jl")
include("Labels.jl")
include("ExceptionalCollections.jl")
include("CompleteIntersections.jl")
include("Hodge.jl")
include("CacheConfig.jl")
include("SpectralSequence.jl")

# ─── Reexport commonly used Semisimple.jl types ──────────────────────────────

using Semisimple: TypeA, TypeB, TypeC, TypeD, TypeE, TypeF4, TypeG2
using Semisimple: DynkinType, SimpleDynkinType, ProductDynkinType
using Semisimple: WeightLatticeElem, WeylCharacter, fundamental_weight, weyl_vector
using Semisimple: coefficients

export TypeA, TypeB, TypeC, TypeD, TypeE, TypeF4, TypeG2
export DynkinType, SimpleDynkinType, ProductDynkinType
export WeightLatticeElem, WeylCharacter, fundamental_weight, weyl_vector
export rank
export coefficients
export degree

# ─── Export Lie-extended functions and package-specific functions ─────────────

export dimension, dual, tensor_product, exterior_power, symmetric_power
export n_components
export tangent_weights, positive_nonparabolic_roots, positive_parabolic_roots
export direct_sum, is_summand, external_direct_sum, external_tensor_product
export twist, product
export parse_dynkin_type, sub_dynkin_type, sub_dynkin_ordering
export graded_pieces, total_bundle, filtered_tangent_bundle, filtered_cotangent_bundle
export n_filtration_steps
export universal_subbundle, universal_quotient_bundle, spinor_bundle
export is_ample, ampleness_index
export is_orthogonal_grassmannian, is_projective_space, is_quadric
export tautological_bundles, universal_subbundles
export hodge_numbers, twisted_hodge_numbers, hochschild_cohomology, is_hodge_tate
export PolyvectorParallelogram
export ZeroLocus, ZeroLocusBundle, zero_locus, ambient_variety, defining_bundle, is_sublocus
export is_complete_intersection
export restrict
export codimension, normal_bundle, conormal_bundle
export koszul_terms
export is_calabi_yau, is_strict_calabi_yau, is_strongly_fano, is_rigid
export solve_ses_cohomology, solve_koszul_filtration
export AffineExpr, is_determined, is_zero_expr, symbolic_variable
export solve_ses_cohomology_symbolic, solve_koszul_filtration_symbolic
export hodge_numbers_symbolic
export configure_caches!, clear_caches!, cache_info
export zerolocus62_label

# ─── Startup banner ──────────────────────────────────────────────────────────

function _print_banner()
  v = pkgversion(@__MODULE__)
  version_str = v === nothing ? "dev" : string(v)

  println()
  printstyled(" ██████╗     "; color=:blue)
  print("██╗")
  printstyled("██████╗  "; color=:red)
  println(" │  equivariant bundles on partial flag varieties G/P")

  printstyled("██╔════╝    "; color=:blue)
  print("██╔╝")
  printstyled("██╔══██╗"; color=:red)
  println("  │  cohomology via the Borel–Weil–Bott theorem")

  printstyled("██║  ███╗  "; color=:blue)
  print("██╔╝ ")
  printstyled("██████╔╝"; color=:red)
  println("  │")

  printstyled("██║   ██║ "; color=:blue)
  print("██╔╝  ")
  printstyled("██╔═══╝ "; color=:red)
  println("  │  Docs:    https://homogeneous.tools")

  printstyled("╚██████╔╝"; color=:blue)
  print("██╔╝   ")
  printstyled("██║     "; color=:red)
  println("  │  Version: ", version_str)

  printstyled(" ╚═════╝ "; color=:blue)
  print("╚═╝    ")
  printstyled("╚═╝     "; color=:red)
  println("  │")
end

# ─── Initialization ──────────────────────────────────────────────────────────

function __init__()
  # Suppress the Semisimple.jl startup banner: PartialFlagVarieties will show its own
  set_preferences!(Semisimple, "show_banner" => false)

  # Apply any user cache preferences from LocalPreferences.toml
  _apply_cache_preferences!()

  # Don't show the banner on worker processes or when stdout is too narrow
  if myid() == 1 && displaysize(stdout)[2] >= 80
    _print_banner()
  end
  return nothing
end

@compile_workload begin
  # Precompile the hot paths: IrrepLevi construction, BWB cohomology,
  # euler_characteristic, and the Koszul / zero-locus pipeline.
  let X = Gr(2, 5)
    O = structure_sheaf(X)
    euler_characteristic(O)
    betti_numbers(X)
    L = line_bundle(X, 1)
    direct_sum(L, L)
    Z = zero_locus(L)
    euler_characteristic(Z)
    hodge_numbers(Z)
    betti_numbers(Z)
  end
end

end # module PartialFlagVarieties
