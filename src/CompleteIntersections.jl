# Twisted Hodge numbers of smooth complete intersections in projective space.
# Flenner, Divisorenklassengruppen quasihomogener Singularitäten (1981),
# §§8.8–8.11, with all weights equal to one.

function _hypersurface_degrees(Z::ZeroLocus)
  m = only(marked_nodes(ambient_variety(Z)))
  return (coefficients(p_dominant_weight(c))[m] for c in components(defining_bundle(Z)))
end

function _is_projective_complete_intersection(Z::ZeroLocus)
  return is_projective_space(ambient_variety(Z)) &&
         is_complete_intersection(Z) &&
         all(>(0), _hypersurface_degrees(Z))
end

# Subtract t^a g(t) from f(t), with exponents as dictionary keys.
function _subtract_shifted!(f, g, a)
  for (s, c) in g
    f[s + a] = get(f, s + a, 0) - c
  end
  return f
end

# The coefficient of z^p in
#   (1 + zt)^(N+1) / (1 + z) × ∏ᵢ (1 - t^aᵢ) / (1 + zt^aᵢ)
# records the twists of line bundles on ℙᴺ representing Ω^p_Z in K-theory.
# Store only the powers of t that occur, independently of the requested twist.
function _flenner_coefficients(N::Int, degrees::Vector{Int}, d::Int)
  # Koszul resolution of the structure sheaf.
  numerator = Dict(0 => big(1))
  for a in degrees
    _subtract_shifted!(numerator, copy(numerator), a)
  end

  # Euler and conormal sequences. Division by 1 + zt^a uses the
  # already divided coefficient of z^(p-1).
  rows = OffsetVector{Dict{Int,BigInt}}(undef, 0:(d - 1))
  for p in eachindex(rows)
    b = binomial(big(N + 1), p)
    rows[p] = Dict(s + p => b * c for (s, c) in numerator)
  end
  for a in [0; degrees]
    for p in 1:(d - 1)
      _subtract_shifted!(rows[p], rows[p - 1], a)
    end
  end
  return rows
end

function _complete_intersection_hodge(Z::ZeroLocus, twist::Int)
  d = dimension(Z)
  # Eliminate linear equations by passing to their common linear subspace.
  degrees = Int[a for a in _hypersurface_degrees(Z) if a > 1]
  M = OffsetMatrix(fill(AffineExpr(0), d + 1, d + 1), 0:d, 0:d)

  # Every line bundle on a finite smooth intersection has degree(Z) sections.
  if d == 0
    M[0, 0] = AffineExpr(prod(degrees; init=big(1)))
    return M
  end

  j = abs(big(twist))
  N = d + length(degrees)
  K = sum(degrees) - N - 1
  rows = _flenner_coefficients(N, degrees, d)

  # The first and last rows follow from the Hilbert function, adjunction
  # and Serre duality. Line bundles have no intermediate cohomology.
  hilbert(k) = sum(
    c * binomial(N + k - s, N) for (s, c) in rows[0] if s <= k; init=big(0)
  )
  M[0, 0] = AffineExpr(hilbert(j))
  M[0, d] = AffineExpr(hilbert(K - j))
  M[d, 0] = AffineExpr(hilbert(K + j))
  M[d, d] = AffineExpr(hilbert(-j))

  for p in 1:(d - 1)
    # Flenner's formula for global sections at positive twists uses only
    # nonnegative shifts j - s. The full sum gives the Euler characteristic.
    χ = big(0)
    h0 = big(0)
    for (s, c) in rows[p]
      term = c * binomial(N + j - s, N)
      χ += term
      if j > 0 && s <= j
        h0 += term
      end
    end
    M[p, 0] = AffineExpr(h0)

    # Apart from the untwisted diagonal, the only remaining group has
    # p + q = d. In even dimension the middle entry includes the diagonal.
    if j == 0 && 2 * p != d
      M[p, p] = AffineExpr(1)
      χ -= (-1)^p
    end
    M[p, d - p] = AffineExpr((-1)^(d - p) * (χ - h0))
  end

  # Serre duality sends (p, q, j) to (d - p, d - q, -j).
  return twist < 0 ? reverse(M; dims=(1, 2)) : M
end
