# Twisted Hodge numbers of smooth complete intersections in projective space.
# Flenner, Divisorenklassengruppen quasihomogener Singularitäten (1981),
# §§8.8–8.11, with all weights one and in characteristic zero.

# Return the multidegree after eliminating linear equations, or nothing if
# this presentation is not a complete intersection in projective space.
function _complete_intersection_degrees(Z::ZeroLocus)
  X = ambient_variety(Z)
  is_projective_space(X) || return nothing
  m = only(marked_nodes(X))
  degrees = Int[]
  for c in components(defining_bundle(Z))
    degree(c) == 1 || return nothing
    a = coefficients(p_dominant_weight(c))[m]
    a > 0 || return nothing
    a > 1 && push!(degrees, a)
  end
  return degrees
end

# The coefficient of z^p in
#   (1 + zt)^(N+1) / (1 + z) × ∏ᵢ (1 - t^aᵢ) / (1 + zt^aᵢ)
# records the twists of line bundles on ℙᴺ representing Ω^p_Z in K-theory.
# Store only the powers of t that occur, independently of the requested twist.
function _flenner_coefficients(N::Int, degrees::Vector{Int}, d::Int)
  # Koszul resolution of the structure sheaf.
  numerator = Dict(0 => big(1))
  for a in degrees
    for (s, c) in copy(numerator)
      numerator[s + a] = get(numerator, s + a, 0) - c
    end
  end

  # Euler and conormal sequences. Division by 1 + zt^a uses the
  # already divided coefficient of z^(p-1).
  rows = Dict{Int,BigInt}[]
  for p in 0:(d - 1)
    b = binomial(big(N + 1), p)
    push!(rows, Dict(s + p => b * c for (s, c) in numerator))
  end
  for a in [0; degrees]
    for p in 1:(d - 1)
      for (s, c) in rows[p]
        rows[p + 1][s + a] = get(rows[p + 1], s + a, 0) - c
      end
    end
  end
  return rows
end

function _complete_intersection_hodge(d::Int, degrees::Vector{Int}, twist::Int)
  # Every line bundle on a finite smooth intersection has degree(Z) sections.
  d == 0 && return fill(AffineExpr(prod(degrees; init=big(1))), 1, 1)

  j = abs(big(twist))
  N = d + length(degrees)
  K = sum(degrees) - N - 1
  rows = _flenner_coefficients(N, degrees, d)
  M = fill(AffineExpr(0), d + 1, d + 1)

  # The first and last rows follow from the Hilbert function, adjunction
  # and Serre duality. Line bundles have no intermediate cohomology.
  hilbert(k) = sum(
    c * binomial(N + k - s, N) for (s, c) in first(rows) if s <= k; init=big(0)
  )
  M[1, 1] = AffineExpr(hilbert(j))
  M[1, end] = AffineExpr(hilbert(K - j))
  M[end, 1] = AffineExpr(hilbert(K + j))
  M[end, end] = AffineExpr(hilbert(-j))

  for p in 1:(d - 1)
    # Flenner's formula for global sections at positive twists uses only
    # nonnegative shifts j - s. The full sum gives the Euler characteristic.
    χ = big(0)
    h0 = big(0)
    for (s, c) in rows[p + 1]
      term = c * binomial(N + j - s, N)
      χ += term
      j > 0 && s <= j && (h0 += term)
    end
    M[p + 1, 1] = AffineExpr(h0)

    # Apart from the untwisted diagonal, the only remaining group has
    # p + q = d. In even dimension the middle entry includes the diagonal.
    if j == 0 && 2 * p != d
      M[p + 1, p + 1] = AffineExpr(1)
      χ -= (-1)^p
    end
    M[p + 1, d - p + 1] = AffineExpr((-1)^(d - p) * (χ - h0))
  end

  # Serre duality sends (p, q, j) to (d - p, d - q, -j).
  return twist < 0 ? reverse(M; dims=(1, 2)) : M
end
