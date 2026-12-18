# Six-well wall distances: two endpoint laws

**Stage draft (18 December 2026).** Author-checked; not independently reviewed. The series check and numerical controls below are not formal proofs. This note records the reduced wall metric only. It establishes no claim about a finite atomistic cell, equilibrium at positive temperature, measured materials, or a simultaneous parameter/atomistic limit.

## Model and normalization

On the color cube `q ∈ [-1,1]^3`, set
`V(q) = 4 − (1/2) Σ_(i<j) (q_i − q_j)^2` and
`Gθ = (1−θ) I + θ 11ᵀ`. The wall cost is the infimum of
`∫ √V(q) √(dqᵀ Gθ dq)`. The six wells are the vertices with color sum ±1, ordered by cube adjacency. Use σ = π/2, the one-edge cost. Write τ for the distance across two edges (same color sum) and χ for that across three (opposite vertices).

## Reported endpoint laws

- For −1/2 ≤ θ ≤ 0, the author obtains τ = 2σ and χ = 3σ. At θ = −1/2, Gθ is degenerate, and the statement is about the projected metric. Negative θ here denotes an abstract color coupling, not the usual untruncated two-power Mie potential.
- As θ ↑ 1, write ε = 1−θ. The same-sum distance has the expansion
  `τ/σ = √(6ε) [1 − π²ε/144 − π²(31π²+320)ε²/138240 + O(ε³)]`.
  The opposite-well distance satisfies `(χ−σ)/τ → 1/2`. This is an ordered asymptotic in the reduced metric.

## Proof map

1. **Nonpositive coupling.** At θ = 0 the elementary bound `V ≥ Σ(1−q_i²)` permits a separate coordinate-variation calibration. At θ = −1/2 project away the sum direction. The remaining potential is radial quadratic on a regular hexagon. Interior stationary paths solve the harmonic oscillator equation. Tangency on side normals separated by 60° or 120° forces a zero-speed vertex; opposite normals or a radial interior path run at the half-period cost of four edge steps. They cannot beat a shortest boundary path. Concavity of the square root interpolates the lower bounds from −1/2 and 0; a boundary path has the same cost at both endpoints.
2. **Same-sum distance near θ = 1.** Compare with the shared-face straight path. The separate coordinate-variation bound excludes departing by 0.6 or more from the shared hat: its lower bound is `√(1−θ)[2σ + 2∫₀^.6 √(2c−c²) dc]`, strictly above `√(6(1−θ))σ`. Project to the shared hat in the metric Gθ, with a fold across the symmetry plane and a projection onto the boundary of the admissible quadrant when needed. The reduced minimizer has a free harmonic arc and boundary segments. With κ² = 3(1+θ)/(1−θ), its contact angle 0 < φ < π/2 solves
   `κ cot(φ/κ) = tan φ + (κ²+3)/(2 tan φ)`.
   The coefficient signs in the power series of φ times the difference of the two sides change once, giving uniqueness. For the expansion put u = κ⁻² and φ = π/2 − u z and apply the implicit-function expansion (the expression u cot(uz) is regular at u = 0). Keep the two short contact segments; deleting them before expanding changes the result.
3. **Opposite-well distance.** At fixed total color S, write optical coordinates p and use the excess R = V − (1−S²)₊. The line element is bounded from below by the sum of its one-dimensional S-cost and `√ε √R |dp|`. The fixed-S coordinate calibration uses the designated color's two sorted differences d₁,d₂ and the two truncated semicircle primitives with radii 1+S and 1−S: their gradient sum is bounded by √R in the optical metric. Passing from lowest to middle rank costs at least K(1+S)², and passing from middle to highest costs at least K(1−S)², with K = √6π/8. A near-optimal path spends only O(√ε) excess on varying S away from the low-R edge tubes; the two optical changes occur at limiting ordered totals S₁ ≥ S₂. The two costs therefore total at least 2K. The matching path takes two adjacent optical edges near S = 0, with the longitudinal speed chosen by equality in the two-term Cauchy bound. The endpoint singularity in this speed is integrable, and the path joins the outer exact edges.
   
## Checks and limits

The author checked the shooting expansion symbolically through ε² and used eight high-coupling numerical comparisons for its leading correction. A finite grid was used as a diagnostic for the ranking inequality; the proof relies on the analytic inequality and the branch-transition argument, not on that grid. No Lean proof or independent rerun is claimed for this note.
