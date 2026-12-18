# Exact three-colour folding certificate

This standalone Lean 4 certificate verifies the finite three-character algebra
used in section 1 of the full microscopic wall-window analysis. The quotient
has three sites with character values 1, ω, and ω². We realize the
cyclotomic ring by integer pairs with ω² + ω + 1 = 0. The Gram matrix is
exactly 3I before normalization (not a floating-point tolerance).
The Parseval identity is symbolic for arbitrary three amplitudes in this
integer-pair algebra, with an additional exact nonnegativity proof of the norm.
It does not formalize the physical Bloch phase at arbitrary real k, the
continuum smoothing kernel, the microscopic interaction-energy remainder,
wall minimization, or a Gibbs statement. No native computation is trusted.

With Lean 4.24.0 on PATH, run:

    sha256sum -c SHA256SUMS
    lake build
    lake env lean Color.lean

The source prints its theorem dependencies explicitly.
