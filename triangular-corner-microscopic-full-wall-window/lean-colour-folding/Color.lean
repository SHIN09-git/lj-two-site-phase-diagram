import Std

namespace TriangularColor
-- a+bω in ℤ[ω], with ω²+ω+1=0. The pair operations are exact.
abbrev E := Int × Int
def add (x y : E) : E := (x.1+y.1,x.2+y.2)
def mul (x y : E) : E :=
  (x.1*y.1-x.2*y.2, x.1*y.2+x.2*y.1-x.2*y.2)
def phase (j : Nat) : E :=
  if j%3=0 then (1,0) else if j%3=1 then (0,1) else (-1,-1)
def conj (x : E) : E := (x.1-x.2,-x.2)
def sum (xs : List E) : E := xs.foldr add (0,0)
def c : List Nat := [0,1,2]
-- Unnormalized DFT cross-load on the complete three quotient cosets.
def gram (a b : Nat) : E :=
  sum (c.map (fun j => mul (conj (phase (a*j))) (phase (b*j))))
theorem foldOrthogonality :
  c.all (fun a => c.all (fun b => gram a b == (if a=b then (3,0) else (0,0)))) = true := by
  decide
-- This quantifies over arbitrary exponents, and compares the correct residues.
theorem phase_periodic (j : Nat) : phase j = phase (j%3) := by
  simp [phase]
-- Positivity of both the amplitude and a complex-square expansion is not assumed.
def normSq (x : E) : Int := x.1*x.1-x.1*x.2+x.2*x.2
theorem normScaledIdentity (x : E) :
  4*normSq x = (2*x.1-x.2)*(2*x.1-x.2)+3*(x.2*x.2) := by
  unfold normSq
  grind
-- The three projected amplitudes, with no numerical trigonometry.
def row (k : Nat) (x y z : E) : E :=
  add x (add (mul (phase k) y) (mul (phase (2*k)) z))
theorem exactParseval (x y z : E) :
    normSq (row 0 x y z) + normSq (row 1 x y z) + normSq (row 2 x y z) =
    3*(normSq x+normSq y+normSq z) := by
  unfold row phase add mul normSq
  simp
  grind
theorem normSq_nonnegative (x : E) : 0 ≤ normSq x := by
  have sq (v : Int) : 0 ≤ v*v := by
    by_cases hv : 0 ≤ v
    · exact Int.mul_nonneg hv hv
    · have hn : v ≤ 0 := by omega
      exact Int.mul_nonneg_of_nonpos_of_nonpos hn hn
  have h₁ := sq (2*x.1-x.2)
  have h₂ := sq x.2
  have h := normScaledIdentity x
  omega
#print axioms exactParseval
#print axioms normSq_nonnegative
#print axioms foldOrthogonality
#print axioms phase_periodic
#print axioms normScaledIdentity
end TriangularColor
