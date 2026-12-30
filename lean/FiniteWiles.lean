import Mathlib.Tactic.Ring
import Mathlib.Data.Int.Basic

/-!
Local algebra for the finite Greenberg-Wiles argument. No use of the
trace on End/scalars in mixed characteristic. All congruences below
are statements about integral representatives.
-/
namespace Watkins.FiniteWiles

def pure (a b X Y Z : ℤ) := a^2*X + a*b*Y + b^2*Z
def mixed (a b c d X Y Z : ℤ) := 2*a*c*X+(a*d+b*c)*Y+2*b*d*Z

/-- A fixed quadratic modulo 4 with odd mixed coefficient has no
off-diagonal variation mod 4 in the kernel of reduction mod 2. -/
theorem strengthen (u v X w Z : ℤ)
    (h : 4 ∣ pure (1+2*u) (2*v) X (1+2*w) Z - X) : 4 ∣ 2*v := by
  have e : pure (1+2*u) (2*v) X (1+2*w) Z - X =
      2*v + 4*((u+u^2)*X + v*(u+w+2*u*w) + v^2*Z) := by
    unfold pure
    ring
  rw [e] at h
  omega

/-- The mixed coefficient distinguishes a cyclotomic increment from
a square-class correction as soon as each off-diagonal is 0 mod s. -/
theorem increment (s a b c d X w Z t : ℤ)
    (h : a*d - (s*b)*(s*c) = 1 + s*(1+2*t)) :
    ∃ k : ℤ, mixed a (s*b) (s*c) d X (1+2*w) Z - (1+2*w) = s*(1+2*k) := by
  refine ⟨a*c*X + b*d*Z + s*b*c*(1+2*w) + w + t + 2*t*w, ?_⟩
  have e : a*d = 1+s*(1+2*t)+(s*b)*(s*c) := by omega
  unfold mixed
  rw [e]
  ring

theorem modFour (a b c d X w Z t : ℤ)
    (h : a*d - (2*b)*(2*c) = 1 + 2*(1+2*t)) :
    ¬ (4 ∣ mixed a (2*b) (2*c) d X (1+2*w) Z - (1+2*w)) := by
  obtain ⟨k,e⟩ := increment 2 a b c d X w Z t h
  rw [e]
  omega

theorem modEight (u b c v X w Z t : ℤ)
    (first : 4 ∣ pure (1+2*u) (2*b) X (1+2*w) Z - X)
    (last : 4 ∣ pure (1+2*v) (2*c) Z (1+2*w) X - Z)
    (h : (1+2*u)*(1+2*v) - (2*b)*(2*c) = 1 + 4*(1+2*t)) :
    ¬ (8 ∣ mixed (1+2*u) (2*b) (2*c) (1+2*v) X (1+2*w) Z - (1+2*w)) := by
  obtain ⟨r,hr⟩ := strengthen u b X w Z first
  obtain ⟨s,hs⟩ := strengthen v c Z w X last
  rw [hr, hs] at h ⊢
  obtain ⟨k,e⟩ := increment 4 (1+2*u) r s (1+2*v) X w Z t h
  rw [e]
  omega

/-- Eliminating the inertia constraint in the fixed symmetric tensor.
B = D - x*C. The resulting two-variable row has the required image. -/
theorem symRow {R : Type*} [CommRing R] (p x b C D : R) :
    x*(D-x*C) + x^2*C = x*D ∧
    (p-1)*(D-x*C)+2*b*C = (p-1)*D + (2*b-(p-1)*x)*C := by
  constructor <;> ring

/-- Cross-multiply the two reduced logarithmic equations. -/
theorem lowerEntry {R : Type*} [CommRing R] (p x b A C Y : R)
    (h : p*x*C = (1-p)*A) (g : 2*p*x*Y = 2*b*A) :
    2*b*p*x*C = (1-p)*(2*p*x*Y) := by
  rw [mul_assoc (2*b) p x, mul_assoc (2*b) (p*x), h, g]
  ring

/-- Integer length version of the last comparison. The hypotheses are
numerical consequences of the stated arithmetic inputs, not formalizations
of global duality or of the modularity theorem. -/
theorem assemble (w s q j r i a d g t v e dy cost inf : ℤ)
    (primal : w = t + 1)
    (wiles : w = 1 - i + r + a + d + g)
    (dual : s ≤ r + cost + inf + e)
    (oddPlaces : q + cost + v + i + e ≤ a + 1)
    (dyadic : j + dy ≤ d)
    (realPlace : inf ≤ g+j) :
    s + q - 1 + v + dy ≤ t := by omega

/-- The upper entry after extracting a fourth root of -w² is a + 2z
with a = (χ-1)/2. The four residues of a give the quadratic character
of -2 plus z in the pure coefficient of the Dickson difference. -/
theorem unitCorrection (r : Fin 4) (t z : ℤ) :
    let a : ℤ := 4*t + (r.val : ℤ)
    let b : ℤ := a + 2*z
    let χ : ℤ := 1+2*a
    4 ∣ pure χ b 1 1 1 - 1 - 2*((r.val / 2 : ℕ) + z) := by
  dsimp [pure]
  have e : ∀ s : ℤ, 4 ∣
      (1 + 2*(4*t+s))^2 * 1 +
      (1 + 2*(4*t+s)) * (4*t+s+2*z) * 1 +
      (4*t+s+2*z)^2 * 1 - 1 - 2*z - (7*s^2 + 5*s) := by
    intro s
    refine ⟨28*t^2 + 14*t*s + 5*t + 8*t*z + 2*s*z + z^2, ?_⟩
    ring
  have h : 4 ∣ 7*(r.val : ℤ)^2 + 5*(r.val : ℤ) - 2*((r.val / 2 : ℕ) : ℤ) := by
    revert r
    decide
  have H := e (r.val : ℤ)
  omega

#print axioms unitCorrection
#print axioms modFour
#print axioms modEight
#print axioms symRow
#print axioms lowerEntry
#print axioms assemble
end Watkins.FiniteWiles
