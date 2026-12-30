import Mathlib.Tactic.Ring

/-!
Coefficient identities for the primitive degree sum. No analytic continuation,
local reduction classification or prime counts are assumed by these identities.
The operator below is multiplication by the Euler polynomial 1 - a*T.
-/
namespace Watkins.EulerFactors
variable {R : Type*} [CommRing R]

def op (a : R) (f : ℕ → R) : ℕ → R
  | 0 => f 0
  | n+1 => f (n+1) - a * f n

def oneSeries : ℕ → R
  | 0 => 1
  | _+1 => 0

theorem cancel (a : R) {f g : ℕ → R} (h : op a f = op a g) : f = g := by
  funext n
  induction n with
  | zero => exact congrFun h 0
  | succ n ih =>
    have e := congrFun h (n+1)
    simp only [op, ih] at e
    exact sub_left_inj.mp e

theorem swap (a b : R) (f : ℕ → R) : op a (op b f) = op b (op a f) := by
  funext n
  match n with
  | 0 => rfl
  | 1 => simp only [op]; ring
  | n+2 => simp only [op]; ring

/-- The coefficient square sequence has a cubic denominator with numerator 1+p*T.
The two roots may coincide. No division by their difference is involved. -/
theorem cubic (x y : R) (a : ℕ → R) (a₀ : a 0 = 1) (a₁ : a 1 = x+y)
    (step : ∀ n, a (n+2) = (x+y)*a (n+1) - x*y*a n) :
    op (x^2) (op (y^2) (op (x*y) (fun n => a n ^ 2))) =
    op (-(x*y)) oneSeries := by
  funext n
  match n with
  | 0 => simp [op, oneSeries, a₀]
  | 1 => simp only [op, oneSeries, a₁, a₀]; ring
  | 2 => simp only [op, oneSeries, step 0, a₁, a₀]; ring
  | n+3 =>
    simp only [op, oneSeries, step (n+1), step n]
    ring

theorem good (x y : R) (a b : ℕ → R) (a₀ : a 0 = 1) (a₁ : a 1 = x+y)
    (step : ∀ n, a (n+2) = (x+y)*a (n+1) - x*y*a n)
    (b₀ : b 0 = 1) (b₁ : b 1 = a 1 ^ 2)
    (conv : ∀ n, b (n+2) = a (n+2)^2 + (x*y)^2*b n) :
    op (x^2) (op (y^2) (op (x*y) (op (x*y) b))) = oneSeries := by
  have e : op (-(x*y)) (op (x*y) b) = (fun n => a n^2) := by
    funext n
    match n with
    | 0 => simp [op, b₀, a₀]
    | 1 => simp only [op, b₁]; ring
    | n+2 => simp only [op, conv n]; ring
  apply cancel (-(x*y))
  rw [swap (-(x*y)) (x^2), swap (-(x*y)) (y^2), swap (-(x*y)) (x*y), e]
  exact cubic x y a a₀ a₁ step

/-- u = 1 at multiplicative primes and u = ε*p at tame additive primes. -/
theorem bad (p u : R) (b : ℕ → R) (b₀ : b 0 = 1)
    (step : ∀ n, b (n+1) = p^(n+1) + u*b n) :
    op p (op u b) = oneSeries := by
  have h : op u b = fun n => p^n := by
    funext n
    match n with
    | 0 => simp [op, b₀]
    | n+1 => simp [op, step n]
  rw [h]
  funext n
  match n with
  | 0 => simp [op, oneSeries]
  | n+1 => simp [op, oneSeries, pow_succ']

/-- The mixed coefficient in GLn's symmetric square convention is ad+bc.
In the inertial eigenbasis its sign relative to determinant distinguishes
Frobenius preserving the two lines from Frobenius exchanging them. -/
theorem mixed (a b c d : R) :
    ((b = 0 ∧ c = 0) → a*d+b*c = a*d-b*c) ∧
    ((a = 0 ∧ d = 0) → a*d+b*c = -(a*d-b*c)) := by
  constructor <;> rintro ⟨rfl, rfl⟩ <;> simp

#print axioms good
#print axioms bad
#print axioms mixed
end Watkins.EulerFactors
