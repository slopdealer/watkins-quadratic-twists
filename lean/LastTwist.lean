import Mathlib.Tactic.Ring

/-! The finite computation for 106276b1. The arithmetic identification of the two
maps and their dimensions is external. No finite field or elliptic curve oracle. -/
namespace Watkins.LastTwist

abbrev Triple := ℕ × ℕ × ℕ

/-- Multiplication mod (4, x^3-x^2-54*x+169). Here
x^3 = 3+2*x+x^2 and x^4 = 3+x+3*x^2 over ℤ/4. -/
def mul (u v : Triple) : Triple :=
  let d := u.2.1*v.2.2 + u.2.2*v.2.1
  let e := u.2.2*v.2.2
  ((u.1*v.1+3*d+3*e)%4,
   (u.1*v.2.1+u.2.1*v.1+2*d+e)%4,
   (u.1*v.2.2+u.2.1*v.2.1+u.2.2*v.1+d+3*e)%4)

def seventh (u : Triple) : Triple :=
  let s := mul u u
  mul (mul s s) (mul u s)

/-- Base, conjugate, the other odd line, and the even line. -/
theorem lines :
    seventh (3,3,0) = (1,2,2) ∧
    seventh (1,0,1) = (3,2,0) ∧
    seventh (3,1,0) = (3,2,0) ∧
    seventh (3,2,0) = (3,2,0) := by decide +kernel

inductive BitPair
  | z | a | b | c
  deriving DecidableEq
open BitPair

def rotate : BitPair → BitPair
  | z => z
  | a => b
  | b => c
  | c => a

def xor : BitPair → BitPair → BitPair
  | z, y => y
  | x, z => x
  | a, b | b, a => c
  | b, c | c, b => a
  | c, a | a, c => b
  | _, _ => z

theorem cancel (x y : BitPair) : xor x y = z ↔ x = y := by
  cases x <;> cases y <;> decide

/-- A simultaneous rotation-invariant subgroup containing (a,a) is the
diagonal if it is proper. This isolates the use of the rank-three input. -/
theorem graph (P : BitPair → BitPair → Prop)
    (sum : ∀ x y u v, P x y → P u v → P (xor x u) (xor y v))
    (rot : ∀ x y, P x y → P (rotate x) (rotate y))
    (seed : P a a) (proper : ¬ ∀ x y, P x y) :
    ∀ x y, P x y ↔ x = y := by
  have diag : ∀ x, P x x := by
    intro x
    cases x
    · exact sum _ _ _ _ seed seed
    · exact seed
    · exact rot _ _ seed
    · exact rot _ _ (rot _ _ seed)
  intro x y
  constructor
  · intro h
    by_contra hne
    have hz : P z (xor y x) := by
      have t := sum _ _ _ _ h (diag x)
      rwa [(cancel x x).mpr rfl] at t
    have nz : xor y x ≠ z := fun e => hne ((cancel _ _).mp e).symm
    have axis : P z a := by
      generalize xor y x = w at hz nz
      cases w
      · exact (nz rfl).elim
      · exact hz
      · exact rot _ _ (rot _ _ hz)
      · exact rot _ _ hz
    have anyAxis : ∀ w, P z w := by
      intro w
      cases w
      · exact diag z
      · exact axis
      · exact rot _ _ axis
      · exact rot _ _ (rot _ _ axis)
    apply proper
    intro u v
    have t := sum _ _ _ _ (diag u) (anyAxis (xor u v))
    have s : xor u z = u := by cases u <;> rfl
    have t' : xor u (xor u v) = v := by cases u <;> cases v <;> rfl
    rwa [s, t'] at t
  · rintro rfl
    exact diag x

theorem opposite (x : BitPair) (ha : x = z ∨ x = a) (hb : x = z ∨ x = b) :
    x = z := by
  rcases ha with h | rfl
  · exact h
  · rcases hb with h | h <;> contradiction

#print axioms lines
#print axioms graph
#print axioms opposite
end Watkins.LastTwist
