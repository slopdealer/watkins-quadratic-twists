import Mathlib.Tactic.Ring
import Mathlib.Data.Nat.Basic
import Mathlib.Algebra.Order.Ring.Nat

/-! Check the integer rounding in degree_sieve including the product split. The analytic kernel and the sieve are external. -/
namespace Watkins.DegreeMoments

def iterate (x b W : ℕ) : ℕ → ℕ
  | 0 => x
  | i+1 => iterate x b W i * b / W

theorem splitProduct (x b W : ℕ) (pos : 0 < W) :
    (x / W)*b + (x%W*b)/W = x*b/W := by
  conv_rhs => lhs; lhs; rw [← Nat.mod_add_div x W]
  rw [Nat.add_mul, Nat.mul_assoc, Nat.add_mul_div_left _ _ pos, Nat.add_comm]

theorem rounding (x b W i : ℕ) (h : b < W) :
    iterate x b W i * W^i ≤ x*b^i ∧
    x*b^i ≤ (iterate x b W i + i)*W^i := by
  induction i with
  | zero => simp [iterate]
  | succ i ih =>
    let t := iterate x b W i
    have hw : 0 < W := Nat.zero_lt_of_lt h
    have a : (t*b/W)*W ≤ t*b := Nat.div_mul_le_self _ _
    have u : t*b ≤ (t*b/W+1)*W := by
      have c := Nat.mod_add_div (t*b) W
      have d := Nat.mod_lt (t*b) hw
      rw [Nat.add_mul, Nat.one_mul, Nat.mul_comm (t*b/W)]
      omega
    constructor
    · calc
        iterate x b W (i+1) * W^(i+1) = (t*b/W)*W*W^i := by
          rw [iterate, pow_succ', ← mul_assoc]
        _ ≤ (t*b)*W^i := Nat.mul_le_mul_right _ a
        _ = (t*W^i)*b := by ring
        _ ≤ x*b^i*b := Nat.mul_le_mul_right _ ih.1
        _ = x*b^(i+1) := by ring
    · calc
        x*b^(i+1) = (x*b^i)*b := by ring
        _ ≤ ((t+i)*W^i)*b := Nat.mul_le_mul_right _ ih.2
        _ = (t*b+i*b)*W^i := by ring
        _ ≤ ((t*b/W+1)*W+i*W)*W^i :=
          Nat.mul_le_mul_right _ (Nat.add_le_add u (Nat.mul_le_mul_left i h.le))
        _ = (iterate x b W (i+1)+(i+1))*W^(i+1) := by
          rw [iterate]; dsimp [t]; ring

#print axioms splitProduct
#print axioms rounding
end Watkins.DegreeMoments
