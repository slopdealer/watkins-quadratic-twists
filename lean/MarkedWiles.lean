import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.Group.Subgroup.Ker
import Mathlib.SetTheory.Cardinal.Finite

/-! Finite cardinality argument with extra local structures.
The data are homomorphisms of actual additive groups. No vector-space
assumptions, and the reduction to cohomology need not split additively.
-/
namespace Watkins.MarkedWiles

open Function

variable {A B : Type*} [AddCommGroup A] [AddCommGroup B]

theorem fiberCard (f : A →+ B) (h : Surjective f) :
    Nat.card A = Nat.card B * Nat.card f.ker := by
  choose g hg using h
  let e : A ≃ B × f.ker :=
    { toFun := fun a => (f a, ⟨a - g (f a), by
        change f (a - g (f a)) = 0
        rw [map_sub, hg, sub_self]⟩)
      invFun := fun p => p.2.val + g p.1
      left_inv := fun a => sub_add_cancel a _
      right_inv := by
        rintro ⟨b,⟨a,ha⟩⟩
        change f a = 0 at ha
        ext <;> simp [ha, hg] }
  rw [Nat.card_congr e, Nat.card_prod]

/-- M is the space of cocycles together with all choices of flags.
Z forgets the flags and H takes cohomology with trace-zero scalars.
T is equivalence by full frame motion (trace unrestricted).
The last hypothesis expresses that the stabilizer consists of scalars,
whose cardinality is the index of L in E. -/
theorem markedCount {M Z H T L E : Type*}
    [AddCommGroup M] [AddCommGroup Z] [AddCommGroup H]
    [AddCommGroup T] [AddCommGroup L] [AddCommGroup E]
    [Finite L] [Finite E]
    (forget : M →+ Z) (red : Z →+ H) (unframe : M →+ T)
    (boundary : L →+ red.ker) (change : E →+ unframe.ker)
    (hf : Surjective forget) (hr : Surjective red) (hu : Surjective unframe)
    (hb : Surjective boundary) (hc : Surjective change)
    (stabilizer : Nat.card E = Nat.card L * Nat.card change.ker) :
    Nat.card T * Nat.card boundary.ker = Nat.card H * Nat.card forget.ker := by
  have e : Nat.card unframe.ker = Nat.card L := by
    apply Nat.eq_of_mul_eq_mul_right (Nat.card_pos (α := change.ker))
    exact (fiberCard change hc).symm.trans stabilizer
  apply Nat.eq_of_mul_eq_mul_right (Nat.card_pos (α := L))
  calc
    _ = Nat.card T * Nat.card unframe.ker * Nat.card boundary.ker := by
      rw [e, mul_right_comm]
    _ = Nat.card H * Nat.card red.ker * Nat.card forget.ker * Nat.card boundary.ker := by
      rw [← fiberCard unframe hu, fiberCard forget hf, fiberCard red hr]
    _ = _ := by rw [fiberCard boundary hb]; ac_rfl

#print axioms markedCount
end Watkins.MarkedWiles
