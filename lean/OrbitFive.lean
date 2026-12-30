import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.LinearIndependent.Basic
import Mathlib.Algebra.BigOperators.Fin

/-! The nonconstant part of a five-cycle has dimension at least four.
It suffices to take a single binary linear functional nonzero at x and
to test a relation and its translates. -/
namespace Watkins.OrbitFive

abbrev k := ZMod 2

set_option maxHeartbeats 1000000 in
theorem fourRows :
    ∀ b c d A B C D : k, let e := -(1 + b + c + d)
    A + B*b + C*c + D*d = 0 →
    A*b + B*c + C*d + D*e = 0 →
    A*c + B*d + C*e + D = 0 →
    A*d + B*e + C + D*b = 0 →
    A = 0 ∧ B = 0 ∧ C = 0 ∧ D = 0 := by
  decide

variable {V : Type*} [AddCommGroup V] [Module k V]

theorem orbit (s : V →ₗ[k] V) (x : V) (f : V →ₗ[k] k)
    (hx : f x = 1)
    (cyc : s (s (s (s (s x)))) = x)
    (norm : x + s x + s (s x) + s (s (s x)) + s (s (s (s x))) = 0)
    (A B C D : k)
    (h : A • x + B • s x + C • s (s x) + D • s (s (s x)) = 0) :
    A = 0 ∧ B = 0 ∧ C = 0 ∧ D = 0 := by
  have row := congrArg f norm
  simp only [map_add, map_zero, hx] at row
  have he : f (s (s (s (s x)))) = -(1 + f (s x) + f (s (s x)) + f (s (s (s x)))) :=
    eq_neg_of_add_eq_zero_right row
  have h1 := congrArg s h
  have h2 := congrArg s h1
  have h3 := congrArg s h2
  have z0 := congrArg f h
  have z1 := congrArg f h1
  have z2 := congrArg f h2
  have z3 := congrArg f h3
  simp only [map_add, map_zero, map_smul, smul_eq_mul, cyc, hx, he, mul_one]
    at z0 z1 z2 z3
  exact fourRows (f (s x)) (f (s (s x))) (f (s (s (s x)))) A B C D z0 z1 z2 z3

#print axioms fourRows
#print axioms orbit
end Watkins.OrbitFive
