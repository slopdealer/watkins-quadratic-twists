import FiniteWiles
import MarkedWiles

/-!
Normalizing 1-cocycles at an element of order three. The comparison
counts fibers of a map on cohomology and invariants simultaneously.
The only conditions on chosen cochains are pointwise, so the same
argument works on subgroups cut out by arbitrary local conditions.
-/

namespace Watkins.CocycleBound

open Function FiniteWiles

variable {G S H : Type*} {n : ℕ} [NeZero n]

abbrev D (m : ℕ) := ZMod m × ZMod m × ZMod m

/-- Difference on quadratic tensors for X ↦ Y, Y ↦ -X-Y. -/
def atThree (u : D n) : D n :=
  (u.2.2 - u.1, 2 * u.2.2 - 2 * u.2.1, u.1 - u.2.1)

omit [NeZero n] in
theorem line {u : D n} (h : atThree u = 0) : u = (u.2.1, u.2.1, u.2.1) := by
  have h₁ : u.2.2 - u.1 = 0 := congrArg Prod.fst h
  have h₂ : u.1 - u.2.1 = 0 := congrArg (fun z => z.2.2) h
  exact Prod.ext (sub_eq_zero.mp h₂) (Prod.ext rfl
    ((sub_eq_zero.mp h₁).trans (sub_eq_zero.mp h₂)))

/-- In characteristic two, τ-1 sends (x,y) to (x+y,x).
There is exactly one way to normalize any cochain value at τ. -/
theorem normalize (u v : ZMod 2) :
    ∃! z : ZMod 2 × ZMod 2, (z.1+z.2,z.1) = (u,v) := by
  refine ⟨(v,u-v), ?_, ?_⟩
  · simp
  · rintro ⟨a,b⟩ h
    obtain ⟨rfl,rfl⟩ := Prod.mk.inj h
    simp

/-- Points killed by m in a cyclic group embed into Fin m. -/
theorem encode {m : ℕ} (hm : 0 < m) {y : ZMod n}
    (hy : (m : ZMod n)*y = 0) : ∃ k : Fin m, m*y.val = n*k.val := by
  have d : n ∣ m*y.val := by
    apply (ZMod.natCast_eq_zero_iff _ _).mp
    rw [Nat.cast_mul, ZMod.natCast_zmod_val, hy]
  obtain ⟨k,hk⟩ := d
  have e : n*k < n*m := by
    rw [← hk, mul_comm n m]
    exact Nat.mul_lt_mul_of_pos_left y.val_lt hm
  exact ⟨⟨k, Nat.lt_of_mul_lt_mul_left e⟩,hk⟩

/-- A representative of every chosen class in the image is enough.
No additive splitting of the map on cohomology is necessary. -/
theorem simultaneous [Finite H] {m : ℕ} (hm : 0 < m)
    (δ : D n →+ (G → D n)) (τ : G) (hτ : ∀ u, δ u τ = atThree u)
    (C : S → G → D n) (hC : Injective C) (zeroAt : ∀ x, C x τ = 0)
    (π : S → H)
    (rel : ∀ x y, π x = π y → ∃ u, δ u = C x - C y)
    (size : ∀ x y z, δ (z,z,z) = C x - C y → (m : ZMod n)*z = 0) :
    Nat.card S * Nat.card δ.ker ≤ Nat.card H * m := by
  classical
  -- Choose the section in the image, retaining its preimage for size.
  let B := Set.range π
  have chooseBase (k : B) : ∃ y, π y = k.val := k.property
  choose b hb using chooseBase
  let a (x : S) := b ⟨π x,x,rfl⟩
  have lift (x : S) := rel x (a x) (hb ⟨π x,x,rfl⟩).symm
  choose u hu using lift
  let V (p : S × δ.ker) := u p.1 + p.2.val
  have hv (p : S × δ.ker) : δ (V p) = C p.1 - C (a p.1) := by
    have hk : δ p.2.val = 0 := p.2.property
    simp [V,hu,hk]
  have vl (p : S × δ.ker) : V p = ((V p).2.1,(V p).2.1,(V p).2.1) := by
    apply line
    rw [← hτ,hv,Pi.sub_apply,zeroAt,zeroAt,sub_self]
  have enc (p : S × δ.ker) := encode hm
    (size p.1 (a p.1) (V p).2.1 ((congrArg δ (vl p)).symm.trans (hv p)))
  choose k hk using enc
  let f (p : S × δ.ker) : H × Fin m := (π p.1,k p)
  have inj : Injective f := by
    intro p q eq
    obtain ⟨e,h⟩ := Prod.mk.inj eq
    have ev : (V p).2.1 = (V q).2.1 := by
      apply ZMod.val_injective n
      apply Nat.eq_of_mul_eq_mul_left hm
      rw [hk,hk,h]
    have same : V p = V q := (vl p).trans (by rw [ev]; exact (vl q).symm)
    have ea : a p.1 = a q.1 := congrArg b (Subtype.ext e)
    have sp : p.1 = q.1 := by
      apply hC
      have h' := (hv p).symm.trans ((congrArg δ same).trans (hv q))
      rw [ea] at h'
      exact (sub_left_inj).mp h'
    apply Prod.ext sp
    apply Subtype.ext
    change u p.1 + p.2.val = u q.1 + q.2.val at same
    rw [sp] at same
    exact add_left_cancel same
  have h := Nat.card_le_card_of_injective f inj
  rw [Nat.card_prod, Nat.card_prod, Nat.card_fin] at h
  exact h

/-- Odd integers act injectively on a group killed by a power of two. -/
theorem cancelOdd {R : Type*} [CommRing R] (j : ℕ) (t z : R)
    (hz : (2:R)^j*z = 0) (h : (1+2*t)*z = 0) : z = 0 := by
  induction j with
  | zero => simpa using hz
  | succ j ih =>
    apply ih
    rw [pow_succ, mul_assoc] at hz
    have e : z = -(t * (2*z)) := by
      apply eq_neg_of_add_eq_zero_left
      calc
        _ = (1+2*t)*z := by ring
        _ = 0 := h
    calc
      _ = (2:R)^j * -(t * (2*z)) := congrArg ((2:R)^j * ·) e
      _ = -(t * (2^j * (2*z))) := by ring
      _ = 0 := by rw [hz,mul_zero,neg_zero]

theorem detect {j : ℕ} {c : ℤ} {m : ℕ} (z : ZMod (2^j))
    (div : ¬ (2 * (m:ℤ) ∣ c)) (cases : m = 2 ∨ m = 4)
    (h : (c : ZMod (2^j)) * z = 0) : (m : ZMod (2^j))*z = 0 := by
  have factor : ∃ k t : ℤ, k * c = (1 + 2*t) * (m:ℤ) := by
    rcases cases with rfl | rfl
    · by_cases h2 : 2 ∣ c
      · exact ⟨1,c/4,by omega⟩
      · exact ⟨2,c/2,by omega⟩
    · by_cases h4 : 4 ∣ c
      · exact ⟨1,c/8,by omega⟩
      · by_cases h2 : 2 ∣ c
        · exact ⟨2,c/4,by omega⟩
        · exact ⟨4,c/2,by omega⟩
  obtain ⟨k,t,e⟩ := factor
  have ef := congrArg (Int.cast : ℤ → ZMod (2^j)) e
  simp only [Int.cast_mul,Int.cast_add,Int.cast_one,Int.cast_ofNat,Int.cast_natCast] at ef
  apply cancelOdd j (t : ZMod (2^j))
  · have zz : (2 : ZMod (2^j))^j = 0 := by
      simpa only [Nat.cast_pow, Nat.cast_ofNat] using (ZMod.natCast_self (2^j))
    rw [zz,zero_mul]
  · rw [← mul_assoc,← ef,mul_assoc,h,mul_zero]

/-- Equations on the fixed line for the second test element. -/
def onLine (a b c d : ℤ) (z : ZMod n) : D n :=
  (((pure a b 1 1 1-1 : ℤ) : ZMod n)*z,
   ((mixed a b c d 1 1 1-1 : ℤ) : ZMod n)*z,
   ((pure d c 1 1 1-1 : ℤ) : ZMod n)*z)

/-- Necessary equations for a square in the top layer. -/
def square (u : D n) : Prop :=
  2*u.1 = 0 ∧ u.2.1 = 0 ∧ 2*u.2.2 = 0

omit [NeZero n] in
theorem square_sub {u v : D n} (h : square u) (k : square v) : square (u-v) := by
  rcases h with ⟨h₁,h₂,h₃⟩
  rcases k with ⟨k₁,k₂,k₃⟩
  change 2*(u.1-v.1) = 0 ∧ u.2.1-v.2.1 = 0 ∧ 2*(u.2.2-v.2.2) = 0
  simp only [mul_sub,h₁,h₂,h₃,k₁,k₂,k₃,sub_self,and_self]

/-- At det ≡ 3 mod 4 or det ≡ 5 mod 8, respectively, only two
or four coefficient values are possible for the invariant line. -/
theorem cyclotomic {j m : ℕ} (u b c v t : ℤ)
    (hm : m = 2 ∨ m = 4)
    (det : (1+2*u)*(1+2*v) - (2*b)*(2*c) = 1+(m:ℤ)*(1+2*t))
    (z : ZMod (2^j))
    (h : square (onLine (1+2*u) (2*b) (2*c) (1+2*v) z)) :
    (m : ZMod (2^j))*z = 0 := by
  unfold square onLine at h
  dsimp only at h
  obtain ⟨h₁,h₂,h₃⟩ := h
  rcases hm with rfl | rfl
  · have bad := modFour (1+2*u) b c (1+2*v) 1 0 1 t det
    exact detect z (by simpa using bad) (Or.inl rfl) h₂
  · by_cases e₁ : 4 ∣ pure (1+2*u) (2*b) 1 1 1 - 1
    · by_cases e₃ : 4 ∣ pure (1+2*v) (2*c) 1 1 1 - 1
      · have bad := modEight u b c v 1 0 1 t e₁ e₃ det
        exact detect z (by simpa using bad) (Or.inr rfl) h₂
      · apply detect (c := 2 * (pure (1+2*v) (2*c) 1 1 1 - 1)) z
          (by omega) (Or.inr rfl)
        rw [Int.cast_mul, Int.cast_ofNat, mul_assoc]
        exact h₃
    · apply detect (c := 2 * (pure (1+2*u) (2*b) 1 1 1 - 1)) z
        (by omega) (Or.inr rfl)
      rw [Int.cast_mul, Int.cast_ofNat, mul_assoc]
      exact h₁

/-- If the boundary operator is given at two test elements as stated,
the chosen normalized cochains give a simultaneous bound on kernel
loss and global invariants. G may be infinite. -/
theorem selmer [Finite H] {j m : ℕ} (u b c v t : ℤ)
    (hm : m = 2 ∨ m = 4)
    (det : (1+2*u)*(1+2*v) - (2*b)*(2*c) = 1+(m:ℤ)*(1+2*t))
    (δ : D (2^j) →+ (G → D (2^j))) (τ g : G)
    (hτ : ∀ w, δ w τ = atThree w)
    (hg : ∀ z, δ (z,z,z) g = onLine (1+2*u) (2*b) (2*c) (1+2*v) z)
    (C : S → G → D (2^j)) (hC : Injective C)
    (zeroAt : ∀ x, C x τ = 0) (pureAt : ∀ x, square (C x g))
    (π : S → H) (rel : ∀ x y, π x = π y → ∃ w, δ w = C x - C y) :
    Nat.card S * Nat.card δ.ker ≤ Nat.card H * m := by
  apply simultaneous (by omega) δ τ hτ C hC zeroAt π rel
  intro x y z hz
  apply cyclotomic u b c v t hm det
  rw [← hg,hz,Pi.sub_apply]
  exact square_sub (pureAt x) (pureAt y)

#print axioms normalize
#print axioms simultaneous
#print axioms cyclotomic
#print axioms selmer

end Watkins.CocycleBound
