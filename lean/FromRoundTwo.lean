module

public import Mathlib

@[expose] public section


/- Geometry of C7 from the exact task predicate.  The only external
   mathematical input in fourthAndFifth is the absence of a 112-set. -/
namespace Puncture
open Finset
abbrev Z := Fin 7
abbrev W (d : ℕ) := Fin d → Z
abbrev Code (d : ℕ) := Finset (W d)
def near (u v : Z) : Prop :=
  u = v ∨ (u.val + 1) % 7 = v.val ∨ (v.val + 1) % 7 = u.val
def Indep {d : ℕ} (S : Code d) : Prop :=
  ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ∃ i : Fin d, ¬ near (x i) (y i)
def Bound (d n : ℕ) : Prop := ∀ S : Code d, Indep S → S.card ≤ n

variable {d : ℕ}
def band (S : Code (d+1)) (j : Z) :=
  S.filter fun x => x 0 = j ∨ x 0 = j+1
def drop (x : W (d+1)) : W d := fun i => x i.succ

theorem sub {S T : Code d} (h : Indep S) (ht : T ⊆ S) : Indep T :=
  fun x hx y hy => h x (ht hx) y (ht hy)

theorem apart {S : Code (d+1)} (h : Indep S) (j : Z)
    {x y : W (d+1)} (hx : x ∈ band S j) (hy : y ∈ band S j) (ne : x ≠ y) :
    ∃ i : Fin d, ¬ near (drop x i) (drop y i) := by
  have same : ∀ a b c : Z, (a = c ∨ a = c+1) → (b = c ∨ b = c+1) →
      (a = b ∨ (a.val + 1) % 7 = b.val ∨ (b.val + 1) % 7 = a.val) := by
    decide +kernel
  obtain ⟨i,hi⟩ := h x (mem_filter.mp hx).1 y (mem_filter.mp hy).1 ne
  refine Fin.cases ?_ ?_ i hi
  · intro h0
    exact (h0 (same _ _ j (mem_filter.mp hx).2 (mem_filter.mp hy).2)).elim
  · intro k hk
    exact ⟨k,hk⟩

theorem injective {S : Code (d+1)} (h : Indep S) (j : Z) :
    Set.InjOn drop (↑(band S j) : Set (W (d+1))) := by
  intro x hx y hy eq
  by_contra hne
  obtain ⟨i,hi⟩ := apart h j hx hy hne
  exact hi (Or.inl (congrFun eq i))

theorem projected {S : Code (d+1)} (h : Indep S) (j : Z) :
    Indep ((band S j).image drop) := by
  intro p hp q hq ne
  obtain ⟨x,hx,rfl⟩ := mem_image.mp hp
  obtain ⟨y,hy,rfl⟩ := mem_image.mp hq
  exact apart h j hx hy (fun e => ne (congrArg drop e))

theorem twice (S : Code (d+1)) : ∑ j : Z, (band S j).card = 2*S.card := by
  have aux : ∀ a : Z, (∑ j : Z, if a=j ∨ a=j+1 then 1 else (0 : ℕ)) = 2 := by
    decide +kernel
  calc
    _ = ∑ j : Z, ∑ x ∈ S, if x 0 = j ∨ x 0 = j+1 then 1 else (0 : ℕ) := by
      simp [band]
    _ = ∑ _x ∈ S, (2:ℕ) := by
      rw [sum_comm]
      exact sum_congr rfl fun x _ => aux (x 0)
    _ = _ := by simp [mul_comm]

theorem next {m : ℕ} (bound : Bound d m) : Bound (d+1) (7*m/2) := by
  intro S h
  have hb : (∑ j : Z, (band S j).card) ≤ ∑ _j : Z, m := by
    apply sum_le_sum
    intro j _
    have b := bound _ (projected h j)
    rwa [card_image_iff.mpr (injective h j)] at b
  rw [twice] at hb
  simp only [sum_const, card_univ, Fintype.card_fin, smul_eq_mul] at hb
  omega

theorem forbid {m : ℕ} : (¬ ∃ S : Code d, S.card = m+1 ∧ Indep S) ↔ Bound d m := by
  constructor
  · intro missing S h
    by_contra larger
    have ample : m+1 ≤ S.card := by omega
    obtain ⟨T,_,ht,sz⟩ := exists_subsuperset_card_eq (empty_subset S) (by simp) ample
    exact missing ⟨T,sz,sub h ht⟩
  · rintro b ⟨T,sz,ok⟩
    have := b T ok
    omega

theorem fourthAndFifth (exclude : ¬ ∃ T : Code 4, T.card = 112 ∧ Indep T) :
    Bound 4 111 ∧ Bound 5 388 := by
  have b : Bound 4 111 := forbid.mp exclude
  exact ⟨b,next b⟩

theorem task : (¬ (by
  classical
  exact
    let near : (m : ℕ) → Fin m → Fin m → Prop :=
      fun m s t => s = t ∨ (s.val + 1) % m = t.val ∨ (t.val + 1) % m = s.val
    let Indep : (m k : ℕ) → Finset (Fin k → Fin m) → Prop :=
      fun m k S => ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ∃ i : Fin k, ¬ near m (x i) (y i)
    ∃ S : Finset (Fin 4 → Fin 7), S.card = 109 ∧ Indep 7 4 S)) ↔ Bound 4 108 := by
  exact forbid

#print axioms sub
#print axioms apart
#print axioms injective
#print axioms projected
#print axioms twice
#print axioms next
#print axioms forbid
#print axioms fourthAndFifth
#print axioms task
end Puncture
