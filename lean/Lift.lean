module

public import Frames

@[expose] public section


/- The unweighted intersection equations, even with 5 units of excess,
   admit abstract families. An ambient point must itself fit the charts.
   This file verifies that correction. No numerical table is an axiom. -/
namespace Lift111
open Finset Crossing111 Weighted111 Frames111
open scoped Classical
abbrev Catalogue := Axis → Pool

def allows (x : Word) (i : Axis) (t : Z) (X : Code) :=
  (x i = t ∨ x i = t+1) → blank i x ∈ X

noncomputable def places (A : Family) : Code :=
  univ.filter fun x => ∀ i t, inPlay (A i t) → allows x i t (A i t)

theorem subsetPlaces (S : Code) : S ⊆ places (diagrams S) := by
  intro x hx
  refine mem_filter.mpr ⟨mem_univ _, ?_⟩
  intro i t _ e
  exact mem_image.mpr ⟨x,mem_filter.mpr ⟨hx,e⟩,rfl⟩

theorem capacity {S : Code} (size : S.card = 111) :
    111 ≤ (places (diagrams S)).card :=
  size ▸ card_le_card (subsetPlaces S)

noncomputable def value (P : Catalogue) (x : Word) (i : Axis) (t : Z) : ℕ :=
  if ∃ X, P i t X ∧ allows x i t X ∧ X.card = 33 then 2 else
  if ∃ X, P i t X ∧ allows x i t X ∧ X.card = 32 then 1 else 0

noncomputable def remaining (P : Catalogue) : Code :=
  univ.filter fun x => ∀ i, 5 ≤ ∑ t : Z, value P x i t

theorem pointValue {A : Family} (okA : FamilyOK A) {P : Catalogue}
    (stock : ∀ i, retains A i (P i)) {x : Word} (fits : x ∈ places A)
    (i : Axis) (t : Z) : pts (A i t) ≤ value P x i t := by
  by_cases high : inPlay (A i t)
  · have hit := (mem_filter.mp fits).2 i t high
    have pt := stock i t high
    have small := (okA.charts i t high).2.2
    have large : 32 ≤ (A i t).card := high
    unfold pts value
    by_cases h : (A i t).card = 33
    · rw [ite_eq_left (show ∃ X, P i t X ∧ allows x i t X ∧ X.card = 33
          from ⟨_,pt,hit,h⟩)]
      omega
    · have e : (A i t).card = 32 := by omega
      rw [ite_eq_left (show ∃ X, P i t X ∧ allows x i t X ∧ X.card = 32
          from ⟨_,pt,hit,e⟩)]
      split <;> omega
  · unfold inPlay at high
    unfold pts
    omega

theorem remainingUpper {A : Family} (okA : FamilyOK A) {P : Catalogue}
    (stock : ∀ i, retains A i (P i)) : places A ⊆ remaining P := by
  intro x hx
  refine mem_filter.mpr ⟨mem_univ _,fun i => ?_⟩
  exact (okA.weight i).trans (sum_le_sum fun t _ => pointValue okA stock hx i t)

theorem short {A : Family} (okA : FamilyOK A) {P : Catalogue}
    (stock : ∀ i, retains A i (P i)) (few : (remaining P).card ≤ 110) :
    ¬ 111 ≤ (places A).card := by
  have h := (card_le_card (remainingUpper okA stock)).trans few
  omega

/-- Five finite inputs. The last one is weaker than Frames111.Tests.many.
    It allows abstract families when too few ambient positions fit. -/
structure Tests : Prop where
  noSmallTile : ¬ ThreePairs.tiling (Slice111.conflict (d:=2)) 10 4
  zero : forbidPattern 0
  single : forbidPattern 1
  pair : forbidPattern 2
  many : ∀ A : Family, FamilyOK A → 3 ≤ (fullAxes A).card →
    111 ≤ (places A).card → False

theorem rule (p : Tests) (A : Family) (h : FamilyOK A) :
    (places A).card ≤ 110 := by
  obtain ⟨T,ht⟩ := select h
  have z : (fullAxes A).card ≠ 0 := fun e => p.zero A _ T e ht
  have o : (fullAxes A).card ≠ 1 := fun e => p.single A _ T e ht
  have b : (fullAxes A).card ≠ 2 := fun e => p.pair A _ T e ht
  apply Nat.le_of_not_gt
  exact p.many A h (by omega)

theorem bound (p : Tests) : Puncture.Bound 4 110 ∧ Puncture.Bound 5 385 := by
  have b : Puncture.Bound 4 110 := by
    apply Puncture.forbid.mp
    rintro ⟨S,size,h⟩
    have lower := capacity (S:=S) size
    have upper := rule p _ (realized (Slice111.threeBound.mpr p.noSmallTile) h size)
    omega
  exact ⟨b,Puncture.next b⟩

theorem asWords (p : Tests) :
    ∀ S : Finset (Fin 4 → Fin 7),
      (∀ x ∈ S, ∀ y ∈ S, x ≠ y → ∃ i : Fin 4,
        ¬ (x i = y i ∨ ((x i).val+1)%7 = (y i).val ∨ ((y i).val+1)%7 = (x i).val)) →
      S.card ≤ 110 := (bound p).1

#print axioms subsetPlaces
#print axioms capacity
#print axioms pointValue
#print axioms remainingUpper
#print axioms short
#print axioms rule
#print axioms bound
#print axioms asWords
end Lift111
