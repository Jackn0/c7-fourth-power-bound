module

public import Crossing
public import RankCuts
public import FromRoundTwo

@[expose] public section


/- This file combines statements about geometry, not a verified evaluator of
   the catalogues. Each remaining computation has its own explicit hypothesis. -/
namespace Join111
open Finset Crossing111
open scoped Classical

def target (S : Code) := ok S ∧ S.card = 111

def full (S : Code) (i : Axis) := ∃ t, (win S i t).card = 33

def mark (S : Code) : Rank111.Marks := high S

def picked (S : Code) (R : Rank111.Order) (p q : Rank111.Tip) :=
  p.1 ≠ q.1 ∧ Rank111.occurs (mark S) p ∧ Rank111.occurs (mark S) q ∧
  R p q < 3904 ∧ Rank111.lower (mark S) R (R p q) ∧
  ∀ w, Rank111.occurs (mark S) w → Rank111.stays R w (R p q)

/-- The four finite tests and the 3-dimensional bound are inputs, not axioms.
    'multi' needs the preceding rounds. 'cut' is a single 32-chart test.
    'zero' and 'single' refer to the new exhaustive tests. -/
structure Inputs (R : Code → Rank111.Order) : Prop where
  cap33 : ∀ S, target S → ∀ i t, (win S i t).card ≤ 33
  multi : ∀ S, target S → ∀ i j, full S i → full S j → i = j
  cut : ∀ S, target S → (∀ i, cap S i) → ∀ p, Rank111.occurs (mark S) p →
      ¬ Rank111.stays (R S) p 3904
  zero : ∀ S, target S → (∀ i, cap S i) →
      (∀ i, 5 ≤ (mark S i).card) → ∀ p q, picked S (R S) p q → False
  single : ∀ S, target S → ∀ i t, (win S i t).card = 33 →
      (∀ j, i ≠ j → cap S j ∧ 5 ≤ (mark S j).card) → False

variable {R : Code → Rank111.Order}

theorem noSingle (H : Inputs R) {S : Code} (hs : target S) (i : Axis) : ¬full S i := by
  rintro ⟨t,ht⟩
  refine H.single S hs i t ht ?_
  intro j d
  have hj : cap S j := by
    intro u
    have s := H.cap33 S hs j u
    have ne : (win S j u).card ≠ 33 :=
      fun h => d (H.multi S hs i j ⟨t,ht⟩ ⟨u,h⟩)
    omega
  exact ⟨hj, five hs.2 j hj⟩

theorem noTarget (H : Inputs R) (S : Code) (hs : target S) : False := by
  have no : ∀ i, cap S i := by
    intro i t
    have s := H.cap33 S hs i t
    have ne : (win S i t).card ≠ 33 := fun h => noSingle H hs i ⟨t,h⟩
    omega
  have n : ∀ i, 5 ≤ (mark S i).card := fun i => five hs.2 i (no i)
  obtain ⟨p,q,h⟩ := Rank111.earliest n (H.cut S hs no)
  exact H.zero S hs no n p q h

theorem bounds (H : Inputs R) : Puncture.Bound 4 110 ∧ Puncture.Bound 5 385 := by
  have b : Puncture.Bound 4 110 := by
    apply Puncture.forbid.mp
    rintro ⟨S,size,valid⟩
    exact noTarget H S ⟨valid,size⟩
  exact ⟨b, Puncture.next b⟩

theorem gap (H : Inputs R) (n : ℕ) (S : Code) (size : S.card = n)
    (safe : ok S) (more : n > 108) : n = 109 ∨ n = 110 := by
  have h := (bounds H).1 S safe
  change S.card ≤ 110 at h
  omega

#print axioms noSingle
#print axioms noTarget
#print axioms bounds
#print axioms gap
end Join111
