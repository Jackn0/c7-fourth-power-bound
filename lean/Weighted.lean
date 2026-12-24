module

public import Crossing
public import Slices

@[expose] public section


/- A relation on lists of 3D charts. Different charts on one axis need not
   come from a single code, and we impose no within-axis compatibility. -/
namespace Weighted111
open Finset Crossing111
open scoped Classical

abbrev Family := Axis → Z → Code

def pts (X : Code) := X.card - 31
def inPlay (X : Code) := 32 ≤ X.card

def proper (i : Axis) (X : Code) :=
  ok X ∧ (∀ x ∈ X, x i = 0) ∧ X.card ≤ 33

structure FamilyOK (A : Family) : Prop where
  charts : ∀ i t, inPlay (A i t) → proper i (A i t)
  weight : ∀ i, 5 ≤ ∑ t : Z, pts (A i t)
  matchAt : ∀ i j, i ≠ j → ∀ s t, inPlay (A i s) → inPlay (A j t) →
    view (A i s) j t = view (A j t) i s

def uses33 (A : Family) (i : Axis) := ∃ s, (A i s).card = 33

def diagrams (S : Code) : Family := fun i t => view S i t

theorem excess {w : Z → ℕ} (hw : (∑ k, w k) = 222) :
    5 ≤ ∑ k, (w k - 31) := by
  have h : (∑ k, w k) ≤ ∑ k, (31 + (w k - 31)) := by
    apply sum_le_sum
    intro k _
    omega
  rw [sum_add_distrib] at h
  simp only [sum_const, card_univ, Fintype.card_fin, smul_eq_mul] at h
  omega

theorem realized (b : Puncture.Bound 3 33) {S : Code} (h : ok S)
    (size : S.card = 111) : FamilyOK (diagrams S) := by
  constructor
  · intro i t _
    obtain ⟨eq,safe⟩ := readout h i t
    refine ⟨safe,?_,eq.le.trans (Slice111.anyDirection b S h i t)⟩
    intro x hx
    obtain ⟨y,_,rfl⟩ := mem_image.mp hx
    simp [blank]
  · intro i
    apply excess (w:=fun k => (view S i k).card)
    calc
      _ = ∑ k, (win S i k).card := sum_congr rfl fun k _ => (readout h i k).1
      _ = 222 := by rw [mass,size]
  · intro i j ne s t _ _
    exact same_face S ne s t

theorem plainFive {A : Family} (h : FamilyOK A) {i : Axis} (small : ¬uses33 A i) :
    5 ≤ (univ.filter fun t => (A i t).card = 32).card := by
  have aux : (∑ t, pts (A i t)) ≤
      ∑ t, if (A i t).card = 32 then (1:ℕ) else 0 := by
    apply sum_le_sum
    intro t _
    have n : (A i t).card ≠ 33 := fun e => small ⟨t,e⟩
    by_cases big : inPlay (A i t)
    · have b := (h.charts i t big).2.2
      unfold pts
      split <;> omega
    · unfold inPlay at big
      unfold pts
      split <;> omega
  have s := (h.weight i).trans aux
  simpa only [← sum_filter,sum_const,smul_eq_mul,mul_one] using s

/-- For weighted pruning use a single best score at each opposing slot.
    Two different 32 answers in a slot never count twice. -/
noncomputable def best (Q : Pool) (i j : Axis) (s t : Z) (X : Code) : ℕ :=
  if ∃ Y, Q t Y ∧ view X j t = view Y i s ∧ Y.card = 33 then 2 else
  if ∃ Y, Q t Y ∧ view X j t = view Y i s ∧ Y.card = 32 then 1 else 0

def retains (A : Family) (i : Axis) (P : Pool) :=
  ∀ s, inPlay (A i s) → P s (A i s)

def prune (i j : Axis) (P Q : Pool) : Pool :=
  fun s X => P s X ∧ 5 ≤ ∑ t : Z, best Q i j s t X

theorem support {A : Family} (h : FamilyOK A) {i j : Axis} (ne : i ≠ j)
    {Q : Pool} (q : retains A j Q) {s : Z} (hs : inPlay (A i s)) (t : Z) :
    pts (A j t) ≤ best Q i j s t (A i s) := by
  by_cases live : inPlay (A j t)
  · have f := h.matchAt i j ne s t hs live
    have b := (h.charts j t live).2.2
    have r := q t live
    have l : 32 ≤ (A j t).card := live
    unfold pts best
    by_cases eq : (A j t).card = 33
    · rw [ite_eq_left (show ∃ Y, Q t Y ∧ view (A i s) j t = view Y i s ∧ Y.card = 33
          from ⟨_,r,f,eq⟩)]
      omega
    · have e : (A j t).card = 32 := by omega
      rw [ite_eq_left (show ∃ Y, Q t Y ∧ view (A i s) j t = view Y i s ∧ Y.card = 32
          from ⟨_,r,f,e⟩)]
      split <;> omega
  · unfold inPlay at live
    unfold pts
    omega

theorem keep {A : Family} (h : FamilyOK A) {i j : Axis} (ne : i ≠ j)
    {P Q : Pool} (p : retains A i P) (q : retains A j Q) :
    retains A i (prune i j P Q) := by
  intro s hs
  exact ⟨p s hs, (h.weight j).trans (sum_le_sum fun t _ => support h ne q hs t)⟩

def sweep (i j : Axis) : ℕ → Pool × Pool → Pool × Pool
  | 0, pq => pq
  | n+1, pq =>
    let prev := sweep i j n pq
    let left := prune i j prev.1 prev.2
    (left, prune j i prev.2 left)

theorem allSteps {A : Family} (h : FamilyOK A) {i j : Axis} (ne : i ≠ j)
    {P Q : Pool} (p : retains A i P) (q : retains A j Q) (n : ℕ) :
    retains A i (sweep i j n (P,Q)).1 ∧ retains A j (sweep i j n (P,Q)).2 := by
  induction n with
  | zero => exact ⟨p,q⟩
  | succ n ih =>
    have hp := keep h ne ih.1 ih.2
    exact ⟨hp, keep h ne.symm ih.2 hp⟩

/-- Both inputs are finite mathematical propositions. This theorem does
    not import results from ordinary C++ or GPU code into the kernel. -/
theorem upper (small : ¬ ThreePairs.tiling (Slice111.conflict (d:=2)) 10 4)
    (none : ∀ A, FamilyOK A → False) :
    Puncture.Bound 4 110 ∧ Puncture.Bound 5 385 := by
  have b : Puncture.Bound 4 110 := by
    apply Puncture.forbid.mp
    rintro ⟨S,size,h⟩
    exact none _ (realized (Slice111.threeBound.mpr small) h size)
  exact ⟨b,Puncture.next b⟩

#print axioms excess
#print axioms realized
#print axioms plainFive
#print axioms support
#print axioms keep
#print axioms allSteps
#print axioms upper
end Weighted111
