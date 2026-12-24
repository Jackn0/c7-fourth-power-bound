module

public import Weighted
public import RankCuts

@[expose] public section


/- Certification layer for the projection-only test.  The absence of a
   specified family is a hypothesis. No code generation or external decision
   procedure is trusted by these statements. -/
namespace Frames111
open Finset Crossing111 Weighted111
open scoped Classical

abbrev Slots := Axis → Finset Z

/-- In a direction in F we keep just one designated 33.
    Otherwise keep five designated 32s. There are no common-layer tests. -/
structure Selected (A : Family) (F : Finset Axis) (T : Slots) : Prop where
  count : ∀ i, (T i).card = if i ∈ F then 1 else 5
  valid : ∀ i, ∀ s ∈ T i, proper i (A i s) ∧
    (A i s).card = if i ∈ F then 33 else 32
  eqn : ∀ i j, i ≠ j → ∀ s ∈ T i, ∀ t ∈ T j,
    view (A i s) j t = view (A j t) i s

noncomputable def fullAxes (A : Family) := univ.filter (uses33 A)

theorem fiveSubset {A : Family} (h : FamilyOK A) {i : Axis} (n : i ∉ fullAxes A) :
    ∃ P : Finset Z, P.card = 5 ∧ ∀ s ∈ P, (A i s).card = 32 := by
  have sm : ¬uses33 A i := fun b => n (mem_filter.mpr ⟨mem_univ _,b⟩)
  obtain ⟨P,_,ps,ct⟩ := exists_subsuperset_card_eq (empty_subset _) (by simp) (plainFive h sm)
  exact ⟨P,ct,fun _ s => (mem_filter.mp (ps s)).2⟩

theorem select {A : Family} (h : FamilyOK A) :
    ∃ T : Slots, Selected A (fullAxes A) T := by
  have one : ∀ i, ∃ P : Finset Z,
      P.card = (if i ∈ fullAxes A then 1 else 5) ∧
      ∀ s ∈ P, (A i s).card = (if i ∈ fullAxes A then 33 else 32) := by
    intro i
    by_cases f : i ∈ fullAxes A
    · obtain ⟨s,ss⟩ := (mem_filter.mp f).2
      exact ⟨{s},by simp [f],by simp [f,ss]⟩
    · simpa only [ite_eq_right f] using fiveSubset h f
  choose T ht using one
  have live : ∀ i, ∀ s ∈ T i, inPlay (A i s) := by
    intro i s hs
    unfold inPlay
    rw [(ht i).2 s hs]
    split <;> decide
  refine ⟨T,fun i => (ht i).1,?_,?_⟩
  · intro i s hs
    exact ⟨h.charts i s (live i s hs),(ht i).2 s hs⟩
  · intro i j d s hs t ht'
    exact h.matchAt i j d s t (live i s hs) (live j t ht')

/-- On a direction with one chosen 33 the remaining six positions
    supply at least 3 further units of excess. -/
theorem spare {A : Family} (h : FamilyOK A) (i : Axis) (s : Z)
    (hs : (A i s).card = 33) : 3 ≤ ∑ t ∈ univ.erase s, pts (A i t) := by
  have hw := h.weight i
  have e := add_sum_erase (univ : Finset Z) (fun t => pts (A i t)) (mem_univ s)
  have p : pts (A i s) = 2 := by simp [pts,hs]
  omega

theorem supportedSpare {A : Family} (h : FamilyOK A) {i j : Axis} (ne : i ≠ j)
    {Q : Pool} (q : retains A j Q) {s : Z} (hs : inPlay (A i s))
    {t : Z} (ht : (A j t).card = 33) :
    3 ≤ ∑ u ∈ univ.erase t, best Q i j s u (A i s) := by
  exact (spare h j t ht).trans (sum_le_sum fun u _ => support h ne q hs u)

/-- If every extra full projection vanished from the two unanchored
    directions, the actual input would be covered by the exactly-two test. -/
theorem otherFull {A : Family} {i j : Axis} (n : 3 ≤ (fullAxes A).card) :
    ∃ k, k ≠ i ∧ k ≠ j ∧ uses33 A k := by
  by_contra! a
  have sub : fullAxes A ⊆ {i,j} := by
    intro k hk
    by_cases bi : k = i
    · simp [bi]
    by_cases bj : k = j
    · simp [bj]
    exact (a k bi bj (mem_filter.mp hk).2).elim
  have b := n.trans (card_le_card sub)
  have c : (3:ℕ) ≤ 2 := b.trans (card_insert_le i {j} |>.trans (by simp))
  omega

def forbidPattern (k : ℕ) :=
  ∀ (A : Family) (F : Finset Axis) (T : Slots), F.card = k → Selected A F T → False

structure Tests : Prop where
  noSmallTile : ¬ ThreePairs.tiling (Slice111.conflict (d:=2)) 10 4
  zero : forbidPattern 0
  single : forbidPattern 1
  pair : forbidPattern 2
  many : ∀ (A : Family), FamilyOK A → 3 ≤ (fullAxes A).card → False

theorem combine (p : Tests) (A : Family) (h : FamilyOK A) : False := by
  obtain ⟨T,ht⟩ := select h
  have z : (fullAxes A).card ≠ 0 := fun e => p.zero A _ T e ht
  have o : (fullAxes A).card ≠ 1 := fun e => p.single A _ T e ht
  have b : (fullAxes A).card ≠ 2 := fun e => p.pair A _ T e ht
  exact p.many A h (by omega)

theorem bound (p : Tests) : Puncture.Bound 4 110 ∧ Puncture.Bound 5 385 :=
  upper p.noSmallTile (combine p)

theorem asWords (p : Tests) :
    ∀ S : Finset (Fin 4 → Fin 7),
      (∀ x ∈ S, ∀ y ∈ S, x ≠ y → ∃ i : Fin 4,
        ¬ (x i = y i ∨ ((x i).val+1)%7 = (y i).val ∨ ((y i).val+1)%7 = (x i).val)) →
      S.card ≤ 110 := (bound p).1

#print axioms fiveSubset
#print axioms select
#print axioms spare
#print axioms supportedSpare
#print axioms otherFull
#print axioms combine
#print axioms bound
#print axioms asWords
end Frames111
