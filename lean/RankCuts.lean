module

public import Mathlib

@[expose] public section


/- The order can be arbitrary, and many different boards may have the same
   value. It is enough to check the per-chart threshold property on the input
   table. No C++ totals or hardware claims are asserted in this file. -/
namespace Rank111
open Finset
abbrev Ax := Fin 4
abbrev Z := Fin 7
abbrev Tip := Ax × Z
abbrev Marks := Ax → Finset Z
abbrev Order := Tip → Tip → ℕ

def occurs (M : Marks) (p : Tip) := p.2 ∈ M p.1
instance (M : Marks) (p : Tip) : Decidable (occurs M p) := by
  unfold occurs
  infer_instance

def edges (M : Marks) : Finset (Tip × Tip) :=
  univ.filter fun e => e.1.1 ≠ e.2.1 ∧ occurs M e.1 ∧ occurs M e.2

def ahead (R : Order) (p : Tip) (a : Ax) (h : ℕ) :=
  univ.filter fun t : Z => R p (a,t) < h

def stays (R : Order) (p : Tip) (h : ℕ) :=
  ∀ a, p.1 ≠ a → (ahead R p a h).card ≤ 2

def lower (M : Marks) (R : Order) (h : ℕ) :=
  ∀ p q : Tip, p.1 ≠ q.1 → occurs M p → occurs M q → h ≤ R p q

theorem few {M : Marks} {R : Order} {h : ℕ} (five : ∀ a, 5 ≤ (M a).card)
    (hmin : lower M R h) {p : Tip} (hp : occurs M p) : stays R p h := by
  intro a ha
  have s : ahead R p a h ⊆ univ \ M a := by
    intro t ht
    exact mem_sdiff.mpr ⟨mem_univ _, fun hm =>
      (Nat.not_le.mpr (mem_filter.mp ht).2) (hmin p (a,t) ha hp hm)⟩
  have b := card_le_card s
  rw [card_sdiff_of_subset (subset_univ _), card_univ, Fintype.card_fin] at b
  have := five a
  omega

theorem earliest {M : Marks} {R : Order} (five : ∀ a, 5 ≤ (M a).card)
    (bound : ∀ p, occurs M p → ¬ stays R p 3904) :
    ∃ p q : Tip, p.1 ≠ q.1 ∧ occurs M p ∧ occurs M q ∧
      R p q < 3904 ∧ lower M R (R p q) ∧
      ∀ w, occurs M w → stays R w (R p q) := by
  obtain ⟨i,hi⟩ := card_pos.mp (show 0 < (M 0).card from lt_of_lt_of_le (by decide) (five 0))
  obtain ⟨j,hj⟩ := card_pos.mp (show 0 < (M 1).card from lt_of_lt_of_le (by decide) (five 1))
  have ne : (edges M).Nonempty :=
    ⟨((0,i),(1,j)), mem_filter.mpr ⟨mem_univ _,show (0:Ax) ≠ 1 by decide,hi,hj⟩⟩
  obtain ⟨⟨p,q⟩,e,mini⟩ := exists_min_image (edges M) (fun v => R v.1 v.2) ne
  obtain ⟨d,hp,hq⟩ := (mem_filter.mp e).2
  have hm : lower M R (R p q) := by
    intro x y dxy hx hy
    exact mini (x,y) (mem_filter.mpr ⟨mem_univ _,dxy,hx,hy⟩)
  refine ⟨p,q,d,hp,hq,?_,hm,fun _ hw => few five hm hw⟩
  by_contra! he
  exact bound p hp (few five (R:=R) (h:=3904)
    (fun x y dxy hx hy => he.trans (hm x y dxy hx hy)) hp)

theorem knownLow {M : Marks} {R : Order} {h : ℕ} (hm : lower M R h)
    {p : Tip} (hp : occurs M p) {a : Ax} (ha : p.1 ≠ a) :
    Disjoint (ahead R p a h) (M a) := by
  rw [disjoint_left]
  intro t hs ht
  exact (not_le.mpr (mem_filter.mp hs).2) (hm p (a,t) ha hp ht)

theorem cutoff {R : Order} {p : Tip} {h : ℕ} (h0 : stays R p h)
    {a : Ax} (d : p.1 ≠ a) (T : Finset Z) (n : 3 ≤ T.card)
    (early : ∀ s ∈ T, R p (a,s) < h) : False := by
  have sub : T ⊆ ahead R p a h :=
    fun t ht => mem_filter.mpr ⟨mem_univ _,early t ht⟩
  have hc := (card_le_card sub).trans (h0 a d)
  omega

theorem choose3 (M : Finset Z) (n : 5 ≤ M.card) (T : Finset Z) (three : T.card = 3)
    (f : Z → ℕ) :
    ∃ t ∈ T, t ∈ M ∧ ∀ v ∈ T, f v < f t → v ∉ M := by
  have e : (T ∩ M).Nonempty := by
    have u := card_le_univ (T ∪ M)
    have k := card_union_add_card_inter T M
    rw [Fintype.card_fin] at u
    exact card_pos.mp (by omega)
  obtain ⟨u,hu,minimal⟩ := exists_min_image (T ∩ M) f e
  exact ⟨u, (mem_inter.mp hu).1, (mem_inter.mp hu).2,
    fun v hv lt hm => (not_le.mpr lt) (minimal v (mem_inter.mpr ⟨hv,hm⟩))⟩

/-- Slots proven low may be accumulated over several different source charts. -/
theorem unionLow (M : Finset Z) (n : 5 ≤ M.card) (X Y : Finset Z)
    (hx : Disjoint X M) (hy : Disjoint Y M) : (X ∪ Y).card ≤ 2 := by
  have d : Disjoint (X ∪ Y) M := disjoint_union_left.mpr ⟨hx,hy⟩
  have b := card_le_univ ((X ∪ Y) ∪ M)
  rw [card_union_of_disjoint d, Fintype.card_fin] at b
  omega

theorem stock (R : Order) (p : Tip) (j h : ℕ)
    (keep : stays R p h) (le : j ≤ h) : stays R p j := by
  intro a d
  apply le_trans _ (keep a d)
  apply card_le_card
  intro t ht
  exact mem_filter.mpr ⟨mem_univ _,lt_of_lt_of_le (mem_filter.mp ht).2 le⟩

#print axioms few
#print axioms earliest
#print axioms knownLow
#print axioms cutoff
#print axioms choose3
#print axioms unionLow
#print axioms stock
end Rank111
