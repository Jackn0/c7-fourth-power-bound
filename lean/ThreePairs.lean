module

public import Mathlib

@[expose] public section


/- A C7 product with any finite graph. E is its reflexive conflict relation.
   The two outer projections may be split greedily. The exact test is a
   cover of the middle projection by the two remaining permissible regions. -/
namespace ThreePairs
open Finset
open scoped Classical
abbrev Z := Fin 7
variable {V : Type*} [DecidableEq V]
abbrev Stack (V : Type*) := Z → Finset V

def disc (E : V → V → Prop) (X : Finset V) :=
  ∀ a ∈ X, ∀ b ∈ X, a ≠ b → ¬ E a b

def clear (E : V → V → Prop) (X Y : Finset V) :=
  ∀ a ∈ X, ∀ b ∈ Y, ¬ E a b

def good (E : V → V → Prop) (T : Stack V) :=
  ∀ i, disc E (T i) ∧ clear E (T i) (T (i+1))

def size (T : Stack V) := ∑ i, (T i).card
def band (T : Stack V) (i : Z) := T i ∪ T (i+1)

def moved (E : V → V → Prop) (F : Finset V) (p : V) :=
  ∃ x ∈ F, E x p
def admits (E : V → V → Prop) (F L : Finset V) (q : V) :=
  ∀ p ∈ L, moved E F p → ¬E p q

def tile (E : V → V → Prop) (m r : ℕ) (F L H R : Finset V) :=
  disc E F ∧ disc E L ∧ disc E H ∧ disc E R ∧ F.card = r ∧
  L.card = m ∧ H.card = m ∧ R.card = m ∧
  ∀ q ∈ H, admits E F L q ∨ admits E F R q

def tiling (E : V → V → Prop) (m r : ℕ) :=
  ∃ F L H R, tile E m r F L H R

variable {E : V → V → Prop} {m r : ℕ}
theorem translate (f : Z → ℕ) (k : Z) : (∑ j, f (j+k)) = ∑ j, f j :=
  Fintype.sum_equiv (Equiv.addRight k) _ _ (fun _ => rfl)

theorem disjointThree {w : Z → ℕ} (cap : ∀ j, w j ≤ m)
    (dense : 7*m ≤ (∑ j, w j) + 2) :
    ∃ j, w (j+1) = m ∧ w (j+3) = m ∧ w (j+5) = m := by
  by_contra h
  have bad (j : Z) : w (j+1)+w (j+3)+w (j+5)+1 ≤ 3*m := by
    have a := cap (j+1)
    have b := cap (j+3)
    have c := cap (j+5)
    have e : ¬(w (j+1) = m ∧ w (j+3) = m ∧ w (j+5) = m) := fun z => h ⟨j,z⟩
    omega
  have g : (∑ j, (w (j+1)+w (j+3)+w (j+5)+1)) ≤ ∑ _ : Z, 3*m :=
    sum_le_sum fun i _ => bad i
  simp only [sum_add_distrib, translate, sum_const, card_univ,
    Fintype.card_fin, smul_eq_mul] at g
  omega

theorem unionClean (sy : ∀ a b, E a b → E b a) {X Y : Finset V}
    (a : disc E X) (b : disc E Y) (c : clear E X Y) : disc E (X ∪ Y) := by
  intro x hx y hy ne
  rcases mem_union.mp hx with u|u <;> rcases mem_union.mp hy with v|v
  · exact a x u y v ne
  · exact c x u y v
  · exact fun e => c y v x u (sy x y e)
  · exact b x u y v ne

theorem bandCount (self : ∀ a, E a a) {T : Stack V} (valid : good E T) (i : Z) :
    (band T i).card = (T i).card + (T (i+1)).card := by
  apply card_union_of_disjoint
  exact disjoint_left.mpr fun a ha hb => (valid i).2 a ha a hb (self a)

theorem flatten (self : ∀ a, E a a) {T : Stack V} (valid : good E T) :
    (∑ i, (band T i).card) = 2 * size T := by
  simp only [bandCount self valid, sum_add_distrib]
  have h := translate (fun i => (T i).card) 1
  unfold size
  omega

theorem totalSplit (self : ∀ a, E a a) {T : Stack V} (valid : good E T) :
    size T = (T 0).card + (band T 1).card + (band T 3).card + (band T 5).card := by
  rw [bandCount self valid, bandCount self valid, bandCount self valid]
  rw [show size T = ∑ i : Fin 7, (T i).card from rfl]
  simp only [Fin.sum_univ_succ, Finset.univ_eq_empty, Finset.sum_empty]
  change (T 0).card + ((T 1).card + ((T 2).card + ((T 3).card + ((T 4).card +
    ((T 5).card + ((T 6).card + 0)))))) =
    (T 0).card + ((T 1).card + (T 2).card) + ((T 3).card + (T 4).card) +
      ((T 5).card + (T 6).card)
  omega

theorem extract (self : ∀ a, E a a) (sy : ∀ a b, E a b → E b a)
    (T : Stack V) (valid : good E T) (n : size T = 3*m+r)
    (s : (band T 1).card = m) (t : (band T 3).card = m) (u : (band T 5).card = m) :
    tile E m r (T 0) (band T 1) (band T 3) (band T 5) := by
  have ok (i : Z) : disc E (band T i) :=
    unionClean sy (valid i).1 (valid (i+1)).1 (valid i).2
  have b := totalSplit self valid
  refine ⟨(valid 0).1,ok _,ok _,ok _,by omega,s,t,u,?_⟩
  intro q hq
  rcases mem_union.mp hq with h|h
  · left
    intro p hp e
    rcases mem_union.mp hp with l|l
    · obtain ⟨x,hx,he⟩ := e
      exact ((valid 0).2 x hx p l he).elim
    · exact (valid 2).2 p l q h
  · right
    intro p hp e
    rcases mem_union.mp hp with l|l
    · exact fun g => (valid 4).2 q h p l (sy p q g)
    · obtain ⟨x,hx,he⟩ := e
      exact ((valid 6).2 p l x hx (sy x p he)).elim

theorem necessary (self : ∀ a, E a a) (sy : ∀ a b, E a b → E b a)
    (T : Stack V) (valid : good E T) (n : size T = 3*m+r)
    (cap : ∀ i, (band T i).card ≤ m) (dense : 7*m ≤ 2*(3*m+r)+2) :
    tiling E m r := by
  let w : Z → ℕ := fun j => (band T j).card
  have sum : (∑ i, w i) = 2*(3*m+r) := (flatten self valid).trans (by rw [n])
  obtain ⟨k,a,b,c⟩ := disjointThree (w:=w) cap (by rwa [sum])
  let U : Stack V := fun i => T (k+i)
  have shift : ∀ i, band U i = band T (k+i) := by
    intro i
    simp only [band,U,add_assoc]
  have ok : good E U := by
    intro i
    simpa only [U,add_assoc] using valid (k+i)
  have nn : size U = 3*m+r := by
    have e := translate (fun i => (T i).card) k
    have f : size U = size T := by
      unfold size U
      simpa only [add_comm k] using e
    exact f.trans n
  exact ⟨_,_,_,_,extract self sy U ok nn (by rw [shift]; exact a)
    (by rw [shift]; exact b) (by rw [shift]; exact c)⟩

omit [DecidableEq V] in
theorem subdisc {A B : Finset V} (safe : disc E A) (h : B ⊆ A) : disc E B :=
  fun x hx y hy => safe x (h hx) y (h hy)

theorem sep {A B : Finset V} (safe : disc E A) (h : B ⊆ A) :
    clear E B (A \ B) := by
  intro x hx y hy
  exact safe x (h hx) y (mem_sdiff.mp hy).1 (fun e => (mem_sdiff.mp hy).2 (e ▸ hx))

omit [DecidableEq V] in
theorem turn (sy : ∀ a b, E a b → E b a) {A B : Finset V}
    (h : clear E A B) : clear E B A :=
  fun y hy x hx e => h x hx y hy (sy _ _ e)

theorem build (sy : ∀ a b, E a b → E b a) (ok : tiling E m r) :
    ∃ T : Stack V, good E T ∧ size T = 3*m+r ∧
      (band T 1).card = m ∧ (band T 3).card = m ∧ (band T 5).card = m := by
  obtain ⟨F,L,H,R,hF,hL,hH,hR,nF,nL,nH,nR,cover⟩ := ok
  let X := L.filter (moved E F)
  let Y := R.filter (moved E F)
  let ZL := H.filter (admits E F L)
  have hx : X ⊆ L := filter_subset _ _
  have hy : Y ⊆ R := filter_subset _ _
  have hz : ZL ⊆ H := filter_subset _ _
  have hs : L \ X ⊆ L := sdiff_subset
  have ht : H \ ZL ⊆ H := sdiff_subset
  have hu : R \ Y ⊆ R := sdiff_subset
  let T : Stack V := ![F,L \ X,X,ZL,H \ ZL,Y,R \ Y]
  have safe : good E T := by
    intro i
    fin_cases i
    · refine ⟨hF,?_⟩
      change clear E F (L \ X)
      intro x vx p vp e
      exact (mem_sdiff.mp vp).2 (mem_filter.mpr ⟨(mem_sdiff.mp vp).1,x,vx,e⟩)
    · exact ⟨subdisc hL hs,turn sy (sep hL hx)⟩
    · refine ⟨subdisc hL hx,?_⟩
      change clear E X ZL
      intro x vx p vp
      exact (mem_filter.mp vp).2 x (hx vx) (mem_filter.mp vx).2
    · exact ⟨subdisc hH hz,sep hH hz⟩
    · refine ⟨subdisc hH ht,?_⟩
      change clear E (H \ ZL) Y
      intro x vx p vp e
      obtain ⟨xm,xn⟩ := mem_sdiff.mp vx
      have a := (cover x xm).resolve_left (fun g => xn (mem_filter.mpr ⟨xm,g⟩))
      exact a p (hy vp) (mem_filter.mp vp).2 (sy _ _ e)
    · exact ⟨subdisc hR hy,sep hR hy⟩
    · refine ⟨subdisc hR hu,?_⟩
      change clear E (R \ Y) F
      intro p vp x vx e
      exact (mem_sdiff.mp vp).2 (mem_filter.mpr ⟨(mem_sdiff.mp vp).1,x,vx,sy _ _ e⟩)
  refine ⟨T,safe,?_,?_,?_,?_⟩
  · unfold size
    simp only [Fin.sum_univ_succ, Finset.univ_eq_empty, Finset.sum_empty]
    change F.card+((L \ X).card+(X.card+(ZL.card+((H \ ZL).card+
      (Y.card+((R \ Y).card+0))))))=3*m+r
    have a := card_sdiff_add_card_eq_card hx
    have b := card_sdiff_add_card_eq_card hz
    have c := card_sdiff_add_card_eq_card hy
    omega
  · change ((L \ X) ∪ X).card = m
    rw [sdiff_union_of_subset hx, nL]
  · change (ZL ∪ (H \ ZL)).card = m
    rw [union_comm, sdiff_union_of_subset hz, nH]
  · change (Y ∪ (R \ Y)).card = m
    rw [union_comm, sdiff_union_of_subset hy, nR]

theorem criterion (self : ∀ a, E a a) (sy : ∀ a b, E a b → E b a)
    (cap : ∀ T : Stack V, good E T → size T = 3*m+r → ∀ i, (band T i).card ≤ m)
    (dense : 7*m ≤ 2*(3*m+r)+2) :
    (∃ T : Stack V, good E T ∧ size T = 3*m+r) ↔ tiling E m r :=
  ⟨fun ⟨t,h,n⟩ => necessary self sy t h n (cap t h n) dense,
   fun s => by obtain ⟨t,h,n,_⟩ := build sy s; exact ⟨t,h,n⟩⟩

#print axioms translate
#print axioms disjointThree
#print axioms unionClean
#print axioms bandCount
#print axioms flatten
#print axioms totalSplit
#print axioms extract
#print axioms necessary
#print axioms subdisc
#print axioms sep
#print axioms turn
#print axioms build
#print axioms criterion
end ThreePairs
