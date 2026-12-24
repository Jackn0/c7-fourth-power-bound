module

public import Lift
public import Terminal

@[expose] public section


/- The only multi-full enumeration obligation here is coverage by the 26
   explicit banks. The numerical bound on each bank is proved by the kernel.
   A different axis order, translation or reflection may be used in each case. -/
namespace Seal111
open Finset Crossing111 Weighted111 Frames111 Lift111

def fits (A : Family) : Prop :=
  ∃ p ∈ Terminal111.rows, ∃ f : Word → Word, Function.Injective f ∧
    ∀ x ∈ places A, p.live (Terminal111.index (f x))

structure Inventory : Prop where
  noSmallTile : ¬ ThreePairs.tiling (Slice111.conflict (d:=2)) 10 4
  zero : forbidPattern 0
  single : forbidPattern 1
  pair : forbidPattern 2
  multiCover : ∀ A : Family, FamilyOK A → 3 ≤ (fullAxes A).card → fits A

theorem placed {A : Family} (p : fits A) : (places A).card ≤ 109 := by
  obtain ⟨row,hr,f,hf,fit⟩ := p
  have g : ∀ y ∈ (places A).image f, row.live (Terminal111.index y) := by
    intro y hy
    obtain ⟨x,hx,rfl⟩ := mem_image.mp hy
    exact fit x hx
  have b := Terminal111.wordBound row hr _ g
  rwa [card_image_of_injective (places A) hf] at b

theorem cover (p : Inventory) {A : Family} (a : FamilyOK A) : fits A := by
  obtain ⟨T,ht⟩ := select a
  have z : (fullAxes A).card ≠ 0 := fun e => p.zero A _ T e ht
  have o : (fullAxes A).card ≠ 1 := fun e => p.single A _ T e ht
  have b : (fullAxes A).card ≠ 2 := fun e => p.pair A _ T e ht
  exact p.multiCover A a (by omega)

theorem chartBound (p : Inventory) {A : Family} (a : FamilyOK A) :
    (places A).card ≤ 109 := placed (cover p a)

theorem tests (p : Inventory) : Lift111.Tests := by
  refine ⟨p.noSmallTile,p.zero,p.single,p.pair,?_⟩
  intro A a many need
  have b := placed (p.multiCover A a many)
  omega

theorem bound (p : Inventory) : Puncture.Bound 4 110 ∧ Puncture.Bound 5 385 :=
  Lift111.bound (tests p)

theorem asWords (p : Inventory) :
    ∀ S : Finset (Fin 4 → Fin 7),
      (∀ x ∈ S, ∀ y ∈ S, x ≠ y → ∃ i : Fin 4,
        ¬ (x i = y i ∨ ((x i).val+1)%7 = (y i).val ∨ ((y i).val+1)%7 = (x i).val)) →
      S.card ≤ 110 := (bound p).1

#print axioms placed
#print axioms cover
#print axioms chartBound
#print axioms tests
#print axioms bound
#print axioms asWords
end Seal111
