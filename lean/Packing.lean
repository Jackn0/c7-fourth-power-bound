module

public import Mathlib

@[expose] public section


/- Invariants behind the endpoint graph and the independent-set search.
   They intentionally state the required soundness properties of any table. -/
namespace Packing111
open Finset
variable {L V : Type*}

/-- All paths of implications following a true starting literal remain true. -/
theorem closes (E : L → L → Prop) (chosen : L → Prop)
    (sound : ∀ i j, E i j → chosen i → chosen j)
    {u v : L} (p : Relation.ReflTransGen E u v) (h : chosen u) : chosen v := by
  induction p with
  | refl => exact h
  | tail _ e ih => exact sound _ _ e ih

theorem forbidTogether (E : L → L → Prop) (chosen : L → Prop)
    (sound : ∀ i j, E i j → chosen i → chosen j)
    (rev : L → L) (ex : ∀ i, chosen i → ¬ chosen (rev i))
    {a b c : L} (u : Relation.ReflTransGen E a c)
    (v : Relation.ReflTransGen E b (rev c)) (ha : chosen a) (hb : chosen b) : False :=
  ex c (closes E chosen sound u ha) (closes E chosen sound v hb)

variable [DecidableEq V]
def legal (E : V → V → Prop) (S : Finset V) : Prop :=
  ∀ a ∈ S, ∀ b ∈ S, a ≠ b → ¬ E a b

def clique (E : V → V → Prop) (T : Finset V) : Prop :=
  ∀ a ∈ T, ∀ b ∈ T, a ≠ b → E a b

theorem one {E : V → V → Prop} {S T : Finset V} (hs : legal E S)
    (ht : clique E T) : (S ∩ T).card ≤ 1 := by
  apply card_le_one.mpr
  intro a ha b hb
  obtain ⟨a₀,a₁⟩ := mem_inter.mp ha
  obtain ⟨b₀,b₁⟩ := mem_inter.mp hb
  by_contra ne
  exact hs a a₀ b b₀ ne (ht a a₁ b b₁ ne)

/-- Each clique removed from the demand region can account for at most one
    actual point. The list need not be disjoint or chosen canonically. -/
theorem boundList {E : V → V → Prop} {S : Finset V} (hs : legal E S)
    (T : Finset V) (L : List (Finset V)) (hc : ∀ x ∈ L, clique E x) :
    (S ∩ T).card ≤ L.length + (S ∩ (L.foldl (· \ ·) T)).card := by
  induction L generalizing T with
  | nil => simp
  | cons c l ih =>
    have h1 := one hs (hc c (by simp))
    have h2 := ih (T \ c) (fun x hx => hc x (by simp [hx]))
    have sub : S ∩ T ⊆ (S ∩ c) ∪ (S ∩ (T \ c)) := by
      intro a ha
      simp only [mem_inter, mem_sdiff, mem_union] at *
      tauto
    have k := (card_le_card sub).trans (card_union_le _ _)
    simp only [List.length_cons, List.foldl_cons]
    omega

theorem mustHit {E : V → V → Prop} {S T : Finset V} (hs : legal E S)
    (L : List (Finset V)) (hc : ∀ x ∈ L, clique E x) (q : ℕ)
    (few : L.length < q) (demand : q ≤ (S ∩ T).card) :
    ∃ v ∈ L.foldl (· \ ·) T, v ∈ S := by
  have h := boundList hs T L hc
  have m : 0 < (S ∩ L.foldl (· \ ·) T).card := by omega
  obtain ⟨v,hv⟩ := card_pos.mp m
  exact ⟨v,(mem_inter.mp hv).2,(mem_inter.mp hv).1⟩

/-- The branch taking a hit can delete all its conflicts and the vertex itself. -/
theorem takeHit {E : V → V → Prop} {S T : Finset V} (hs : legal E S)
    (sub : S ⊆ T) (D : V → Finset V) (hd : ∀ v w, w ∈ D v → v = w ∨ E v w)
    {v : V} (hv : v ∈ S) :
    S.erase v ⊆ T \ D v ∧ (S.erase v).card + 1 = S.card := by
  constructor
  · intro w hw
    obtain ⟨ne,mem⟩ := mem_erase.mp hw
    refine mem_sdiff.mpr ⟨sub mem,?_⟩
    intro he
    exact (hd v w he).elim (Ne.symm ne) (hs v hv w mem (Ne.symm ne))
  · exact card_erase_add_one hv

theorem capTwoEnds (n₀ n₁ n₂ n₆ f₂ f₆ x₂ x₆ U₁ U₆ : ℕ)
    (b : n₁+n₂ ≤ U₁) (c : n₆+n₀ ≤ U₆)
    (p : n₂ = f₂+x₂) (q : n₆ = f₆+x₆) :
    x₂+x₆ + f₂+f₆ + (n₀+n₁) ≤ U₁+U₆ := by omega

theorem needOne (x₀ x₁ x₂ x₃ x₄ U V k : ℕ)
    (p : x₁+x₂ ≤ U) (q : x₃+x₄ ≤ V) (m : x₀+x₁+x₂+x₃+x₄ = k) :
    k-U-V ≤ x₀ := by omega

theorem failClosed {f g : Fin 7 → ℕ}
    (m : ∑ i, f i = 222) (h : ∀ i, f i ≤ g i) (low : ∑ i, g i < 222) : False := by
  have z : (∑ i, f i) ≤ ∑ i, g i := sum_le_sum fun i _ => h i
  omega

#print axioms closes
#print axioms forbidTogether
#print axioms one
#print axioms boundList
#print axioms mustHit
#print axioms takeHit
#print axioms capTwoEnds
#print axioms needOne
#print axioms failClosed
end Packing111
