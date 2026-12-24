module

public import Mathlib

@[expose] public section


/- The four positions remain in their original order. Deleting a coordinate is
   represented by replacing it by zero, so masks from different views have the
   same ambient type. No enumerator output is used as an axiom. -/
namespace Crossing111
open Finset
abbrev Z := Fin 7
abbrev Axis := Fin 4
abbrev Word := Axis → Z
abbrev Code := Finset Word

def near (x y : Z) : Prop :=
  x = y ∨ (x.val + 1) % 7 = y.val ∨ (y.val + 1) % 7 = x.val

def ok (S : Code) : Prop :=
  ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ∃ i : Axis, ¬ near (x i) (y i)

def win (S : Code) (i : Axis) (t : Z) :=
  S.filter fun x => x i = t ∨ x i = t+1

def blank (i : Axis) (x : Word) : Word := fun k => if k=i then 0 else x k

def view (S : Code) (i : Axis) (t : Z) := (win S i t).image (blank i)

def high (S : Code) (i : Axis) := univ.filter (fun t => (win S i t).card = 32)

theorem separate {S : Code} (hs : ok S) (i : Axis) (t : Z)
    {x y : Word} (hx : x ∈ win S i t) (hy : y ∈ win S i t) (hne : x ≠ y) :
    ∃ k, ¬near (blank i x k) (blank i y k) := by
  have a : ∀ u v w : Z, (u = w ∨ u = w+1) → (v = w ∨ v = w+1) →
      (u = v ∨ (u.val + 1) % 7 = v.val ∨ (v.val + 1) % 7 = u.val) := by
    decide +kernel
  obtain ⟨k,hk⟩ := hs x (mem_filter.mp hx).1 y (mem_filter.mp hy).1 hne
  have e : k ≠ i := by
    rintro rfl
    exact hk (a _ _ t (mem_filter.mp hx).2 (mem_filter.mp hy).2)
  exact ⟨k, by simpa [blank, e] using hk⟩

theorem readout {S : Code} (hs : ok S) (i : Axis) (t : Z) :
    (view S i t).card = (win S i t).card ∧ ok (view S i t) := by
  constructor
  · apply card_image_iff.mpr
    intro x hx y hy hxy
    by_contra h
    obtain ⟨k,hk⟩ := separate hs i t hx hy h
    exact hk (Or.inl (congrFun hxy k))
  · intro x hx y hy ne
    obtain ⟨a,ha,rfl⟩ := mem_image.mp hx
    obtain ⟨b,hb,rfl⟩ := mem_image.mp hy
    exact separate hs i t ha hb (fun h => ne (congrArg (blank i) h))

theorem erase_commutes (i j : Axis) (x : Word) :
    blank j (blank i x) = blank i (blank j x) := by
  funext k
  unfold blank
  split_ifs <;> rfl

theorem same_face (S : Code) {i j : Axis} (d : i ≠ j) (s t : Z) :
    view (view S i s) j t = view (view S j t) i s := by
  have aux : ∀ {a b : Axis}, a ≠ b → ∀ u v : Z,
      view (view S a u) b v ⊆ view (view S b v) a u := by
    intro a b e u v x hx
    obtain ⟨y,hy,rfl⟩ := mem_image.mp hx
    obtain ⟨h1,h2⟩ := mem_filter.mp hy
    obtain ⟨z,hz,rfl⟩ := mem_image.mp h1
    obtain ⟨h3,h4⟩ := mem_filter.mp hz
    refine mem_image.mpr ⟨blank b z,mem_filter.mpr ⟨?_,?_⟩,(erase_commutes a b z).symm⟩
    · exact mem_image.mpr ⟨z,mem_filter.mpr ⟨h3,by simpa [blank,e.symm] using h2⟩,rfl⟩
    · simpa [blank,e] using h4
  exact Subset.antisymm (aux d s t) (aux d.symm t s)

theorem mass (S : Code) (i : Axis) :
    ∑ t : Z, (win S i t).card = 2*S.card := by
  have h : ∀ a : Z, (∑ j : Z, if a=j ∨ a=j+1 then 1 else (0 : ℕ)) = 2 := by
    decide +kernel
  calc
    _ = ∑ j : Z, ∑ x ∈ S, if x i = j ∨ x i = j+1 then 1 else (0 : ℕ) := by
      simp [win]
    _ = ∑ _x ∈ S, (2:ℕ) := by
      rw [sum_comm]
      exact sum_congr rfl fun x _ => h (x i)
    _ = _ := by simp [mul_comm]

def cap (S : Code) (i : Axis) := ∀ t, (win S i t).card ≤ 32

theorem five {S : Code} (mass111 : S.card = 111) (i : Axis) (b : cap S i) :
    5 ≤ (high S i).card := by
  have sum := mass S i
  have h : (∑ t : Z, (win S i t).card) ≤
      ∑ t : Z, (31 + if (win S i t).card = 32 then 1 else 0) := by
    apply sum_le_sum
    intro t _
    have := b t
    split <;> omega
  rw [sum_add_distrib] at h
  simp only [sum_const, card_univ, Fintype.card_fin, smul_eq_mul, ← sum_filter,
    mul_one] at h
  unfold high
  omega

abbrev Pool := Z → Code → Prop
def cover (S : Code) (i : Axis) (P : Pool) :=
  ∀ s ∈ high S i, P s (view S i s)

def clip (i j : Axis) (P Q : Pool) : Pool := fun s X =>
  P s X ∧ ∃ T : Finset Z, 5 ≤ T.card ∧
    ∀ t ∈ T, ∃ Y, Q t Y ∧ view X j t = view Y i s

theorem preserve {S : Code} (size : S.card = 111)
    {i j : Axis} (d : i ≠ j) (b : cap S j) {P Q : Pool}
    (p : cover S i P) (q : cover S j Q) : cover S i (clip i j P Q) := by
  intro s hs
  refine ⟨p s hs, high S j, five size j b, ?_⟩
  intro t ht
  exact ⟨_,q t ht,same_face S d s t⟩

def prune (i j : Axis) : ℕ → Pool × Pool → Pool × Pool
  | 0, pq => pq
  | n+1, pq =>
    let r := prune i j n pq
    (clip i j r.1 r.2,clip j i r.2 r.1)

theorem survives {S : Code} (size : S.card = 111)
    {i j : Axis} (d : i ≠ j) (a : cap S i) (b : cap S j)
    {P Q : Pool} (p : cover S i P) (q : cover S j Q) (n : ℕ) :
    cover S i (prune i j n (P,Q)).1 ∧ cover S j (prune i j n (P,Q)).2 := by
  induction n with
  | zero => exact ⟨p,q⟩
  | succ n ih =>
    exact ⟨preserve size d b ih.1 ih.2, preserve size d.symm a ih.2 ih.1⟩

theorem insufficient {S : Code} (size : S.card = 111) {i : Axis} (a : cap S i)
    {P : Pool} (p : cover S i P) (left : Finset Z) (bound : left.card < 5)
    (replay : ∀ s X, P s X → s ∈ left) : False := by
  have h : high S i ⊆ left := fun s hs => replay s _ (p s hs)
  exact (not_le.mpr bound) (le_trans (five size i a) (card_le_card h))

#print axioms separate
#print axioms readout
#print axioms erase_commutes
#print axioms same_face
#print axioms mass
#print axioms five
#print axioms preserve
#print axioms survives
#print axioms insufficient
end Crossing111
