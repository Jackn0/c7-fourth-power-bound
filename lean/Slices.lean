module

public import FromRoundTwo
public import ThreePairs

@[expose] public section


/- Specialize ThreePairs to actual heptagon words and both numerical regimes. -/
namespace Slice111
open Finset Puncture
variable {d : ℕ}

def conflict (x y : W d) := ∀ k, near (x k) (y k)
def layer (S : Code (d+1)) (i : Z) := (S.filter fun x => x 0 = i).image Puncture.drop
def put (i : Z) (x : W d) : W (d+1) := Fin.cases i x
def pack (T : ThreePairs.Stack (W d)) : Code (d+1) :=
  univ.biUnion fun i => (T i).image (put i)

theorem symmetric (x y : W d) (h : conflict x y) : conflict y x := by
  intro i
  rcases h i with a|b|c
  · exact Or.inl a.symm
  · exact Or.inr (Or.inr b)
  · exact Or.inr (Or.inl c)

theorem reflexive (x : W d) : conflict x x := fun _ => Or.inl rfl

theorem nearSucc (x y : Z) :
    near x y ↔ x = y ∨ x + 1 = y ∨ y + 1 = x := by
  unfold near
  revert x y
  decide +kernel

theorem unfoldBands (S : Code (d+1)) (i : Z) :
    ThreePairs.band (layer S) i = (band S i).image Puncture.drop := by
  ext x
  simp only [ThreePairs.band, layer, band, mem_union, mem_image, mem_filter]
  constructor
  · rintro (⟨u,⟨p,q⟩,r⟩|⟨u,⟨p,q⟩,r⟩)
    · exact ⟨u,⟨p,Or.inl q⟩,r⟩
    · exact ⟨u,⟨p,Or.inr q⟩,r⟩
  · rintro ⟨u,⟨p,q|q⟩,r⟩
    · exact Or.inl ⟨u,⟨p,q⟩,r⟩
    · exact Or.inr ⟨u,⟨p,q⟩,r⟩

theorem layerLaw {S : Code (d+1)} (safe : Indep S) :
    ThreePairs.good conflict (layer S) := by
  intro i
  constructor
  · intro a ha b hb ne e
    have sub : layer S i ⊆ (band S i).image Puncture.drop := by
      rw [← unfoldBands]
      exact subset_union_left
    obtain ⟨k,hk⟩ := projected safe i a (sub ha) b (sub hb) ne
    exact hk (e k)
  · intro a ha b hb e
    obtain ⟨x,hx,rfl⟩ := mem_image.mp ha
    obtain ⟨y,hy,rfl⟩ := mem_image.mp hb
    obtain ⟨xS,xv⟩ := mem_filter.mp hx
    obtain ⟨yS,yv⟩ := mem_filter.mp hy
    have n : ∀ j : Z, j ≠ j+1 := by decide +kernel
    have ne : x ≠ y := fun eq => n i (xv.symm.trans ((congrFun eq 0).trans yv))
    obtain ⟨k,hk⟩ := apart safe i (mem_filter.mpr ⟨xS,Or.inl xv⟩)
      (mem_filter.mpr ⟨yS,Or.inr yv⟩) ne
    exact hk (e k)

theorem countLayer {S : Code (d+1)} (safe : Indep S) :
    ThreePairs.size (layer S) = S.card := by
  have h := ThreePairs.flatten reflexive (layerLaw safe)
  have eq (i : Z) : (ThreePairs.band (layer S) i).card = (band S i).card := by
    rw [unfoldBands, card_image_iff.mpr (injective safe i)]
  simp_rw [eq] at h
  rw [twice] at h
  omega

theorem packLaw {T : ThreePairs.Stack (W d)} (h : ThreePairs.good conflict T) :
    Indep (pack T) := by
  intro x hx y hy ne
  obtain ⟨i,_,hi⟩ := mem_biUnion.mp hx
  obtain ⟨j,_,hj⟩ := mem_biUnion.mp hy
  obtain ⟨a,ha,rfl⟩ := mem_image.mp hi
  obtain ⟨b,hb,rfl⟩ := mem_image.mp hj
  by_contra! nearAll
  have c : conflict a b := fun k => nearAll k.succ
  have start : near i j := nearAll 0
  rcases (nearSucc _ _).mp start with e|e|e
  · subst j
    exact (h i).1 a ha b hb (fun t => ne (congrArg (put i) t)) c
  · subst j
    exact (h i).2 a ha b hb c
  · subst i
    exact (h j).2 b hb a ha (symmetric _ _ c)

theorem unpack (T : ThreePairs.Stack (W d)) : layer (pack T) = T := by
  funext i
  ext x
  constructor
  · intro h
    obtain ⟨y,hy,rfl⟩ := mem_image.mp h
    obtain ⟨hy,e⟩ := mem_filter.mp hy
    obtain ⟨j,_,hj⟩ := mem_biUnion.mp hy
    obtain ⟨a,ha,rfl⟩ := mem_image.mp hj
    change j = i at e
    subst j
    exact ha
  · intro h
    exact mem_image.mpr ⟨put i x, mem_filter.mpr
      ⟨mem_biUnion.mpr ⟨i, mem_univ _,mem_image.mpr ⟨x,h,rfl⟩⟩,rfl⟩,rfl⟩

theorem reduce {m r : ℕ} (density : 7*m ≤ 2*(3*m+r)+2)
    (cap : ∀ S : Code (d+1), Indep S → S.card = 3*m+r → ∀ i, (band S i).card ≤ m) :
    (∃ S : Code (d+1), S.card = 3*m+r ∧ Indep S) ↔
      ThreePairs.tiling (conflict (d:=d)) m r := by
  constructor
  · rintro ⟨S,sz,safe⟩
    refine ThreePairs.necessary reflexive symmetric (layer S) (layerLaw safe)
      ((countLayer safe).trans sz) ?_ density
    intro i
    rw [unfoldBands, card_image_iff.mpr (injective safe i)]
    exact cap _ safe sz i
  · intro h
    obtain ⟨T,ht,ct,_⟩ := ThreePairs.build symmetric h
    have law := packLaw ht
    refine ⟨_,?_,law⟩
    rw [← countLayer law, unpack,ct]

theorem twoBound : Bound 2 10 := by
  have b : Bound 0 1 := by
    intro S _
    have h := card_le_univ S
    simpa [W] using h
  exact Puncture.next (Puncture.next b)

theorem threeBound :
    Bound 3 33 ↔ ¬ThreePairs.tiling (conflict (d:=2)) 10 4 := by
  have cap : ∀ S : Code 3, Indep S → S.card = 34 → ∀ i, (band S i).card ≤ 10 := by
    intro S h _ i
    have hz := twoBound _ (projected h i)
    rwa [card_image_iff.mpr (injective h i)] at hz
  exact Puncture.forbid.symm.trans (not_congr (reduce (m:=10) (r:=4) (by decide) cap))

theorem fourBound
    (cap : ∀ S : Code 4, Indep S → S.card = 111 → ∀ i, (band S i).card ≤ 32) :
    Bound 4 110 ↔ ¬ThreePairs.tiling (conflict (d:=3)) 32 15 :=
  Puncture.forbid.symm.trans (not_congr (reduce (m:=32) (r:=15) (by decide) cap))

theorem anyDirection {n : ℕ} (bound : Bound d n)
    (S : Code (d+1)) (h : Indep S) (a : Fin (d+1)) (t : Z) :
    (S.filter fun x => x a = t ∨ x a = t+1).card ≤ n := by
  let e : Fin (d+1) ≃ Fin (d+1) := Equiv.swap 0 a
  let f : W (d+1) → W (d+1) := fun x j => x (e j)
  have inj : Function.Injective f := by
    intro x y eq
    funext i
    simpa only [f, Equiv.apply_symm_apply] using congrFun eq (e.symm i)
  have safe : Indep (S.image f) := by
    intro x hx y hy ne
    obtain ⟨u,hu,rfl⟩ := mem_image.mp hx
    obtain ⟨v,hv,rfl⟩ := mem_image.mp hy
    obtain ⟨i,b⟩ := h u hu v hv (fun c => ne (congrArg f c))
    exact ⟨e.symm i,by simpa only [f,Equiv.apply_symm_apply] using b⟩
  let small := S.filter fun x => x a = t ∨ x a = t+1
  have sb : small.image f ⊆ band (S.image f) t := by
    intro x hx
    obtain ⟨u,hu,rfl⟩ := mem_image.mp hx
    have c := mem_filter.mp hu
    have ha : e 0 = a := Equiv.swap_apply_left _ _
    exact mem_filter.mpr ⟨mem_image_of_mem _ c.1,by simpa only [f,ha] using c.2⟩
  have k := bound _ (projected safe t)
  rw [card_image_iff.mpr (injective safe t)] at k
  have eq := (card_le_card sb).trans k
  rwa [card_image_of_injective _ inj] at eq

#print axioms symmetric
#print axioms reflexive
#print axioms nearSucc
#print axioms unfoldBands
#print axioms layerLaw
#print axioms countLayer
#print axioms packLaw
#print axioms unpack
#print axioms reduce
#print axioms twoBound
#print axioms threeBound
#print axioms fourBound
#print axioms anyDirection
end Slice111
