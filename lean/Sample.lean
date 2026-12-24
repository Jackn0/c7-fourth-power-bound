module

public import Mathlib

@[expose] public section


/- A small independent check. Coordinates and digit strings start at zero.
   Triples and quadruples are base-seven integers, most significant digit
   first, omitting the chosen coordinate in a projection. -/
namespace Sample111

structure Chart where
  axis : ℕ
  slot : ℕ
  points : List ℕ

def entries : List Chart := [
  ⟨0, 0, [8, 18, 20, 23, 37, 52, 54, 77, 91, 106, 122, 124, 136, 138, 158, 160, 169, 183, 198, 228, 230, 242, 244, 252, 262, 264, 267, 282, 297, 299, 326, 328, 336]⟩,
  ⟨0, 4, [35, 21, 196, 280, 50, 134, 120, 260, 295, 16, 156, 240, 226, 324, 94, 80, 255, 339, 18, 158, 242, 228, 326, 96, 82, 257, 341, 13, 111, 188, 174, 272]⟩,
  ⟨0, 5, [35, 21, 196, 280, 50, 134, 120, 260, 295, 37, 23, 198, 282, 52, 136, 122, 262, 297, 18, 158, 242, 228, 326, 96, 82, 257, 341, 13, 111, 188, 174, 272]⟩,
  ⟨0, 6, [91, 77, 252, 336, 8, 106, 183, 169, 267, 37, 23, 198, 282, 52, 136, 122, 262, 297, 18, 158, 242, 228, 326, 96, 82, 257, 341, 20, 160, 244, 230, 328]⟩,
  ⟨1, 0, [8, 18, 20, 28, 42, 52, 54, 72, 86, 106, 123, 125, 137, 139, 158, 160, 176, 190, 212, 227, 229, 241, 243, 246, 258, 263, 266, 280, 297, 317, 327, 331, 341]⟩,
  ⟨1, 4, [7, 280, 245, 22, 120, 155, 260, 86, 51, 240, 226, 331, 296, 66, 206, 311, 46, 32, 137, 102, 172, 291, 277, 68, 208, 306, 48, 34, 139, 104, 174, 272]⟩,
  ⟨1, 5, [42, 7, 280, 22, 120, 190, 155, 246, 260, 86, 226, 331, 52, 66, 241, 206, 297, 311, 32, 137, 172, 277, 54, 68, 243, 208, 341, 306, 34, 139, 174, 272]⟩,
  ⟨1, 6, [42, 280, 266, 8, 106, 190, 246, 86, 72, 212, 226, 331, 317, 52, 241, 297, 18, 32, 137, 123, 158, 263, 277, 54, 243, 341, 20, 34, 139, 125, 160, 258]⟩,
  ⟨2, 0, [35, 273, 1, 15, 99, 113, 183, 253, 288, 79, 219, 324, 59, 94, 234, 304, 339, 25, 130, 151, 165, 270, 61, 96, 236, 334, 27, 132, 153, 167, 251, 265]⟩,
  ⟨2, 3, [7, 245, 22, 36, 120, 134, 155, 260, 51, 226, 240, 296, 66, 206, 311, 32, 46, 102, 172, 186, 277, 291, 68, 208, 306, 34, 48, 104, 174, 188, 272, 286]⟩,
  ⟨2, 4, [7, 245, 280, 22, 120, 155, 260, 51, 86, 226, 240, 296, 331, 66, 206, 311, 32, 46, 102, 137, 172, 277, 291, 68, 208, 306, 34, 48, 104, 139, 174, 272]⟩,
  ⟨2, 5, [7, 42, 245, 280, 22, 120, 155, 190, 260, 51, 86, 226, 296, 331, 66, 206, 241, 311, 32, 102, 137, 172, 277, 68, 208, 243, 306, 341, 34, 104, 139, 174, 272]⟩,
  ⟨3, 1, [77, 252, 287, 322, 1, 15, 99, 113, 183, 218, 198, 282, 24, 38, 52, 122, 136, 262, 297, 158, 228, 242, 26, 54, 89, 124, 264, 299, 334, 160, 195, 230]⟩,
  ⟨3, 3, [56, 91, 126, 301, 336, 22, 148, 162, 232, 267, 2, 86, 247, 331, 66, 101, 171, 185, 311, 32, 46, 207, 277, 291, 68, 103, 138, 173, 313, 34, 209, 244, 279]⟩,
  ⟨3, 4, [56, 91, 126, 22, 148, 162, 232, 267, 330, 2, 86, 247, 66, 101, 171, 185, 32, 46, 207, 277, 291, 305, 68, 103, 138, 173, 34, 209, 244, 279, 307, 342]⟩,
  ⟨3, 5, [56, 91, 126, 22, 148, 162, 232, 246, 260, 330, 2, 86, 66, 101, 171, 185, 269, 283, 32, 46, 207, 305, 68, 103, 138, 173, 271, 34, 209, 244, 307, 342]⟩]

def band (s i : ℕ) : Bool := i == s || i == (s+1)%7

def diff (x y : ℕ) : Bool :=
  let k := (x+7-y)%7
  2 ≤ k && k ≤ 5

def separated (x y : ℕ) : Bool :=
  diff (x/49) (y/49) || diff (x/7%7) (y/7%7) || diff (x%7) (y%7)

def allPairs (P : ℕ → ℕ → Bool) : List ℕ → Bool
  | [] => true
  | x::xs => xs.all (P x) && allPairs P xs

def soundRow (r : Chart) : Bool :=
  r.axis < 4 && r.slot < 7 && (r.points.length == 32 || r.points.length == 33) &&
    r.points.all (· < 343) && allPairs separated r.points

def forget (d x : ℕ) : ℕ := (x/(7*d))*d + x%d

def face (r q : Chart) : ℕ :=
  let axis := if q.axis < r.axis then q.axis else q.axis-1
  let d := 7^(2-axis)
  r.points.foldr (fun x acc =>
    if band q.slot (x/d%7) then 2^(forget d x) ||| acc else acc) 0

def pairwiseOK : List Chart → Bool
  | [] => true
  | r::rs => rs.all (fun q =>
      if q.axis == r.axis then q.slot != r.slot else face r q == face q r) && pairwiseOK rs

def weight (a : ℕ) : ℕ :=
  entries.foldr (fun r w => if a == r.axis then w + (r.points.length - 31) else w) 0

def permitted (x : ℕ) : Bool :=
  entries.all fun r =>
    let d := 7^(3-r.axis)
    if band r.slot (x/d%7) then r.points.contains (forget d x) else true

def layer (a : ℕ) : List ℕ :=
  ((List.range 343).map fun x => 343*a+x).filter permitted

def points : List ℕ := (List.range 7).flatMap layer

def countConflicts : List ℕ → ℕ
  | [] => 0
  | x::xs =>
    ((xs.filter fun y => !(diff (x/343) (y/343) || separated (x%343) (y%343))).length)
    + countConflicts xs

set_option maxRecDepth 8192
set_option maxHeartbeats 3000000

theorem abstractPasses : entries.length = 16 ∧ entries.all soundRow = true ∧
    pairwiseOK entries = true ∧ (List.range 4).map weight = [5,5,5,5] := by
  decide +kernel

theorem permittedCount : points.length = 109 := by
  decide +kernel

theorem conflictCount : countConflicts points = 22 := by
  decide +kernel

#print axioms abstractPasses
#print axioms permittedCount
#print axioms conflictCount
end Sample111
