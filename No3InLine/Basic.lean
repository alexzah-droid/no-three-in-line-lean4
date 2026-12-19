/-
  No3InLine/Basic.lean
  Formal definitions of the No-Three-in-Line problem on the n x n integer grid,
  a formally proved upper bound (card <= 2 * n), and a verified decidable checker.
  Note on trust boundary: the asymptotic wavefront certificate modules
  (PrellbergCert.lean, NewRecordCert.lean) verify all finite matrix, line-mass,
  and rational scaling inequalities inside the Lean 4 kernel conditional on the
  Rust-certified exact box bound J(p) <= J_* and pi_lo < pi, with Theorem 2 of
  Prellberg (arXiv:2612.12629) invoked externally.
-/

namespace No3InLine

abbrev Point := Int × Int

/-- Three integer lattice points are collinear iff the 2x2 determinant vanishes. -/
def Collinear (p q r : Point) : Prop :=
  (q.1 - p.1) * (r.2 - p.2) = (r.1 - p.1) * (q.2 - p.2)

instance (p q r : Point) : Decidable (Collinear p q r) :=
  inferInstanceAs (Decidable ((q.1 - p.1) * (r.2 - p.2) = (r.1 - p.1) * (q.2 - p.2)))

/-- A point lies in the n x n integer grid {0, ..., n-1}^2. -/
def InGrid (n : Nat) (p : Point) : Prop :=
  0 ≤ p.1 ∧ p.1 < (n : Int) ∧ 0 ≤ p.2 ∧ p.2 < (n : Int)

instance (n : Nat) (p : Point) : Decidable (InGrid n p) :=
  inferInstanceAs (Decidable (0 ≤ p.1 ∧ p.1 < (n : Int) ∧ 0 ≤ p.2 ∧ p.2 < (n : Int)))

/-- A list of distinct grid points has no three collinear. -/
structure ValidConfig (n : Nat) (pts : List Point) : Prop where
  nodup : pts.Nodup
  inGrid : ∀ p ∈ pts, InGrid n p
  noThree : ∀ p ∈ pts, ∀ q ∈ pts, ∀ r ∈ pts,
    p ≠ q → p ≠ r → q ≠ r → ¬ Collinear p q r

/-- Any three points with the same x-coordinate are collinear. -/
theorem collinear_of_same_x {p q r : Point} (h1 : p.1 = q.1) (h2 : p.1 = r.1) :
    Collinear p q r := by
  simp [Collinear, ← h1, ← h2]

/-- Auxiliary: if a Nodup list of points all share the same x-coordinate and have
    no three collinear, then it has length at most 2. -/
theorem row_length_le_two {x : Int} {L : List Point}
    (hnodup : L.Nodup)
    (hsame : ∀ p ∈ L, p.1 = x)
    (hno3 : ∀ p ∈ L, ∀ q ∈ L, ∀ r ∈ L, p ≠ q → p ≠ r → q ≠ r → ¬ Collinear p q r) :
    L.length ≤ 2 := by
  match L with
  | [] => simp
  | [_] => simp
  | [_, _] => simp
  | p :: q :: r :: rest =>
    exfalso
    have hp : p ∈ p :: q :: r :: rest := by simp
    have hq : q ∈ p :: q :: r :: rest := by simp
    have hr : r ∈ p :: q :: r :: rest := by simp
    rw [List.nodup_cons] at hnodup
    have hp_not : p ∉ q :: r :: rest := hnodup.1
    have hnodup2 := hnodup.2
    rw [List.nodup_cons] at hnodup2
    have hq_not : q ∉ r :: rest := hnodup2.1
    have hpq : p ≠ q := fun h => hp_not (by simp [h])
    have hpr : p ≠ r := fun h => hp_not (by simp [h])
    have hqr : q ≠ r := fun h => hq_not (by simp [h])
    have hpx : p.1 = x := hsame p hp
    have hqx : q.1 = x := hsame q hq
    have hrx : r.1 = x := hsame r hr
    have hcol : Collinear p q r := collinear_of_same_x (hpx.trans hqx.symm) (hpx.trans hrx.symm)
    exact hno3 p hp q hq r hr hpq hpr hqr hcol

/-- Predicate for points in rows 0..m-1. -/
def inRows (m : Nat) (p : Point) : Bool :=
  decide (0 ≤ p.1 ∧ p.1 < (m : Int))

/-- Predicate for points in row k. -/
def inRow (k : Int) (p : Point) : Bool :=
  decide (p.1 = k)

/-- Count points in pts with x-coordinate equal to k. -/
def rowCount (k : Int) (pts : List Point) : Nat :=
  (pts.filter (inRow k)).length

/-- Helper: partition count by x < m vs x = m. -/
theorem length_filter_inRows_succ (m : Nat) (pts : List Point) :
    (pts.filter (inRows (m + 1))).length =
    (pts.filter (inRows m)).length + rowCount m pts := by
  unfold rowCount
  induction pts with
  | nil => simp
  | cons p ps ih =>
    simp only [List.filter_cons]
    by_cases hlt : 0 ≤ p.1 ∧ p.1 < (m : Int)
    · have h1 : inRows (m + 1) p = true := by unfold inRows; simp; omega
      have h2 : inRows m p = true := by unfold inRows; simp [hlt]
      have h3 : inRow m p = false := by unfold inRow; simp; omega
      simp [h1, h2, h3, ih]
      omega
    · by_cases heq : p.1 = (m : Int)
      · have h1 : inRows (m + 1) p = true := by unfold inRows; simp; omega
        have h2 : inRows m p = false := by unfold inRows; simp [hlt]
        have h3 : inRow m p = true := by unfold inRow; simp [heq]
        simp [h1, h2, h3, ih]
        omega
      · have h1 : inRows (m + 1) p = false := by unfold inRows; simp; omega
        have h2 : inRows m p = false := by unfold inRows; simp [hlt]
        have h3 : inRow m p = false := by unfold inRow; simp [heq]
        simp [h1, h2, h3, ih]

/-- For a valid configuration, each row has at most 2 points. -/
theorem rowCount_le_two {n : Nat} {pts : List Point} (h : ValidConfig n pts) (k : Int) :
    rowCount k pts ≤ 2 := by
  unfold rowCount
  apply row_length_le_two (x := k)
  · exact h.nodup.filter _
  · intro p hp
    simp only [List.mem_filter, inRow, decide_eq_true_eq] at hp
    exact hp.2
  · intro p hp q hq r hr hpq hpr hqr
    simp only [List.mem_filter] at hp hq hr
    exact h.noThree p hp.1 q hq.1 r hr.1 hpq hpr hqr

/-- Upper bound on filtered prefix rows 0..m-1. -/
theorem filter_inRows_le_two_mul {n : Nat} {pts : List Point} (h : ValidConfig n pts) (m : Nat) :
    (pts.filter (inRows m)).length ≤ 2 * m := by
  induction m with
  | zero =>
    have hempty : pts.filter (inRows 0) = [] := by
      rw [List.filter_eq_nil_iff]
      intro p _
      unfold inRows
      simp
    simp [hempty]
  | succ m ih =>
    rw [length_filter_inRows_succ]
    have hr := rowCount_le_two h m
    omega

/-- Main classical upper bound: any No-Three-in-Line configuration on the n x n grid
    has at most 2 * n points. -/
theorem noThreeInLine_card_le_two_mul (n : Nat) (pts : List Point) (h : ValidConfig n pts) :
    pts.length ≤ 2 * n := by
  have hall : pts.filter (inRows n) = pts := by
    rw [List.filter_eq_self]
    intro p hp
    have hg := h.inGrid p hp
    unfold inRows
    simp [hg.1, hg.2.1]
  rw [← hall]
  exact filter_inRows_le_two_mul h n

/-- Decidable Boolean checker for concrete configurations. -/
def checkNoThreeInLine (n : Nat) (pts : List Point) : Bool :=
  decide pts.Nodup &&
  pts.all (fun p => decide (InGrid n p)) &&
  pts.all (fun p =>
    pts.all (fun q =>
      pts.all (fun r =>
        if p == q || p == r || q == r then true
        else !decide (Collinear p q r))))

/-- Soundness of the decidable checker: if checkNoThreeInLine returns true,
    then ValidConfig holds. -/
theorem checkNoThreeInLine_sound (n : Nat) (pts : List Point)
    (hc : checkNoThreeInLine n pts = true) : ValidConfig n pts := by
  unfold checkNoThreeInLine at hc
  simp only [Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at hc
  rcases hc with ⟨⟨hnodup, hgrid⟩, hno3⟩
  refine ⟨hnodup, ?_, ?_⟩
  · intro p hp
    exact hgrid p hp
  · intro p hp q hq r hr hpq hpr hqr
    have h := hno3 p hp q hq r hr
    have h1 : (p == q) = false := beq_false_of_ne hpq
    have h2 : (p == r) = false := beq_false_of_ne hpr
    have h3 : (q == r) = false := beq_false_of_ne hqr
    simp [h1, h2, h3] at h
    exact h

/-- Verified optimal 2n-point configurations for n = 2, 3, 4. -/
def configN2 : List Point := [(0,0), (0,1), (1,0), (1,1)]
def configN3 : List Point := [(0,0), (0,1), (1,0), (1,2), (2,1), (2,2)]
def configN4 : List Point := [(0,1), (0,2), (1,0), (1,3), (2,0), (2,3), (3,1), (3,2)]

theorem configN2_valid : ValidConfig 2 configN2 :=
  checkNoThreeInLine_sound 2 configN2 (by decide)

theorem configN3_valid : ValidConfig 3 configN3 :=
  checkNoThreeInLine_sound 3 configN3 (by decide)

theorem configN4_valid : ValidConfig 4 configN4 :=
  checkNoThreeInLine_sound 4 configN4 (by decide)

end No3InLine
