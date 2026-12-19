/-
  No3InLine/WavefrontVerifier.lean
  Exact integer formalization of the finite certificate conditions in
  Thomas Prellberg's discrete wavefront theorem (arXiv:2612.12629),
  plus the exact integer interval-arithmetic box-subdivision verifier.
-/

namespace No3InLine

structure WavefrontCert where
  k : Nat
  dScale : Nat
  h : List (List Int)
  jNum : Nat
  jDen : Nat
  sNum : Nat
  sDen : Nat
  piLoNum : Nat
  piLoDen : Nat
  targetNum : Nat
  targetDen : Nat

def getEntry (h : List (List Int)) (i j : Nat) : Int :=
  match h[i]? with
  | some row => (row[j]?).getD 0
  | none => 0

def totalSum (h : List (List Int)) : Int :=
  h.foldl (fun acc row => row.foldl (· + ·) acc) 0

def maxEntry (h : List (List Int)) : Int :=
  h.foldl (fun acc row => row.foldl max acc) 0

def rowSum (h : List (List Int)) (i : Nat) : Int :=
  match h[i]? with
  | some row => row.foldl (· + ·) 0
  | none => 0

def colSum (k : Nat) (h : List (List Int)) (j : Nat) : Int :=
  (List.range k).foldl (fun acc i => acc + getEntry h i j) 0

/-- Sum along diagonal j - i = diff (for -(k-1) <= diff <= k-1). -/
def diag11Sum (k : Nat) (h : List (List Int)) (diff : Int) : Int :=
  (List.range k).foldl (fun acc (i : Nat) =>
    let j : Int := (i : Int) + diff
    if 0 ≤ j ∧ j < (k : Int) then acc + getEntry h i j.toNat else acc) 0

/-- Sum along anti-diagonal i + j = s (for 0 <= s <= 2k - 2). -/
def diag1m1Sum (k : Nat) (h : List (List Int)) (s : Nat) : Int :=
  (List.range k).foldl (fun acc i =>
    if i ≤ s ∧ s - i < k then acc + getEntry h i (s - i) else acc) 0

def maxRowSum (k : Nat) (h : List (List Int)) : Int :=
  (List.range k).foldl (fun acc i => max acc (rowSum h i)) 0

def maxColSum (k : Nat) (h : List (List Int)) : Int :=
  (List.range k).foldl (fun acc j => max acc (colSum k h j)) 0

def maxDiag11Sum (k : Nat) (h : List (List Int)) : Int :=
  (List.range (2 * k)).foldl (fun acc (idx : Nat) =>
    let diff : Int := (idx : Int) - (k : Int) + 1
    max acc (diag11Sum k h diff)) 0

def maxDiag1m1Sum (k : Nat) (h : List (List Int)) : Int :=
  (List.range (2 * k)).foldl (fun acc s => max acc (diag1m1Sum k h s)) 0

def maxH1Sum (k : Nat) (h : List (List Int)) : Int :=
  max (max (maxRowSum k h) (maxColSum k h)) (max (maxDiag11Sum k h) (maxDiag1m1Sum k h))

def isSquare (k : Nat) (h : List (List Int)) : Bool :=
  h.length == k && h.all (fun row => row.length == k)

def isNonneg (h : List (List Int)) : Bool :=
  h.all (fun row => row.all (fun v => decide (0 ≤ v)))

def isSymmetric (k : Nat) (h : List (List Int)) : Bool :=
  (List.range k).all (fun i =>
    (List.range k).all (fun j => getEntry h i j == getEntry h j i))

/-- Exact finite certificate predicate capturing all algebraic, line-mass,
    and wavefront-scaling inequalities of Prellberg's Theorem 1 & 2 (arXiv:2612.12629). -/
def ValidPrellbergCertificate (c : WavefrontCert) : Prop :=
  c.k > 0 ∧
  c.dScale > 0 ∧
  c.jDen > 0 ∧
  c.sNum > 0 ∧
  c.sDen > 0 ∧
  c.piLoDen > 0 ∧
  c.targetDen > 0 ∧
  isSquare c.k c.h = true ∧
  isNonneg c.h = true ∧
  isSymmetric c.k c.h = true ∧
  -- (1) All h = 1 lines (rows, cols, diagonals, anti-diagonals): s * A_1 < 2
  (c.sNum : Int) * maxH1Sum c.k c.h < 2 * (c.sDen : Int) * (c.k : Int) * (c.dScale : Int) ∧
  -- (2) All h >= 2 lines: s * rho_max / 2 < 2  <=>  s * b_max < 4 * D
  (c.sNum : Int) * maxEntry c.h < 4 * (c.sDen : Int) * (c.dScale : Int) ∧
  -- (3) Wavefront bound: 3 * s^2 * J* < pi_lo^2 (< pi^2)
  3 * c.sNum * c.sNum * c.jNum * c.piLoDen * c.piLoDen <
    c.sDen * c.sDen * c.jDen * c.piLoNum * c.piLoNum ∧
  -- (4) Resulting asymptotic lower bound: s * S(B) > targetNum / targetDen
  (c.sNum : Int) * totalSum c.h * (c.targetDen : Int) >
    (c.sDen : Int) * (c.k : Int) * (c.k : Int) * (c.dScale : Int) * (c.targetNum : Int)

instance (c : WavefrontCert) : Decidable (ValidPrellbergCertificate c) := by
  unfold ValidPrellbergCertificate
  infer_instance

-- ============================================================================
-- Exact integer interval-arithmetic box-subdivision verifier (Appendix A)
-- Used by the compiled Lean 4 executable `lake exe verify-wavefront`.
-- ============================================================================

def clampInt (v lo hi : Int) : Int :=
  if v < lo then lo else if v > hi then hi else v

/-- Exact translation of Prellberg's `ray` function (arXiv:2612.12629 Appendix A)
    using Lean's arbitrary-precision `Int` (zero overflow risk). -/
def rayExact (k : Nat) (hArr : Array (Array Int)) (q m : Int)
    (x0 y0 d a n : Int) (r s : Bool) : Int :=
  let x := if r then m - x0 - d else x0
  let y := if s then m - y0 - d else y0
  let b := a + 1
  let cx := if r then 0 else m
  let cy := if s then 0 else m
  let w := n * (cx - x - d) + (if s then b else a) * (cy - y - d)
  let start := x + if w > 0 then (2 * n * w) / (n * n + b * b) else 0
  let iStart := (start / q).toNat
  let jStart := (y / q).toNat
  Id.run do
    let mut sum : Int := 0
    for i in [iStart : k] do
      let iInt : Int := i
      let lBound := if start > iInt * q then start else iInt * q
      let rBound := (iInt + 1) * q
      let mut old : Int := 0
      let rowIdx := if r then k - 1 - i else i
      let row := hArr[rowIdx]!
      for j in [jStart : k + 1] do
        let v := if j == k then 0 else row[if s then k - 1 - j else j]!
        let c := v - old
        old := v
        let cut :=
          if j == jStart then lBound
          else if c > 0 then x + (n * ((j : Int) * q - y - d)) / b
          else if a > 0 then x + d + (n * ((j : Int) * q - y) + a - 1) / a
          else m
        sum := sum + c * (rBound - clampInt cut lBound rBound)
    return sum

/-- Evaluate one box [x, x+d] x [y, y+d] at slope resolution n. Returns exact sum v. -/
def evalBox (k : Nat) (hArr : Array (Array Int)) (bMax q m : Int)
    (x y d n : Int) : Int :=
  let cap := bMax * m
  Id.run do
    let mut v : Int := 0
    for t in [0 : 2] do
      let xx := if t == 1 then y else x
      let yy := if t == 1 then x else y
      for s in [0 : 2] do
        let sb := s == 1
        for a in [0 : n.toNat] do
          let aInt : Int := a
          let r1 := rayExact k hArr q m xx yy d aInt n false sb
          let r2 := rayExact k hArr q m xx yy d aInt n true (!sb)
          let z := min cap (r1 + r2)
          v := v + z * z
    return v

/-- Recursive box-subdivision verifier matching Prellberg's Appendix A.
    Preconditions (enforced at runtime, returning (false, 0, 0) if violated):
    - k > 0, dScale > 0, q > 0, n0 > 0, threshNum > 0, threshDen > 0
    - h is a square k x k nonnegative symmetric matrix (symmetry is required
      because evalBox swaps axes without transposing h)
    - before every required subdivision, d >= 2 and d % 2 == 0 (otherwise
      returns failure so no strip of width 1 can ever be dropped).
    Returns (passed, testedNodes, peak) where J(p) <= peak / (D^2 * M^2). -/
partial def verifyBoxes (k : Nat) (dScale : Int) (h : List (List Int))
    (q n0 : Int) (maxDepth : Nat) (threshNum threshDen : Int) : Bool × Nat × Int :=
  if k == 0 || dScale ≤ 0 || q ≤ 0 || n0 ≤ 0 || threshNum ≤ 0 || threshDen ≤ 0 then
    (false, 0, 0)
  else if !isSquare k h || !isNonneg h || !isSymmetric k h then
    (false, 0, 0)
  else
    let hArr : Array (Array Int) := (h.map List.toArray).toArray
    let bMax := maxEntry h
    let m : Int := (k : Int) * q
    let d2m2 : Int := dScale * dScale * m * m
    let rec go (x y d : Int) (depth : Nat) (cnt : Nat) (peak : Int) : Bool × Nat × Int :=
      if x > y then (true, cnt, peak)
      else
        let n := n0 * ((2 : Int) ^ depth)
        let v := evalBox k hArr bMax q m x y d n
        let cnt := cnt + 1
        if v * threshDen ≤ threshNum * d2m2 * n then
          let ceilVN := (v + n - 1) / n
          (true, cnt, max peak ceilVN)
        else if depth ≥ maxDepth || d < 2 || d % 2 != 0 then
          (false, cnt, peak)
        else
          let d2 := d / 2
          let (ok0, cnt, peak) := go x y d2 (depth + 1) cnt peak
          if !ok0 then (false, cnt, peak)
          else
            let (ok1, cnt, peak) := go (x + d2) y d2 (depth + 1) cnt peak
            if !ok1 then (false, cnt, peak)
            else
              let (ok2, cnt, peak) := go x (y + d2) d2 (depth + 1) cnt peak
              if !ok2 then (false, cnt, peak)
              else go (x + d2) (y + d2) d2 (depth + 1) cnt peak
    Id.run do
      let mut ok := true
      let mut cnt : Nat := 0
      let mut peak : Int := 0
      for i in [0 : k] do
        for j in [i : k] do
          if ok then
            let (ok', cnt', peak') := go ((i : Int) * q) ((j : Int) * q) q 0 cnt peak
            ok := ok'
            cnt := cnt'
            peak := peak'
      return (ok, cnt, peak)

end No3InLine
