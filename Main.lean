import No3InLine.VerifierChecks
import No3InLine.NewRecordCert

open No3InLine

structure Replay where
  mode : String
  cert : WavefrontCert
  q : Int
  depth : Nat

def casesToRun : List Replay :=
  [⟨"prellberg", prellbergCert, 32768, 11⟩,
   ⟨"record12", newRecord12Cert, 16384, 8⟩,
   ⟨"record16", newRecord16Cert, 16384, 8⟩]

def n0 : Int := 16
def thresholdNum : Int := 328
def thresholdDen : Int := 100

/-- Stable interchange format for the Rust build and the independent Python check. -/
def exportCase (r : Replay) : String :=
  let c := r.cert
  let fields : List Int := [c.k, c.dScale, r.q, n0, r.depth, thresholdNum, thresholdDen,
    c.jNum, c.jDen, c.sNum, c.sDen, c.piLoNum, c.piLoDen, c.targetNum, c.targetDen]
  String.intercalate " " ((fields ++ c.h.flatten).map toString)

def spotcheck (r : Replay) : IO Unit := do
  let k := r.cert.k
  let h := r.cert.h
  let q := r.q
  let hArr : Array (Array Int) := (h.map List.toArray).toArray
  let bMax := maxEntry h
  let m : Int := (k : Int) * q
  let mut checksum : Int := 0
  let mut maxV : Int := 0
  let mut cnt : Nat := 0
  for i in [0 : k] do
    for j in [i : k] do
      let v := evalBox k hArr bMax q m ((i : Int) * q) ((j : Int) * q) q n0
      checksum := checksum + v
      if v > maxV then maxV := v
      cnt := cnt + 1
  IO.println s!"{k}x{k} depth-0 ({cnt} boxes): maxV={maxV}, checksum={checksum}"

def runFull (r : Replay) : IO UInt32 := do
  let c := r.cert
  let (ok, cnt, peak) := verifyBoxes c.k c.dScale c.h r.q n0 r.depth thresholdNum thresholdDen
  let den : Int := ((c.dScale : Int) * c.k * r.q)^2
  let exact := peak == (c.jNum : Int) && den == (c.jDen : Int)
  let cross := peak * c.jDen == (c.jNum : Int) * den
  if !ok || !exact || !cross then
    IO.eprintln s!"FAIL {r.mode}: complete={ok}, tested={cnt}, peak={peak}/{den}, expected={c.jNum}/{c.jDen}"
    return 1
  IO.println s!"PASS {r.mode} tested={cnt} peak={peak}/{den}"
  return 0

def main (args : List String) : IO UInt32 := do
  let mode := args.head?.getD "spotcheck"
  if args.length ≤ 1 then
    if mode == "selftest" then
      verifierSelftest
      return 0
    if mode == "export" then
      for r in casesToRun do IO.println (exportCase r)
      return 0
    if mode == "spotcheck" then
      for r in casesToRun do spotcheck r
      return 0
    if let some r := casesToRun.find? (fun r => r.mode == mode) then
      return ← runFull r
  IO.eprintln "Usage: verify-wavefront [export|spotcheck|selftest|prellberg|record12|record16]"
  return 1
