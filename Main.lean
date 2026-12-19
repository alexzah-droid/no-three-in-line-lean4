import No3InLine.NewRecordCert

open No3InLine

def spotcheck (name : String) (k : Nat) (h : List (List Int)) (q : Int) : IO Unit := do
  let hArr : Array (Array Int) := (h.map List.toArray).toArray
  let bMax := maxEntry h
  let m : Int := (k : Int) * q
  let mut checksum : Int := 0
  let mut maxV : Int := 0
  let mut cnt : Nat := 0
  for i in [0 : k] do
    for j in [i : k] do
      let v := evalBox k hArr bMax q m ((i : Int) * q) ((j : Int) * q) q 16
      checksum := checksum + v
      if v > maxV then maxV := v
      cnt := cnt + 1
  IO.println s!"{name} depth-0 ({cnt} boxes): maxV={maxV}, checksum={checksum}"

def checkCertRun (label : String) (cert : WavefrontCert) (q n0 : Int)
    (maxDepth : Nat) (threshNum threshDen : Int) : IO UInt32 := do
  let (ok, cnt, peak) := verifyBoxes cert.k (cert.dScale : Int) cert.h q n0 maxDepth threshNum threshDen
  let m : Int := (cert.k : Int) * q
  let d2m2 : Int := (cert.dScale : Int) * (cert.dScale : Int) * m * m
  let jNumInt : Int := cert.jNum
  let jDenInt : Int := cert.jDen
  let crossOk : Bool := decide (peak * jDenInt ≤ jNumInt * d2m2)
  let exactOk := peak == jNumInt && d2m2 == jDenInt
  IO.println s!"{label}: passed={ok}, tested_nodes={cnt}, peak={peak}, d2m2={d2m2}, expected={cert.jNum}/{cert.jDen}, cross_ok={crossOk}, exact_ok={exactOk}"
  if ok && crossOk && exactOk then return 0 else return 1

def main (args : List String) : IO UInt32 := do
  let mode := args.head?.getD "spotcheck"
  if mode == "spotcheck" then
    spotcheck "Prellberg 6x6" 6 prellbergMatrix 32768
    spotcheck "Record 12x12" 12 newRecord12Matrix 16384
    spotcheck "Record 16x16" 16 newRecord16Matrix 16384
    return 0
  else if mode == "selftest" then
    let (okOdd, cntOdd, peakOdd) := verifyBoxes 1 1 [[1]] 1 16 1 1 100
    let (okAsym, _, _) := verifyBoxes 2 1 [[1, 2], [0, 1]] 4 16 1 328 100
    let (okZeroQ, _, _) := verifyBoxes 1 1 [[1]] 0 16 1 328 100
    let (okDepth0, _, _) := verifyBoxes 6 10 prellbergMatrix 32768 16 0 328 100
    IO.println s!"Negative test (Q=1, d=1 odd subdivision): passed={okOdd}, tested_nodes={cntOdd}, peak={peakOdd}"
    IO.println s!"Negative test (asymmetric matrix): passed={okAsym}"
    IO.println s!"Negative test (Q=0): passed={okZeroQ}"
    IO.println s!"Negative test (Prellberg maxDepth=0): passed={okDepth0}"
    if !okOdd && !okAsym && !okZeroQ && !okDepth0 then
      IO.println "All Lean negative tests properly rejected [PASS]"
      return 0
    else
      IO.println "ERROR: a negative test unexpectedly passed [FAIL]"
      return 1
  else if mode == "prellberg" then
    checkCertRun "Prellberg 6x6" prellbergCert 32768 16 11 328 100
  else if mode == "record12" then
    checkCertRun "Record 12x12" newRecord12Cert 16384 16 8 328 100
  else if mode == "record16" then
    checkCertRun "Record 16x16" newRecord16Cert 16384 16 8 328 100
  else
    IO.println "Usage: verify-wavefront [spotcheck|selftest|prellberg|record12|record16]"
    return 1
