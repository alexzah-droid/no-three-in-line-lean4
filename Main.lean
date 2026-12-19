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

def main (args : List String) : IO UInt32 := do
  let mode := args.head?.getD "spotcheck"
  if mode == "spotcheck" then
    spotcheck "Prellberg 6x6" 6 prellbergMatrix 32768
    spotcheck "Record 12x12" 12 newRecord12Matrix 16384
    spotcheck "Record 16x16" 16 newRecord16Matrix 16384
    return 0
  else if mode == "prellberg" then
    let (ok, cnt, peak) := verifyBoxes 6 10 prellbergMatrix 32768 16 11 328 100
    IO.println s!"Prellberg 6x6: passed={ok}, boxes={cnt}, peak={peak}, expected={prellbergCert.jNum}"
    if ok && peak == (prellbergCert.jNum : Int) then return 0 else return 1
  else if mode == "record12" then
    let (ok, cnt, peak) := verifyBoxes 12 100 newRecord12Matrix 16384 16 8 328 100
    IO.println s!"Record 12x12: passed={ok}, boxes={cnt}, peak={peak}, expected={newRecord12Cert.jNum}"
    if ok && peak == (newRecord12Cert.jNum : Int) then return 0 else return 1
  else if mode == "record16" then
    let (ok, cnt, peak) := verifyBoxes 16 1000 newRecord16Matrix 16384 16 8 328 100
    IO.println s!"Record 16x16: passed={ok}, boxes={cnt}, peak={peak}, expected={newRecord16Cert.jNum}"
    if ok && peak == (newRecord16Cert.jNum : Int) then return 0 else return 1
  else
    IO.println "Usage: verify-wavefront [spotcheck|prellberg|record12|record16]"
    return 1
