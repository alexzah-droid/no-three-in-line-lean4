import No3InLine
open No3InLine

/-- Executable regression tests, outside the mathematical development. -/
def main : IO Unit := do
  let invalid := [
    verifyBoxes 1 1 [[1]] 1 16 1 1 100,
    verifyBoxes 1 1 [[1]] 3 16 1 1 100,
    verifyBoxes 1 1 [[1]] 6 16 2 1 100,
    verifyBoxes 1 1 [[1]] 0 16 1 1 100,
    verifyBoxes 1 0 [[1]] 2 16 1 1 100,
    verifyBoxes 1 1 [[1]] 2 0 1 1 100,
    verifyBoxes 1 1 [[1]] 2 16 1 1 0,
    verifyBoxes 1 1 [[-1]] 2 16 1 1 100,
    verifyBoxes 1 1 [[1,1]] 2 16 1 1 100,
    verifyBoxes 2 1 [[1,1],[0,1]] 2 16 1 1 100]
  unless invalid.all (· == (false, 0, 0)) do
    throw (IO.userError "invalid input reached the tree")
  let (ok, count, peak) := verifyBoxes 1 1 [[1]] 2 16 1 4 1
  unless ok && count == 1 && peak > 0 do
    throw (IO.userError "valid control rejected")
  let (closed, _, _) := verifyBoxes 1 1 [[1]] 2 16 0 1 100
  if closed then throw (IO.userError "incomplete tree accepted")
  IO.println "PASS 10 invalid inputs, valid control, depth exhaustion"
