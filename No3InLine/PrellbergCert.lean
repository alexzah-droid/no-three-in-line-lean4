/-
  No3InLine/PrellbergCert.lean
  Formal machine-checked certificate for Thomas Prellberg's 6x6 weight array
  (arXiv:2612.12629, Dec 7, 2026). The Lean 4 kernel verifies all matrix,
  line-mass (h = 1 and h >= 2), and rational wavefront-scaling inequalities
  conditional on the Rust-certified exact box bound J(p) <= J_* and pi_lo < pi;
  Theorem 2 of Prellberg (arXiv:2612.12629) is invoked externally to conclude
  liminf D(n)/n >= 1.5050371.
-/
import No3InLine.WavefrontVerifier

namespace No3InLine

def prellbergMatrix : List (List Int) := [
  [0, 27, 28, 23, 22, 19],
  [27, 31, 14, 12, 12, 21],
  [28, 14,  5,  8, 10, 15],
  [23, 12,  8,  7,  8, 12],
  [22, 12, 10,  8,  7, 10],
  [19, 21, 15, 12, 10,  9]
]

def prellbergCert : WavefrontCert := {
  k := 6
  dScale := 10
  h := prellbergMatrix
  jNum := 12678736196647
  jDen := 3865470566400
  sNum := 100150344
  sDen := 100000000
  piLoNum := 314159265
  piLoDen := 100000000
  targetNum := 15050371
  targetDen := 10000000
}

theorem prellberg_sum : totalSum prellbergMatrix = 541 := by decide +kernel
theorem prellberg_max_row : maxRowSum 6 prellbergMatrix = 119 := by decide +kernel
theorem prellberg_max_diag11 : maxDiag11Sum 6 prellbergMatrix = 67 := by decide +kernel
theorem prellberg_max_diag1m1 : maxDiag1m1Sum 6 prellbergMatrix = 87 := by decide +kernel
theorem prellberg_max_entry : maxEntry prellbergMatrix = 31 := by decide +kernel

/-- Formal kernel-verified proof that Prellberg's 6x6 certificate satisfies all
    matrix, line-mass (h = 1 and h >= 2), and rational wavefront-scaling
    inequalities of ValidPrellbergCertificate, conditional on the Rust-certified
    exact box bound J(p) <= J_* and pi_lo < pi (with Theorem 2 of
    arXiv:2612.12629 invoked externally for liminf D(n)/n >= 1.5050371). -/
theorem prellberg_6x6_valid : ValidPrellbergCertificate prellbergCert := by decide +kernel

end No3InLine
