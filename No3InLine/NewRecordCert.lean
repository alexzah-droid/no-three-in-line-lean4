/-
  No3InLine/NewRecordCert.lean
  Formal machine-checked certificates for our 12x12 (1.5263882) and 16x16 (1.5297374)
  symmetric integer weight arrays strictly improving Prellberg's arXiv:2612.12629
  bound (1.5050371). The Lean 4 kernel verifies all matrix, line-mass (h = 1 and
  h >= 2), and rational wavefront-scaling inequalities conditional on the
  Rust-certified exact box bound J(p) <= J_* and pi_lo < pi; Theorem 2 of
  Prellberg (arXiv:2612.12629) is invoked externally.
-/
import No3InLine.PrellbergCert

namespace No3InLine

def newRecord12Matrix : List (List Int) := [
  [  0,   0,   0, 265, 336, 359, 336, 318, 303, 260, 149,  67],
  [  0,   0, 215, 390, 305, 205, 185, 204, 200, 228, 260, 199],
  [  0, 215, 390, 391, 201, 141, 127, 119, 134, 148, 193, 326],
  [265, 390, 391, 184, 120,  98,  95,  94,  98, 123, 152, 269],
  [336, 305, 201, 120,  81,  71,  67,  74,  82, 113, 129, 216],
  [359, 205, 141,  98,  71,  66,  64,  68,  80, 109, 110, 176],
  [336, 185, 127,  95,  67,  64,  61,  65,  80,  98,  93, 147],
  [318, 204, 119,  94,  74,  68,  65,  71,  84,  89,  82, 124],
  [303, 200, 134,  98,  82,  80,  80,  84,  89,  90,  76, 107],
  [260, 228, 148, 123, 113, 109,  98,  89,  90,  91,  80,  98],
  [149, 260, 193, 152, 129, 110,  93,  82,  76,  80,  72,  93],
  [ 67, 199, 326, 269, 216, 176, 147, 124, 107,  98,  93,  86]
]

def newRecord12Cert : WavefrontCert := {
  k := 12
  dScale := 100
  h := newRecord12Matrix
  jNum := 1267874197961642
  jDen := 386547056640000
  sNum := 100150321
  sDen := 100000000
  piLoNum := 314159265
  piLoDen := 100000000
  targetNum := 15263882
  targetDen := 10000000
}

def newRecord16Matrix : List (List Int) := [
  [   0,    0,    0,    0, 2334, 3164, 3652, 3750, 3557, 3311, 3127, 2922, 2541, 1916, 1095,  550],
  [   0,    0,    0, 1186, 3707, 3229, 3093, 2538, 2337, 2587, 2668, 2632, 2645, 2533, 1669, 1077],
  [   0,    0,  652, 3855, 3908, 3521, 2125, 1574, 1665, 1498, 1591, 1750, 1850, 2343, 2959, 2575],
  [   0, 1186, 3855, 3906, 3911, 2447, 1548, 1342, 1210, 1228, 1160, 1232, 1381, 1634, 2233, 3520],
  [2334, 3707, 3908, 3911, 2349, 1453, 1160, 1058,  980,  973, 1008, 1030, 1172, 1478, 1796, 3060],
  [3164, 3229, 3521, 2447, 1453,  989,  843,  730,  752,  741,  808,  883, 1046, 1385, 1561, 2503],
  [3652, 3093, 2125, 1548, 1160,  843,  717,  684,  670,  691,  743,  838, 1030, 1302, 1350, 2121],
  [3750, 2538, 1574, 1342, 1058,  730,  684,  636,  627,  654,  680,  824, 1005, 1187, 1178, 1802],
  [3557, 2337, 1665, 1210,  980,  752,  670,  627,  598,  630,  680,  828,  936, 1066, 1028, 1572],
  [3311, 2587, 1498, 1228,  973,  741,  691,  654,  630,  619,  723,  831,  871,  947,  929, 1381],
  [3127, 2668, 1591, 1160, 1008,  808,  743,  680,  680,  723,  792,  871,  857,  885,  837, 1223],
  [2922, 2632, 1750, 1232, 1030,  883,  838,  824,  828,  831,  871,  897,  883,  889,  784, 1094],
  [2541, 2645, 1850, 1381, 1172, 1046, 1030, 1005,  936,  871,  857,  883,  856,  886,  759, 1008],
  [1916, 2533, 2343, 1634, 1478, 1385, 1302, 1187, 1066,  947,  885,  889,  886,  873,  819,  955],
  [1095, 1669, 2959, 2233, 1796, 1561, 1350, 1178, 1028,  929,  837,  784,  759,  819,  756,  915],
  [ 550, 1077, 2575, 3520, 3060, 2503, 2121, 1802, 1572, 1381, 1223, 1094, 1008,  955,  915,  839]
]

def newRecord16Cert : WavefrontCert := {
  k := 16
  dScale := 1000
  h := newRecord16Matrix
  jNum := 225399873985759140
  jDen := 68719476736000000
  sNum := 100150317
  sDen := 100000000
  piLoNum := 314159265
  piLoDen := 100000000
  targetNum := 15297374
  targetDen := 10000000
}

/-- Formal kernel-verified proof that our 12x12 certificate satisfies all matrix,
    line-mass (h = 1 and h >= 2), and rational wavefront-scaling inequalities of
    ValidPrellbergCertificate, conditional on the Rust-certified exact box bound
    J(p) <= J_* and pi_lo < pi (with Theorem 2 of arXiv:2612.12629 invoked
    externally for liminf D(n)/n >= 1.5263882). -/
theorem new_record_12x12_valid : ValidPrellbergCertificate newRecord12Cert := by decide +kernel

theorem new_record_16x16_sum : totalSum newRecord16Matrix = 391025 := by decide +kernel
theorem new_record_16x16_max_row : maxRowSum 16 newRecord16Matrix = 31919 := by decide +kernel
theorem new_record_16x16_max_entry : maxEntry newRecord16Matrix = 3911 := by decide +kernel

/-- Formal kernel-verified proof that our 16x16 certificate satisfies all matrix,
    line-mass (h = 1 and h >= 2), and rational wavefront-scaling inequalities of
    ValidPrellbergCertificate, conditional on the Rust-certified exact box bound
    J(p) <= J_* and pi_lo < pi (with Theorem 2 of arXiv:2612.12629 invoked
    externally for liminf D(n)/n >= 1.5297374). -/
theorem new_record_16x16_valid : ValidPrellbergCertificate newRecord16Cert := by decide +kernel

/-- Formal proof that our 16x16 bound strictly beats Prellberg's 6x6 bound
    (1.5297374 > 1.5050371). -/
theorem new_record_16x16_beats_prellberg :
    newRecord16Cert.targetNum * prellbergCert.targetDen >
    prellbergCert.targetNum * newRecord16Cert.targetDen := by decide +kernel

/-- Formal proof that our 16x16 bound strictly beats our 12x12 bound
    (1.5297374 > 1.5263882). -/
theorem new_record_16x16_beats_12x12 :
    newRecord16Cert.targetNum * newRecord12Cert.targetDen >
    newRecord12Cert.targetNum * newRecord16Cert.targetDen := by decide +kernel

end No3InLine
