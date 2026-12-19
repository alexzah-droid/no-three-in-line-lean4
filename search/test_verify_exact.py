"""Negative controls. Also run with python3 -O."""
import unittest
import verify_exact as v


class Checks(unittest.TestCase):
    def test_bad_values(self):
        for h, j, target in [([[5]], 1, 6), ([[1]], 10, 1), ([[1]], 0, 1),
                             ([[1]], 1, 2), ([[1, 1], [0, 1]], 1, 1)]:
            with self.subTest(h=h, j=j, target=target), self.assertRaises(ValueError):
                v.verify_certificate("bad", h, 1, j, 1, 1, 1, target, 1)

    def test_drift(self):
        text = v.EXPORT.read_text()
        v.check_inputs(text)
        for old, new in [("0 27 28 23", "0 26 28 23"), ("16384 16 8", "16384 8 8"),
                         ("225399873985759140", "225399873985759139"),
                         ("68719476736000000", "68719476736000001")]:
            with self.subTest(field=old), self.assertRaises(ValueError):
                v.check_inputs(text.replace(old, new, 1))

    def test_replay_output(self):
        case = v.CASES[-1]
        ok = "PASS K=16 tested=207236 leaves=155338 unresolved=0 peak=225399873985759140/68719476736000000"
        ok += ("\ndepths=[136, 479, 1735, 6419, 23889, 88761, 53083, 31205, 1529] elapsed=0.001s"
               "\naccepted=[13, 39, 118, 423, 1652, 75478, 45268, 30818, 1529]"
               " diagonal=[3, 1, 1, 3, 3, 325, 43, 91, 38]"
               " scaled_mass=39161277704925/25600000000000")
        v.check_result(case, ok)
        for bad in ["", ok+"\n"+ok, ok[:-1]+"1", ok.replace("PASS", "FAIL"),
                    ok.replace("unresolved=0", "unresolved=1"), ok.replace("9140/", "9139/"),
                    ok.replace("736000000", "736000001"), ok.replace("155338", "155337"),
                    ok.replace("13, 39", "14, 38"), ok.replace("325, 43", "323, 45"),
                    ok.replace("39161277704925", "39161277704926"), ok.splitlines()[0]]:
            with self.subTest(output=bad), self.assertRaises(ValueError):
                v.check_result(case, bad)


if __name__ == "__main__":
    unittest.main()
