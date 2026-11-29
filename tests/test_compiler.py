from decimal import Decimal
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from bbgt_compiler import BBGTCompiler


def test_drl_lab_gravity_and_epochs():
    c2018 = BBGTCompiler(codata_epoch="2018")
    c2022 = BBGTCompiler(codata_epoch="2022")
    assert c2022.G_lab_bare == Decimal("6.514085759e-11")
    assert f"{c2022.compute_g_bare():.9e}" == "6.514085759e-11"
    assert f"{c2018.compute_g_bare():.9e}" == "6.514085763e-11"
    assert c2022.compute_weinberg_angle()["sin2_theta_W"] == Decimal("0.23125")


def test_hyperbolic_9x9_invariants():
    compiler = BBGTCompiler(codata_epoch="2022")
    assert len(compiler.levels) == 9
    for n in compiler.levels:
        assert compiler.get_T(n, n) == Decimal("1.000")
    for n in compiler.levels:
        for m in compiler.levels:
            prod = compiler.get_T(n, m, rounded_3dp=False) * compiler.get_T(m, n, rounded_3dp=False)
            assert abs(prod - Decimal("1")) < Decimal("1e-45"), f"Hyperbolic symmetry broken at ({n},{m})"
    assert compiler.alpha_n[7] == Decimal("0.46718")
    assert compiler.get_T(-1, 7) == Decimal("256.710")
    assert compiler.get_T(7, -1) == Decimal("0.004")


def test_cosmological_constant_and_pds():
    compiler = BBGTCompiler(codata_epoch="2022")
    cc = compiler.compute_cosmological_constant()
    assert round(cc["L_PDS_Gpc"], 2) == Decimal("36.09")
    assert cc["Omega_Lambda_BBGT"] == Decimal("833") / Decimal("1200")
    assert round(cc["Omega_Lambda_BBGT"], 5) == Decimal("0.69417")
    assert cc["rel_diff_pct"] < Decimal("0.05")


if __name__ == "__main__":
    for fn in [
        test_drl_lab_gravity_and_epochs,
        test_hyperbolic_9x9_invariants,
        test_cosmological_constant_and_pds,
    ]:
        fn()
        print(f"[PASS] {fn.__name__}")
    print("All Python verification checks passed!")
