import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from evaluate import evaluate


class EvaluationTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.run_dir = Path(temp.name)

    def stage(self, grid, iteration, mass):
        folder = self.run_dir / f"SBH_case_{grid}_00" / "Diagnostics_00"
        folder.mkdir(parents=True)
        (folder / "SBH_properties.txt").write_text(
            f"# iteration = {iteration}\nSBH_adm_mass = {mass}\nBH_irreducible_mass = 3\n")
        for patch, h in [("a", 2), ("b", 5)]:
            (folder / f"{patch}_0d.txt").write_text(
                "# iteration mom1_U2|Linf ham1|Linf mom1_U0|Linf mom1_U1|Linf\n"
                f"{iteration} 0.5 {h} 1 0.1\n")
        return folder

    def test_mass_report_without_patch_files(self):
        (self.run_dir / "NSNS_properties.txt").write_text(
            "# iteration = 7\nNS1_baryonic_mass = 2\nNS1_baryonic_mass_current = 1.9\n"
            "NS2_baryonic_mass = 2\nNS2_baryonic_mass_current = 2.2\n")
        result = subprocess.check_output(
            [sys.executable, "-S", Path(__file__).with_name("evaluate.py"),
             "--masses", self.run_dir], text=True)
        self.assertEqual(result.splitlines()[-1], "7 -5.000 10.000")

    def test_peak_report_with_ties_and_different_column_orders(self):
        (self.run_dir / "a_0d.txt").write_text(
            "# iteration ham1|Linf psi_eq_residual|Linf\n3 4 1\n")
        (self.run_dir / "b_0d.txt").write_text(
            "# iteration psi_eq_residual|Linf ham1|Linf\n3 2 4\n")
        result = subprocess.check_output(
            [sys.executable, "-S", Path(__file__).with_name("evaluate.py"),
             "--peaks", self.run_dir], text=True)
        self.assertEqual(result.splitlines()[-1], "3 2 4.0 a,b 2.0 b")

    def test_stage_order_and_grid_maxima(self):
        self.stage("12x12x12", 1, 3.01)
        self.stage("8x8x8", 0, 2.9)
        rows = evaluate(self.run_dir)
        self.assertEqual([r["grid"] for r in rows], ["8x8x8", "12x12x12"])
        self.assertEqual(rows[0]["ham1"], 5)
        self.assertEqual(rows[0]["mom1_U2"], 0.5)
        self.assertEqual(rows[0]["patches"], 2)
        self.assertAlmostEqual(rows[1]["ADM_mass"], 3.01)

    def test_binary_mass_and_fields(self):
        folder = self.run_dir / "NSNS_pair_8x8x12_00" / "Diagnostics_00"
        folder.mkdir(parents=True)
        (folder / "NSNS_properties.txt").write_text(
            "# iteration = 0\nNSNS_ADM_mass = 3\nNSNS_Komar_mass = -2\n"
            "NSNS_angular_velocity = 0.005\nNSNS_Virial_error = 2.5\n"
            "NSNS_Px_ADM = 3\nNSNS_Py_ADM = 4\nNSNS_Pz_ADM = 0\n"
            "NS1_baryonic_mass = 2\nNS1_baryonic_mass_current = 1.9\n"
            "NS2_baryonic_mass = 2\nNS2_baryonic_mass_current = 2.2\n"
            "NS1_spin_z = 0.01\nNS2_spin_z = 0.02\n")
        (folder / "a_0d.txt").write_text(
            "# iteration ham1|Linf mom1_U0|Linf psi_eq_residual|Linf mom1_U2|Linf mom1_U1|Linf\n"
            "0 1 2 0.1 3 4\n")
        row, = evaluate(self.run_dir)
        self.assertAlmostEqual(row["NS1_error_percent"], -5)
        self.assertAlmostEqual(row["NS2_error_percent"], 10)
        self.assertEqual(row["P_ADM"], 5)
        self.assertEqual(row["psi_eq_residual"], 0.1)
        self.assertEqual(row["Komar_mass"], -2)

    def test_ambiguous_restart(self):
        self.stage("12x12x12", 0, 3.0)
        self.stage("8x8x8", 0, 3.0)
        with self.assertRaisesRegex(ValueError, "iteration 0"):
            evaluate(self.run_dir)

    def test_missing_patch_record(self):
        folder = self.stage("12x12x12", 0, 3.0)
        with (folder / "SBH_properties.txt").open("a") as out:
            out.write("# iteration = 1\nSBH_adm_mass = 3\nBH_irreducible_mass = 3\n")
        with self.assertRaisesRegex(ValueError, "missing iterations"):
            evaluate(self.run_dir)

    def test_nonfinite_mass(self):
        self.stage("8x8x8", 0, "nan")
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            evaluate(self.run_dir)

    def test_changing_patch_set_requires_opt_in(self):
        folder = self.stage("12x12x12", 0, 3)
        with (folder / "SBH_properties.txt").open("a") as out:
            out.write("# iteration = 1\nSBH_adm_mass = 3\nBH_irreducible_mass = 3\n")
        with (folder / "a_0d.txt").open("a") as out:
            out.write("1 0 1 0 0\n")
        with self.assertRaisesRegex(ValueError, "missing iterations"):
            evaluate(self.run_dir)
        rows = evaluate(self.run_dir, allow_patch_changes=True)
        self.assertEqual([r["patches"] for r in rows], [2, 1])
        self.assertEqual(rows[1]["ham1"], 1)

    def test_stage_local_numbering(self):
        folder = self.stage("8x8x8", 0, 2.9)
        with (folder / "SBH_properties.txt").open("a") as out:
            out.write("# iteration = 1\nSBH_adm_mass = 2.95\nBH_irreducible_mass = 3\n")
        for path in folder.glob("*_0d.txt"):
            with path.open("a") as out:
                out.write("1 0 1 0 0\n")
        self.stage("12x12x12", 0, 3.0)
        rows = evaluate(self.run_dir, stage_local=True)
        self.assertEqual([r["grid"] for r in rows], ["8x8x8", "8x8x8", "12x12x12"])
        self.assertEqual([r["iteration"] for r in rows], [0, 1, 2])
        self.assertEqual([r["local_iteration"] for r in rows], [0, 1, 0])

    def test_stage_local_rejects_gaps(self):
        self.stage("8x8x8", 1, 3)
        with self.assertRaisesRegex(ValueError, "start at zero"):
            evaluate(self.run_dir, stage_local=True)
