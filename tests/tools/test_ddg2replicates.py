"""Regression test for the archive reader, without a FoldX installation."""

import csv
import io
import statistics
import subprocess
import sys
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest


COMMAND = Path(__file__).resolve().parents[2] / "bin/ddg2replicates"


class ReplicateExportTest(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.archive = self.root / "mutations.tar.gz"
        prefix = "mutations/model_0/KA139_KB139_KC139_KD139"
        files = {
            f"{prefix}/Dif_model_0.fxout": (
                "Pdb\ttotal energy\n"
                "model_0_2_1.pdb\t5.0\n"
                "model_0_1_0.pdb\t-1.0\n"
                "model_0_2_0.pdb\t3.0\n"
                "model_0_1_1.pdb\t-3.0\n"
            ),
            f"{prefix}/MutateFoldXRun.log": (
                "Reading KA139Y,KB139Y,KC139Y,KD139Y;\n"
                "Reading KA139G,KB139G,KC139G,KD139G;\n"
            ),
            "mutations/model_1/A112/Dif_model_1.fxout": (
                "Pdb\ttotal energy\nmodel_1_1_0.pdb\t2.0\n"
            ),
            "mutations/model_1/A112/individual_list.txt": "A112G;\n",
        }
        with tarfile.open(self.archive, "w:gz") as archive:
            for name, value in files.items():
                data = value.encode()
                member = tarfile.TarInfo(name)
                member.size = len(data)
                archive.addfile(member, io.BytesIO(data))

    def run_export(self, label):
        selected = self.root / "selected.txt"
        selected.write_text(label + "\n")
        return subprocess.run(
            [sys.executable, COMMAND, self.archive, "-L", selected],
            capture_output=True, text=True,
        )

    def test_repeats_reproduce_per_model_summary(self):
        summary = self.root / "results/mutation_ddgs/model_0/KA139_KB139_KC139_KD139"
        summary.parent.mkdir(parents=True)
        summary.write_text("# avg\tstd\tmin\tmax\n-2.0 1.0 -3.0 -1.0\n4.0 1.0 3.0 5.0\n")
        result = self.run_export("KA139G,KB139G,KC139G,KD139G")
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))
        self.assertEqual([row["repeat"] for row in rows], ["0", "1"])
        self.assertEqual([row["model"] for row in rows], ["model_0", "model_0"])
        expected_mean = float(summary.read_text().splitlines()[2].split()[0])
        self.assertAlmostEqual(statistics.mean(float(row["ddg_kcal_mol"]) for row in rows),
                               expected_mean)

    def test_missing_chain_group_suggests_full_mutation(self):
        for label in ("KA139G", "K139G"):
            with self.subTest(label=label):
                result = self.run_export(label)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("request KA139G,KB139G,KC139G,KD139G", result.stderr)
                self.assertFalse(result.stdout)

    def test_numeric_chain_id_remains_valid(self):
        result = self.run_export("A112G")
        self.assertEqual(result.returncode, 0, result.stderr)
        row, = csv.DictReader(io.StringIO(result.stdout), delimiter="\t")
        self.assertEqual(row["ddg_kcal_mol"], "2.0")


if __name__ == "__main__":
    unittest.main()
