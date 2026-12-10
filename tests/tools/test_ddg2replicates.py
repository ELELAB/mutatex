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
        self.write_archive(files)

    def write_archive(self, files):
        with tarfile.open(self.archive, "w:gz") as archive:
            for name, value in files.items():
                data = value.encode()
                member = tarfile.TarInfo(name)
                member.size = len(data)
                archive.addfile(member, io.BytesIO(data))

    def run_export(self, label, *options):
        selected = self.root / "selected.txt"
        selected.write_text(label + "\n")
        return subprocess.run(
            [sys.executable, COMMAND, self.archive, "-L", selected, *options],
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


    def binding_files(self):
        prefix = "mutations/model_0/KA139"
        files = {f"{prefix}/individual_list.txt": "KA139Y;\nKA139G;\n"}
        header = "Pdb\tGroup1\tGroup2\tInteraction Energy\n"
        for index in (1, 2):
            for repeat in (0, 1):
                mutant = f"model_0_{index}_{repeat}"
                wild_type = f"WT_{mutant}"
                files[f"{prefix}/Summary_{mutant}_AC.fxout"] = (
                    header + f"./{mutant}.pdb\tB\tA\t{-8 + index + repeat}\n"
                    f"./{mutant}.pdb\tC\tA\t{-2 + index}\n"
                )
                files[f"{prefix}/Summary_{wild_type}_AC.fxout"] = (
                    header + f"./{wild_type}.pdb\tA\tC\t-5\n"
                    f"./{wild_type}.pdb\tA\tB\t-10\n"
                )
        return files

    def test_binding_pairs_by_mutation_repeat_and_interface(self):
        self.write_archive(self.binding_files())
        result = self.run_export("KA139G", "--energy", "binding")
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))
        self.assertEqual(
            [(row["repeat"], row["interface"], float(row["ddg_kcal_mol"])) for row in rows],
            [("0", "A-B", 4.0), ("0", "A-C", 5.0), ("1", "A-B", 5.0), ("1", "A-C", 5.0)],
        )

    def test_binding_rounds_subtraction_artifacts(self):
        files = self.binding_files()
        filename = "mutations/model_0/KA139/Summary_model_0_2_0_AC.fxout"
        files[filename] = files[filename].replace(
            "\t-6\n", "\t-10.00553\n"
        ).replace("\t0\n", "\t-4.9999999999999\n")
        self.write_archive(files)
        result = self.run_export("KA139G", "--energy", "binding")
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))
        self.assertEqual([row["ddg_kcal_mol"] for row in rows[:2]], ["-0.00553", "0.0"])

    def test_binding_rejects_missing_partner_and_mismatched_interface(self):
        filename = "mutations/model_0/KA139/Summary_WT_model_0_2_1_AC.fxout"
        for missing in (True, False):
            with self.subTest(missing=missing):
                files = self.binding_files()
                if missing:
                    del files[filename]
                    expected = "missing wild-type binding summary for mutation 2, repeat 1"
                else:
                    files[filename] = files[filename].replace("\tA\tC\t", "\tA\tD\t")
                    expected = "interface mismatch for mutation 2, repeat 1"
                self.write_archive(files)
                result = self.run_export("KA139G", "--energy", "binding")
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(expected, result.stderr)
                self.assertFalse(result.stdout)


if __name__ == "__main__":
    unittest.main()
