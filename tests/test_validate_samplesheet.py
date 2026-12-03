import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "bin")
)

from validate_samplesheet import validate_samplesheet


class TestSamplesheetValidation(unittest.TestCase):

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.sheet = self.root / "samplesheet.csv"

        self.columns = [
            "sample_id", "run", "fastq_1", "condition",
            "replicate", "assay", "control_id"
        ]

        self.rows = [
            ["ip0", "SRR1", "ip0.fastq.gz",
             "dex_0min", "1", "ip", "input0"],
            ["input0", "SRR2", "input0.fastq.gz",
             "dex_0min", "1", "input", ""],
            ["ip15", "SRR3", "ip15.fastq.gz",
             "dex_15min", "1", "ip", "input15"],
            ["input15", "SRR4", "input15.fastq.gz",
             "dex_15min", "1", "input", ""],
        ]

        for row in self.rows:
            (self.root / row[2]).touch()

    def tearDown(self):
        self.temp.cleanup()

    def write_sheet(self):
        with self.sheet.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(self.columns)
            writer.writerows(self.rows)

    def assert_error(self, message):
        self.write_sheet()
        errors = validate_samplesheet(self.sheet)
        self.assertTrue(
            any(message in error for error in errors),
            errors
        )

    def test_valid_samplesheet(self):
        self.write_sheet()
        self.assertEqual(validate_samplesheet(self.sheet), [])

    def test_missing_column(self):
        self.columns.remove("control_id")
        self.assert_error("Missing required columns")

    def test_duplicate_sample_id(self):
        self.rows.append(self.rows[0].copy())
        self.assert_error("Duplicate sample_id")

    def test_missing_fastq(self):
        (self.root / "ip0.fastq.gz").unlink()
        self.assert_error("FASTQ not found")

    def test_invalid_condition(self):
        self.rows[0][3] = "dex_30min"
        self.assert_error("invalid condition")

    def test_invalid_assay(self):
        self.rows[0][5] = "unknown"
        self.assert_error("invalid assay")

    def test_invalid_replicate(self):
        self.rows[0][4] = "0"
        self.assert_error("invalid replicate")

    def test_missing_control(self):
        self.rows[0][6] = "nonexistent"
        self.assert_error("missing input control")

    def test_control_not_input(self):
        self.rows[0][6] = "ip15"
        self.assert_error("control must be an input")

    def test_control_condition_mismatch(self):
        self.rows[0][6] = "input15"
        self.assert_error("control condition mismatch")

    def test_control_replicate_mismatch(self):
        self.rows[1][4] = "2"
        self.assert_error("control replicate mismatch")

    def test_missing_ip_condition(self):
        self.rows.pop(2)
        self.assert_error("No IP samples for condition: dex_15min")

    def test_input_with_control(self):
        self.rows[1][6] = "input15"
        self.assert_error("input must not specify a control")


if __name__ == "__main__":
    unittest.main()
