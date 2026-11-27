import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from extract_ichorcna_tumour_fractions import extract_estimates, main


class ExtractIchorCNATumourFractionsTests(unittest.TestCase):
    def test_extracts_samples_from_params_file_and_directory(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            input_directory = Path(temporary_directory)
            params_file = input_directory / "sample.params.txt"
            params_file.write_text(
                "Sample\tTumor Fraction\tPloidy\n"
                "case_A\t0.25\t2\n"
                "case_B\t0\t2\n"
                "\n"
                "case_A\nTumor Fraction:\t0.25\n",
                encoding="utf-8",
            )

            results = extract_estimates(input_directory)

        self.assertEqual(
            results,
            [
                {
                    "sample": "case_A",
                    "tumour_fraction": 0.25,
                    "source_file": "sample.params.txt",
                },
                {
                    "sample": "case_B",
                    "tumour_fraction": 0.0,
                    "source_file": "sample.params.txt",
                },
            ],
        )

    def test_rejects_fraction_outside_valid_range(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            params_file = Path(temporary_directory) / "sample.params.txt"
            params_file.write_text(
                "Sample\tTumor Fraction\tPloidy\ncase_A\t1.1\t2\n",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(ValueError, "between 0 and 1"):
                extract_estimates(params_file)

    def test_cli_writes_csv(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            input_file = Path(temporary_directory) / "sample.params.txt"
            output_file = Path(temporary_directory) / "fractions.csv"
            input_file.write_text(
                "Sample\tTumor Fraction\tPloidy\ncase_A\t0.25\t2\n",
                encoding="utf-8",
            )

            with patch(
                "sys.argv",
                [
                    "extract_ichorcna_tumour_fractions.py",
                    "--input",
                    str(input_file),
                    "--output",
                    str(output_file),
                ],
            ):
                self.assertEqual(main(), 0)

            self.assertEqual(
                output_file.read_text(encoding="utf-8"),
                "sample,tumour_fraction,source_file\n"
                "case_A,0.25,sample.params.txt\n",
            )


if __name__ == "__main__":
    unittest.main()
