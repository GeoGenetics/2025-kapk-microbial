from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import subprocess
import sys

from collect_marker import collect


class MarkerRecords(unittest.TestCase):
    def test_wrapped_and_adjacent_records(self):
        with TemporaryDirectory() as work:
            a = Path(work) / "a.fa"
            b = Path(work) / "b.fa"
            a.write_text(">a_M1 annotation\n" + "A" * 60 + "\nGER\n>a_M11\nF\n")
            b.write_text(">b_M1\nAP\nMK")
            out = StringIO()
            collect("M1", [a, b], out)
            self.assertEqual(
                out.getvalue(),
                ">a_M1 annotation\n" + "A" * 60 + "\nGER\n>b_M1\nAP\nMK\n",
            )
            with self.assertRaisesRegex(ValueError, "duplicate"):
                collect("M1", [a, a], StringIO())
            with self.assertRaisesRegex(ValueError, "no records"):
                collect("M2", [a, b], StringIO())

    def test_multiple_marker_assignments_are_excluded(self):
        with TemporaryDirectory() as work:
            folder = Path(work)
            (folder / "input.faa").write_text(">shared\nMAAA\n>unique\nMGG\n")
            (folder / "search.tbl").write_text(
                "shared - M1 - 1e-14 40\nshared - M2 - 1e-20 50\nunique - M3 - 1e-30 65\n"
            )
            subprocess.run(
                [
                    sys.executable,
                    Path(__file__).with_name("extract_markers.py"),
                    "--faa",
                    "input.faa",
                    "--tbl",
                    "search.tbl",
                    "--output",
                    "out.faa",
                    "--sample",
                    "S",
                    "--log",
                    "out.log",
                    "--markers",
                    "M1",
                    "M2",
                    "M3",
                ],
                cwd=folder,
                check=True,
            )
            self.assertEqual((folder / "out.faa").read_text(), ">S_M3 unique\nMGG\n")


if __name__ == "__main__":
    unittest.main()
