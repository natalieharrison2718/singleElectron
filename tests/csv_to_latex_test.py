import tempfile
import unittest
from pathlib import Path

from tools.csv_to_latex import convert


class CSVToLatexTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.csv_path = Path(self.temp.name) / "table.csv"

    def test_escapes_cells_and_keeps_nan_and_all_rows(self):
        self.csv_path.write_text(
            "name,value\ntrack_quality,100% & nan\n", encoding="utf-8"
        )
        output = convert(self.csv_path)
        self.assertIn(r"name & value \\", output)
        self.assertIn(r"track\_quality & 100\% \& nan \\", output)
        self.assertEqual(output.count(r"\\"), 2)

    def test_header_only_and_empty_csv(self):
        self.csv_path.write_text("first,second\n", encoding="utf-8")
        header_only = convert(self.csv_path)
        self.assertIn(r"\begin{tabular}{ll}", header_only)
        self.assertIn(r"first & second \\", header_only)

        self.csv_path.write_text("", encoding="utf-8")
        empty = convert(self.csv_path)
        self.assertIn(r"\begin{tabular}{l}", empty)
        self.assertIn(r"\end{tabular}", empty)

    def test_rejects_ragged_rows(self):
        self.csv_path.write_text("a,b\none\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "expected 2"):
            convert(self.csv_path)


if __name__ == "__main__":
    unittest.main()
