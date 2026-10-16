#!/usr/bin/env python3
"""Convert a CSV file into a compilable LaTeX table using only the standard library."""

import argparse
import csv
import sys
from pathlib import Path


LATEX_ESCAPES = {
    "\\": r"\textbackslash{}",
    "&": r"\&",
    "%": r"\%",
    "$": r"\$",
    "#": r"\#",
    "_": r"\_",
    "{": r"\{",
    "}": r"\}",
    "~": r"\textasciitilde{}",
    "^": r"\textasciicircum{}",
}


def escape_cell(value: str) -> str:
    return "".join(LATEX_ESCAPES.get(character, character) for character in value)


def convert(csv_path: Path) -> str:
    with csv_path.open(newline="", encoding="utf-8") as source:
        rows = list(csv.reader(source))

    if not rows:
        return "\\begin{tabular}{l}\n\\hline\n\\end{tabular}\n"

    width = len(rows[0])
    if width == 0:
        raise ValueError("CSV header has no columns")
    for row_number, row in enumerate(rows[1:], start=2):
        if len(row) != width:
            raise ValueError(
                f"row {row_number} has {len(row)} columns; expected {width}"
            )

    columns = "l" * width
    lines = [f"\\begin{{table}}[ht]", "\\centering", f"\\begin{{tabular}}{{{columns}}}",
             "\\hline"]
    for row_index, row in enumerate(rows):
        lines.append(" & ".join(escape_cell(cell) for cell in row) + r" \\")
        if row_index == 0:
            lines.append("\\hline")
    lines.extend(["\\hline", "\\end{tabular}", "\\end{table}"])
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv_file", type=Path, help="input CSV file")
    parser.add_argument("-o", "--output", type=Path, help="output .tex path (default: stdout)")
    arguments = parser.parse_args()
    try:
        result = convert(arguments.csv_file)
        if arguments.output:
            arguments.output.write_text(result, encoding="utf-8")
        else:
            sys.stdout.write(result)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
