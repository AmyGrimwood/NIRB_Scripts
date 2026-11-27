#!/usr/bin/env python3
"""Extract tumour-fraction estimates from ichorCNA .params.txt files."""

import argparse
import csv
import math
from pathlib import Path


def _normalise_header(header: str) -> str:
    return "".join(character.lower() for character in header if character.isalnum())


def read_params_file(path: Path, source_file: str) -> list[dict[str, str | float]]:
    with path.open(encoding="utf-8-sig", newline="") as params_file:
        table_lines = []
        for line in params_file:
            if not line.strip():
                break
            table_lines.append(line)

    if not table_lines:
        raise ValueError(f"{path}: file is empty")

    reader = csv.DictReader(table_lines, delimiter="\t")
    if reader.fieldnames is None:
        raise ValueError(f"{path}: missing table header")

    columns = {_normalise_header(name): name for name in reader.fieldnames}
    sample_column = columns.get("sample")
    fraction_column = columns.get("tumorfraction") or columns.get("tumourfraction")
    if sample_column is None or fraction_column is None:
        raise ValueError(
            f"{path}: expected 'Sample' and 'Tumor Fraction' columns in the first table"
        )

    records = []
    for line_number, row in enumerate(reader, start=2):
        sample = (row.get(sample_column) or "").strip()
        fraction_text = (row.get(fraction_column) or "").strip()
        if not sample or not fraction_text:
            raise ValueError(
                f"{path}: missing sample or tumour fraction on table row {line_number}"
            )

        try:
            fraction = float(fraction_text)
        except ValueError as error:
            raise ValueError(
                f"{path}: invalid tumour fraction {fraction_text!r} on table row {line_number}"
            ) from error

        if not math.isfinite(fraction) or not 0 <= fraction <= 1:
            raise ValueError(
                f"{path}: tumour fraction must be between 0 and 1 on table row {line_number}"
            )

        records.append(
            {
                "sample": sample,
                "tumour_fraction": fraction,
                "source_file": source_file,
            }
        )

    if not records:
        raise ValueError(f"{path}: no sample estimates found in the first table")
    return records


def collect_params_files(input_path: Path) -> tuple[list[Path], Path | None]:
    if input_path.is_file():
        return [input_path], None
    if input_path.is_dir():
        return sorted(input_path.rglob("*.params.txt")), input_path
    raise ValueError(f"input path does not exist or is not accessible: {input_path}")


def extract_estimates(input_path: Path) -> list[dict[str, str | float]]:
    params_files, input_directory = collect_params_files(input_path)
    if not params_files:
        raise ValueError(f"no .params.txt files found under {input_path}")

    records = []
    for path in params_files:
        source_file = (
            path.relative_to(input_directory).as_posix()
            if input_directory is not None
            else path.name
        )
        records.extend(read_params_file(path, source_file))
    return records


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Extract tumour-fraction estimates from ichorCNA parameter files."
    )
    parser.add_argument(
        "--input",
        type=Path,
        required=True,
        help="An ichorCNA .params.txt file or a directory containing such files.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("ichorcna_tumour_fractions.csv"),
        help="Output CSV path (default: ichorcna_tumour_fractions.csv).",
    )
    args = parser.parse_args()

    try:
        params_files, _ = collect_params_files(args.input)
        records = extract_estimates(args.input)
    except (OSError, ValueError) as error:
        parser.error(str(error))

    if args.output.resolve() in {path.resolve() for path in params_files}:
        parser.error("output path must not overwrite an ichorCNA input file")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as output_file:
        writer = csv.DictWriter(
            output_file,
            fieldnames=["sample", "tumour_fraction", "source_file"],
        )
        writer.writeheader()
        writer.writerows(records)

    print(f"Wrote {len(records)} tumour-fraction estimate(s) to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
