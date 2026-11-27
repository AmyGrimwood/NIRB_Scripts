"""Run BAM QC using paths listed in a sample CSV."""

import argparse
import csv
from pathlib import Path

import pysam


def read_bam_files(csv_file: Path) -> list[tuple[str, Path]]:
    """Read sample names and BAM paths from the CSV."""
    samples = []

    with csv_file.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            for sample_type in ("gDNA", "tDNA", "TP1"):
                path = row[sample_type].strip()

                if path:
                    name = f"{row['pseudonym']}_{sample_type}"
                    samples.append((name, Path(path)))

    return samples


def run_bam_qc(name: str, bam: Path, output_dir: Path) -> None:
    """Save flagstat, idxstats and coverage reports for one BAM."""
    if not bam.is_file():
        raise FileNotFoundError(f"BAM not found: {bam}")

    commands = (
        (pysam.samtools.flagstat, "flagstat.txt"),
        (pysam.samtools.idxstats, "idxstats.txt"),
        (pysam.samtools.coverage, "coverage.tsv"),
    )

    for command, suffix in commands:
        output = output_dir / f"{name}.{suffix}"
        print(f"Writing {output}")
        command(str(bam), save_stdout=str(output))


def main() -> None:
    """Read the CSV and run QC for each sample."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv_file", type=Path)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("qc_results"),
    )
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)

    for name, bam in read_bam_files(args.csv_file):
        run_bam_qc(name, bam, args.output_dir)


if __name__ == "__main__":
    main()