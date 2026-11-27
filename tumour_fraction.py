def find_bam_files(directory: Path) -> list[Path]:
    """Find BAM files directly within a directory."""
    if not directory.is_dir():
        raise ValueError(
            "Input directory does not exist or is not a directory: "
            f"{directory}"
        )

    return sorted(
        path
        for path in directory.glob("*")
        if path.is_file() and path.suffix.lower() == ".bam"
    )