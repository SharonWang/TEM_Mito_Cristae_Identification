"""Collect a group's refinement overlays into one folder for review."""

import argparse
import shutil
from pathlib import Path


def collect_review_pngs(results_dir):
    """Copy PNGs from a refined group into its png subdirectory.

    Args:
        results_dir: Existing group results directory. PNGs at any depth
            are eligible, except those already under its png directory.

    Returns:
        List of copied destination Paths. Nested paths are flattened with
        underscores. Colliding names raise ValueError before any copies.
        Existing copies of matching names are refreshed on reruns.
    """
    source = Path(results_dir)
    if not source.is_dir():
        raise FileNotFoundError(f"Refined results directory not found: {source}")
    destination = source / "png"
    copies = {}
    for path in sorted(source.rglob("*")):
        relative = path.relative_to(source)
        if relative.parts[0].casefold() == "png":
            continue
        if not path.is_file() or path.suffix.lower() != ".png":
            continue
        flat_name = "_".join(relative.parts)
        key = flat_name.casefold()
        if key in copies:
            raise ValueError(f"PNG output name collision: {copies[key][0]} and {path}")
        copies[key] = (path, destination / flat_name)
    destination.mkdir(exist_ok=True)
    for path, target in copies.values():
        shutil.copy2(path, target)
    return [target for _, target in copies.values()]


def main(argv=None):
    """Collect overlays for all group directories passed on the command line.

    Args:
        argv: One or more results directory strings, or None to use process arguments.

    Returns:
        0 on success. Prints the number of copied PNGs for each group.
        Invalid syntax or collection errors exit with status 2.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_dir", nargs="+", type=Path)
    args = parser.parse_args(argv)
    for directory in args.results_dir:
        try:
            copied = collect_review_pngs(directory)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        print(f"{directory.name}: {len(copied)} PNG files copied")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
