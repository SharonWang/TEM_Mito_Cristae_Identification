"""Collect PNG overlays from a results tree into one folder for review."""

import argparse
import os
import shutil
from pathlib import Path


def collect_review_pngs(results_dir, *, review_dir="png", separator="_"):
    """Copy PNGs from a results tree into a single review subdirectory.

    Args:
        results_dir: Existing results tree to scan recursively.
        review_dir: Name of the immediate review subdirectory, default "png".
        separator: String used to join relative path parts, default "_".

    Returns:
        List of copied destination Paths. The review directory is skipped
        during scans, and name collisions raise ValueError before any copies.
        Existing copies of matching names are refreshed on reruns.
    """
    source = Path(results_dir)
    if not source.is_dir():
        raise FileNotFoundError(f"Results directory not found: {source}")
    if not review_dir or review_dir in {".", ".."} or any(c in review_dir for c in "/\\:"):
        raise ValueError("Review directory must be a single directory name")
    if not separator or any(c in separator for c in "/\\:"):
        raise ValueError("Filename separator must be nonempty and contain no path separators")
    destination = source / review_dir
    copies = {}
    for root, directories, filenames in os.walk(source):
        root = Path(root)
        directories.sort()
        if root == source:
            directories[:] = [name for name in directories
                              if name.casefold() != review_dir.casefold()]
        for filename in sorted(filenames):
            path = root / filename
            if not path.is_file() or path.suffix.lower() != ".png":
                continue
            flat_name = separator.join(path.relative_to(source).parts)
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
        argv: One or more results directories and optional review directory
            name and filename separator, or None to use process arguments.

    Returns:
        0 on success. Prints the number of copied PNGs for each group.
        Invalid syntax or collection errors exit with status 2.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_dir", nargs="+", type=Path)
    parser.add_argument("--review-dir", default="png", help="Review subdirectory name.")
    parser.add_argument("--separator", default="_", help="Join relative filename parts with this string.")
    args = parser.parse_args(argv)
    for directory in args.results_dir:
        try:
            copied = collect_review_pngs(directory, review_dir=args.review_dir,
                                         separator=args.separator)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        print(f"{directory / args.review_dir}: {len(copied)} PNG files copied")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
