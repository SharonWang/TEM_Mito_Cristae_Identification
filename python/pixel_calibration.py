"""Export TEM pixel sizes from filename tokens and study calibration values."""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path
from typing import Mapping, Optional, Sequence, Union


def export_pixel_sizes(
    image_dir: Union[str, Path],
    output_csv: Union[str, Path],
    calibrations: Mapping[str, float],
    *,
    separator: str = "-",
) -> tuple[int, dict[str, str]]:
    """Create a pixel-size CSV for one directory of TEM images.

    Args:
        image_dir: Directory containing TIFFs. Only immediate files with a
            .tif or .tiff extension are inspected, regardless of case.
        output_csv: New CSV path in an existing directory. An existing file
            raises FileExistsError, preserving any manually edited values.
        calibrations: Nonempty mapping from exact filename tokens to finite,
            positive pixel sizes in nanometres per pixel. Use values verified
            for the acquisition and pixel sampling of these images.
        separator: Literal string used to split the filename stem. Defaults
            to a hyphen. Tokens must be nonempty and exclude this separator.

    Returns:
        Number of calibrated images and a mapping from unresolved filenames
        to reasons. Writes a UTF-8 CSV with columns image and pixel_size_nm,
        sorted by filename. Only images with exactly one distinct matching
        token are written. A folder containing TIFFs but no matches produces
        a header-only CSV.

    Raises:
        ValueError: The calibration settings are invalid or no TIFFs exist.
        OSError: The input folder cannot be read or the CSV cannot be created.
    """
    if not separator or not isinstance(calibrations, Mapping) or not calibrations:
        raise ValueError("Supply a nonempty separator and calibration mapping.")
    for token, size in calibrations.items():
        if not isinstance(token, str) or not token or separator in token:
            raise ValueError(f"Invalid calibration token: {token!r}")
        if type(size) not in (int, float) or not math.isfinite(size) or size <= 0:
            raise ValueError(f"Pixel size for {token!r} must be finite and positive.")

    images = sorted(
        (path for path in Path(image_dir).iterdir()
         if path.is_file() and path.suffix.lower() in {".tif", ".tiff"}),
        key=lambda path: path.name,
    )
    if not images:
        raise ValueError(f"No TIFF images found in {image_dir}.")

    rows = []
    unresolved = {}
    for path in images:
        matches = calibrations.keys() & set(path.stem.split(separator))
        if len(matches) == 1:
            rows.append((path.name, calibrations[next(iter(matches))]))
        else:
            unresolved[path.name] = (
                "multiple matching tokens" if matches else "no matching token"
            )

    with Path(output_csv).open("x", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("image", "pixel_size_nm"))
        writer.writerows(rows)
    return len(rows), unresolved


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the calibration command and print a summary and review list.

    Args:
        argv: Command arguments without the program name, or None to read
            them from the process. Includes the image directory, output CSV,
            required calibration JSON and optional filename separator.

    Returns:
        0 after export, including when some images require review. Prints
        unresolved filenames and reasons to stderr. Argument or input errors
        raise SystemExit with status 2 through argparse.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image_dir", type=Path, help="Directory of TIFF images.")
    parser.add_argument("output_csv", type=Path, help="Path to a new CSV.")
    parser.add_argument(
        "--calibrations", type=Path, required=True,
        help="JSON object mapping filename tokens to nm per pixel.",
    )
    parser.add_argument("--separator", default="-", help="Filename token separator.")
    args = parser.parse_args(argv)

    try:
        calibrations = json.loads(args.calibrations.read_text(encoding="utf-8-sig"))
        count, unresolved = export_pixel_sizes(
            args.image_dir, args.output_csv, calibrations, separator=args.separator,
        )
    except (OSError, ValueError) as error:
        parser.error(str(error))

    print(f"{count} calibrated image(s). Saved: {args.output_csv}")
    if unresolved:
        print(f"{len(unresolved)} image(s) require manual calibration:", file=sys.stderr)
        for name, reason in unresolved.items():
            print(f"  {name}: {reason}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
