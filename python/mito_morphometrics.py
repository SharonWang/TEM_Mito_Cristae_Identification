#!/usr/bin/env python3
"""Empanada 2D TEM segmentation + E-MitoMetriX-style mitochondria morphometrics.

Use --measure-only to quantify saved mitochondria_instances.tif files without loading
PyTorch/Empanada or changing any segmentation masks. No Qt GUI required.

Measurements reproduce the published *definitions* where possible but are NOT a
validated byte-for-byte reproduction of Fiji/EMitoMetrix's metric algorithms.
FFT-corrected texture and cristae orientation are deliberately not approximated.
"""
import argparse
import csv
import json
import sys
import traceback
from collections import Counter
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi

from .mito_inference import (
    load_config, load_grayscale_tiff, relabel_mito, save_overlay_preview, write_csv,
)


def parser():
    """Return the argparse parser for model inference or saved-mask measurement."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--input", required=True, type=Path, help="Single grayscale TIFF or directory containing TIFFs")
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--mito-config", type=Path, help="Empanada mitochondrial model YAML (inference mode only)")
    p.add_argument("--mito-weights", type=Path, help="Local TorchScript .pth (inference mode only)")
    p.add_argument("--cristae-config", type=Path, help="Optional cristae panoptic model YAML")
    p.add_argument("--cristae-weights", type=Path, help="Optional cristae TorchScript .pth")
    p.add_argument("--measure-only", action="store_true",
                   help="Read existing --output/<image>/mitochondria_instances.tif; calculate morphology/texture only; NEVER infer")
    p.add_argument("--pixel-size-map", type=Path,
                   help="Optional CSV with columns image,pixel_size_nm; overrides constant pixel-size-nm and must cover every input image")
    p.add_argument("--device", choices=["cpu", "cuda", "auto"], default="cpu")
    p.add_argument("--pixel-size-nm", type=float, help="Calibrated image pixel size in nanometers")
    p.add_argument("--downsampling", type=float, default=1.0, help="Empanada inference_scale; use 1 initially")
    p.add_argument("--tile-size", type=int, default=0, help="0=whole image, >0=Empanada tiled inference")
    p.add_argument("--mito-label-divisor", type=int, default=1000)
    p.add_argument("--cristae-label-divisor", type=int, default=1000)
    p.add_argument("--mito-confidence", type=float, default=0.5)
    p.add_argument("--cristae-confidence", type=float, default=0.5)
    p.add_argument("--nms-threshold", type=float, default=0.1)
    p.add_argument("--nms-kernel", type=int, default=3)
    p.add_argument("--min-mito-px", type=int, default=50, help="Filter very small mitochondria masks")
    p.add_argument("--min-cristae-px", type=int, default=3, help="Only count cristae segments with >= this many pixels INSIDE a mitochondrion")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--no-preview", action="store_true", help="Disable saving the TEM/mask overlay PNG")
    p.add_argument("--preview-max-side", type=int, default=1800,
                   help="Resize preview panels to this maximum side length to limit memory; masks stay full resolution")
    p.add_argument("--preview-dpi", type=int, default=150, help="Preview PNG resolution")
    return p


def read_pixel_size_map(csv_path):
    """Read an image-to-scale CSV.

    Args:
        csv_path: Path to a CSV with image and pixel_size_nm columns, or None.

    Returns:
        Mapping of normalized image names to positive nm/pixel values, or an
        empty mapping for None. Empty or duplicate CSV entries raise ValueError.
    """
    if csv_path is None:
        return {}
    csv_path = Path(csv_path)
    if not csv_path.is_file():
        raise FileNotFoundError(f"Missing pixel-size map: {csv_path}")
    result = {}
    with csv_path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or not {"image", "pixel_size_nm"}.issubset(reader.fieldnames):
            raise ValueError("Pixel-size CSV needs columns: image,pixel_size_nm")
        for row in reader:
            key = (row["image"] or "").strip().replace("\\", "/")
            if not key:
                raise ValueError("Empty image key in pixel-size CSV")
            try:
                value = float(row["pixel_size_nm"])
            except (TypeError, ValueError) as error:
                raise ValueError(f"Invalid pixel size for {key}: {row['pixel_size_nm']!r}") from error
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f"Invalid pixel size for {key}: {value}")
            if key in result:
                raise ValueError(f"Duplicate image key in pixel-size CSV: {key}")
            result[key] = value
    if not result:
        raise ValueError(f"Pixel-size map has no calibration rows: {csv_path}")
    return result


def image_pixel_size(relative, sizes, default=None, *, allow_basename=True):
    """Resolve the pixel size for one original TIFF.

    Args:
        relative: TIFF path relative to the input directory, using forward slashes.
        sizes: Map of image keys to nm/pixel values.
        default: Uniform nm/pixel scale or None, used when no map is supplied.
        allow_basename: Permit a filename-only fallback when it uniquely identifies the image.

    Returns:
        Pixel size in nm/pixel, or None if no calibration was requested.
    """
    if not sizes:
        return default
    if relative in sizes:
        return sizes[relative]
    basename = Path(relative).name
    if allow_basename and basename in sizes:
        return sizes[basename]
    raise ValueError(f"No unambiguous pixel-size calibration for {relative!r}")


def feret_endpoints_xy(mask, y_offset, x_offset):
    """Calculate the largest distance between convex-hull pixel centers.

    Args:
        mask: Boolean 2D instance crop.
        y_offset: Native pixel row of the crop origin.
        x_offset: Native pixel column of the crop origin.

    Returns:
        Diameter in pixels and two global zero-based (x, y) endpoints.
        An empty mask returns NaNs. The pixel-center method differs from Fiji calipers.
    """
    from scipy.spatial import ConvexHull, QhullError
    from scipy.spatial.distance import pdist

    boundary = mask & ~ndi.binary_erosion(mask, border_value=0)
    coords_yx = np.argwhere(boundary)
    if not len(coords_yx):
        return np.nan, (np.nan, np.nan), (np.nan, np.nan)
    points = coords_yx[:, ::-1].astype(np.float64)  # x,y
    if len(points) >= 3:
        try:
            hull = ConvexHull(points)
            points = points[hull.vertices]
        except QhullError:
            # Perfectly collinear shapes: use the extreme two centers.
            # Avoid allocating O(N^2) distances for a long one-pixel line.
            axis = int(np.argmax(np.ptp(points, axis=0)))
            points = points[[np.argmin(points[:, axis]), np.argmax(points[:, axis])]]
    if len(points) == 1:
        a = b = points[0]
        dist = 0.0
    else:
        ds = pdist(points, metric="euclidean")
        k = int(np.argmax(ds))
        i, j = np.triu_indices(len(points), k=1)
        a, b = points[i[k]], points[j[k]]
        dist = float(ds[k])
    return dist, (float(a[0] + x_offset), float(a[1] + y_offset)), (float(b[0] + x_offset), float(b[1] + y_offset))


def morphometrics_for_instance(image, local_mask, slc, pixel_size_nm):
    """Calculate geometry and original TEM intensity for one instance.

    Args:
        image: Original grayscale TEM array.
        local_mask: Nonempty boolean mask cropped by slc.
        slc: Tuple of row and column slices into image.
        pixel_size_nm: Physical size of a pixel side in nm, or None.

    Returns:
        Dictionary of pixel geometry, raw intensity statistics, border contact,
        and calibrated lengths and area when a scale is given.
    """
    from skimage.measure import regionprops
    from scipy.stats import skew, kurtosis

    props = regionprops(local_mask.astype(np.uint8, copy=False))[0]
    ysl, xsl = slc
    area = int(local_mask.sum())
    perim = float(props.perimeter)     # skimage 4-connected contour estimate
    perim_crofton = float(props.perimeter_crofton)
    convex_area = float(props.area_convex)
    major = float(props.axis_major_length)
    minor = float(props.axis_minor_length)
    feret, a, b = feret_endpoints_xy(local_mask, ysl.start, xsl.start)
    y_cent, x_cent = props.centroid
    y_cent += ysl.start
    x_cent += xsl.start
    vals = image[slc][local_mask].astype(np.float64, copy=False)
    mean = float(vals.mean())
    median = float(np.median(vals))
    sd = float(vals.std(ddof=0))
    nm = pixel_size_nm
    factor = (nm / 1000.0) if nm is not None else None
    circ = (4 * np.pi * area / perim**2) if perim > 0 else np.nan
    roundness = (4 * area / (np.pi * major**2)) if major > 0 else np.nan
    result = {
        # E-MitoMetriX-style naming (area, perimeter and lengths in native pixels).
        "Mito_Area": area,
        "Mito_Perimeter": perim,
        "AreaPerimeter_Ratio": area / perim if perim > 0 else np.nan,
        "PerimeterArea_Ratio": perim / area,  # Included explicitly to avoid ambiguity.
        "Mito_CentroidX": float(x_cent),
        "Mito_CentroidY": float(y_cent),
        "Mito_Circularity": circ,
        "Mito_Roundness": roundness,
        "Mito_Solidity": area / convex_area if convex_area > 0 else np.nan,
        "Mito_AR": major / minor if minor > 0 else np.nan,
        "Mito_Feret_Diameter": feret,
        "Mito_FeretX": a[0],
        "Mito_FeretY": a[1],
        "Mito_Feret_EndX": b[0],
        "Mito_Feret_EndY": b[1],
        "Mito_MajorAxis": major,
        "Mito_MinorAxis": minor,
        "Mito_EquivalentDiameter": float(np.sqrt(4 * area / np.pi)),
        "Mito_Eccentricity": float(props.eccentricity),
        "Mito_PerimeterCrofton": perim_crofton,
        "Mito_MeanInt": mean,
        "Mito_MedianInt": median,
        "Mito_TotalInt": float(vals.sum()),
        "Intensity_SD": sd,
        "Intensity_SD_percent": 100 * sd / mean if mean != 0 else np.nan,
        "Skewness": float(skew(vals, bias=False)) if len(vals) >= 3 and sd > 0 else np.nan,
        "Kurtosis": float(kurtosis(vals, fisher=False, bias=False)) if len(vals) >= 4 and sd > 0 else np.nan,
        "pixel_size_nm": nm if nm is not None else "",
        "Mito_Area_um2": area * factor**2 if factor is not None else "",
        "Mito_Perimeter_um": perim * factor if factor is not None else "",
        "Mito_Feret_Diameter_um": feret * factor if factor is not None else "",
        "Mito_MajorAxis_um": major * factor if factor is not None else "",
        "Mito_MinorAxis_um": minor * factor if factor is not None else "",
        "mito_touches_image_border": bool(
            (ysl.start == 0 and local_mask[0].any())
            or (xsl.start == 0 and local_mask[:, 0].any())
            or (ysl.stop == image.shape[0] and local_mask[-1].any())
            or (xsl.stop == image.shape[1] and local_mask[:, -1].any())
        ),
    }
    return result

def measure_one(image_id, image, mito, cristae, class_names, cristae_divisor, pixel_size_nm, min_cristae_px):
    """Measure individual mitochondrial labels in one TEM image.

    Args:
        image_id: Image name recorded in the output rows.
        image: Original 2D grayscale array.
        mito: Aligned 2D nonnegative integer label mask, background 0.
        cristae: Aligned panoptic mask or None.
        class_names: Mapping of cristae IDs to class names.
        cristae_divisor: Panoptic divisor for decoding cristae class IDs.
        pixel_size_nm: Positive scale in nm/pixel or None.
        min_cristae_px: Minimum overlap area per crista profile in pixels.

    Returns:
        List of measurement dictionaries, one per nonzero mitochondrial ID.
    """
    rows = []
    area_um2_factor = ((pixel_size_nm / 1000.0) ** 2) if pixel_size_nm is not None else None
    if image.shape != mito.shape:
        raise ValueError("TEM image and mitochondrial mask shapes differ")
    if cristae is not None and cristae.shape != mito.shape:
        raise ValueError("Cristae and mitochondrial masks have different shapes")
    objects = ndi.find_objects(mito)
    for i, slc in enumerate(objects, 1):
        if slc is None:
            continue
        local_mito = mito[slc] == i
        area_px = int(local_mito.sum())
        if not area_px:
            continue
        yy, xx = slc
        row = {
            "image": image_id,
            "mito_id": i,
            "mito_area_px": area_px,
            "mito_area_um2": (area_px * area_um2_factor if area_um2_factor is not None else ""),
            "cristae_area_px": "",
            "cristae_area_fraction": "",
            "cristae_profiles_n": "",
            "cristae_profiles_per_um2": "",
            "cristae_profiles_per_1000_mito_px": "",
            "mito_bbox_y0": yy.start,
            "mito_bbox_x0": xx.start,
            "mito_bbox_y1_exclusive": yy.stop,
            "mito_bbox_x1_exclusive": xx.stop,
        }
        row.update(morphometrics_for_instance(image, local_mito, slc, pixel_size_nm))
        if cristae is not None:
            local_cr = cristae[slc]
            # Count only segmentation labels that decode to named foreground classes.
            class_map = local_cr // cristae_divisor
            good = (local_cr > 0) & np.isin(class_map, list(class_names.keys())) & local_mito
            # Only retain crista segments with sufficient overlap inside the mito.
            values, counts = np.unique(local_cr[good], return_counts=True)
            accepted = values[counts >= min_cristae_px]
            selected = good & np.isin(local_cr, accepted)
            c_area = int(selected.sum())
            c_count = len(accepted)
            row.update({
                "cristae_area_px": c_area,
                "cristae_area_fraction": c_area / area_px,
                "cristae_profiles_n": c_count,
                "cristae_profiles_per_um2": (c_count / (area_px * area_um2_factor) if area_um2_factor is not None else ""),
                "cristae_profiles_per_1000_mito_px": c_count / area_px * 1000,
            })
            for cid, name in class_names.items():
                class_values = accepted[(accepted // cristae_divisor) == cid]
                row[f"cristae_class_{cid}_n"] = len(class_values)
                row[f"cristae_class_{cid}_area_px"] = int((selected & (class_map == cid)).sum())
        rows.append(row)
    return rows


def measure_saved_masks(input_path, results_dir, *, pixel_size_map=None, pixel_size_nm=None):
    """Measure existing instance masks without running segmentation.

    Args:
        input_path: Single original grayscale TIFF or directory scanned recursively.
        results_dir: Existing group directory containing each image's saved
            <flattened_stem>/mitochondria_instances.tif.
        pixel_size_map: Optional CSV path with image and pixel_size_nm columns.
            Use relative TIFF paths for repeated basenames in nested folders.
        pixel_size_nm: Optional constant positive scale in nm per pixel.
            Cannot be used together with pixel_size_map.

    Returns:
        0 if all images were measured, 1 if individual images failed.
        Writes per-image and combined morphometrics tables and an error CSV.
        Input masks and images are read only. Invalid setup raises an exception.
    """
    input_path, results_dir = Path(input_path), Path(results_dir)
    if pixel_size_nm is not None:
        if pixel_size_map is not None or not np.isfinite(pixel_size_nm) or pixel_size_nm <= 0:
            raise ValueError("Provide a positive finite pixel size or a pixel-size map")
    sizes = read_pixel_size_map(pixel_size_map)
    paths = [input_path] if input_path.is_file() else sorted(
        path for path in input_path.rglob("*")
        if path.is_file() and path.suffix.lower() in (".tif", ".tiff")
    )
    if not paths:
        raise FileNotFoundError(f"No original TIFFs found in {input_path}")
    if not results_dir.is_dir():
        raise FileNotFoundError(f"Existing results directory not found: {results_dir}")

    relatives = [path.name if input_path.is_file() else path.relative_to(input_path).as_posix()
                 for path in paths]
    stems = [Path(name).with_suffix("").as_posix().replace("/", "__") for name in relatives]
    if len({stem.casefold() for stem in stems}) != len(stems):
        raise ValueError("Multiple input TIFFs map to the same results folder")
    basename_counts = Counter(path.name.casefold() for path in paths)
    all_rows, errors = [], []
    for index, (path, relative, stem) in enumerate(zip(paths, relatives, stems), 1):
        folder = results_dir / stem
        mask_path = folder / "mitochondria_instances.tif"
        try:
            if not mask_path.is_file():
                raise FileNotFoundError(f"Saved mitochondrial instance mask missing: {mask_path}")
            size = image_pixel_size(
                relative, sizes, pixel_size_nm,
                allow_basename=basename_counts[path.name.casefold()] == 1,
            )
            original = load_grayscale_tiff(path)
            labels = tifffile.imread(mask_path)
            if labels.ndim != 2 or labels.shape != original.shape:
                raise ValueError(f"Mask shape mismatch: {labels.shape} vs {original.shape}")
            if labels.dtype.kind not in "ui" or (labels < 0).any():
                raise ValueError(f"Mask must contain nonnegative integer IDs: {mask_path}")
            rows = measure_one(relative, original, labels, None, {}, 1000, size, 3)
            write_csv(folder / "mitochondria_morphometrics.csv", rows,
                      headers=list(rows[0]) if rows else ["image", "mito_id"])
            all_rows.extend(rows)
            print(f"[{index}/{len(paths)}] {relative}: {len(rows)} mitochondria", flush=True)
        except Exception as error:
            print(f"ERROR [{index}/{len(paths)}] {relative}: {error}", file=sys.stderr, flush=True)
            errors.append({"image": relative, "error": repr(error)})
    write_csv(results_dir / "all_mitochondria_morphometrics.csv", all_rows,
              headers=list(all_rows[0]) if all_rows else ["image", "mito_id"])
    write_csv(results_dir / "morphometrics_errors.csv", errors, headers=["image", "error"])
    print(f"Measurement complete: {len(all_rows)} mitochondria, {len(errors)} failed images")
    return int(bool(errors))


def main(argv=None):
    """Parse CLI options and run the requested mode.

    Args:
        argv: CLI argument strings, or None to use process arguments.

    Returns:
        Integer process status from run_morphometrics.
    """
    args = parser().parse_args(argv)
    return run_morphometrics(args)


def run_morphometrics(args):
    """Run saved-mask measurement or optional model inference.

    Args:
        args: Namespace from parser(), with image and result paths, calibration,
            measurement mode, and optional model and inference settings.

    Returns:
        0 on success, 1 if an image fails. Writes CSVs, plus model outputs in inference mode.
    """
    if args.pixel_size_nm is not None and (not np.isfinite(args.pixel_size_nm) or args.pixel_size_nm <= 0):
        raise ValueError("--pixel-size-nm must be positive and finite")
    if args.pixel_size_nm is not None and args.pixel_size_map is not None:
        raise ValueError("Use either --pixel-size-nm or --pixel-size-map, not both")
    if args.downsampling <= 0 or args.tile_size < 0:
        raise ValueError("Invalid downsampling/tile size")
    if bool(args.cristae_config) != bool(args.cristae_weights):
        raise ValueError("Provide both --cristae-config and --cristae-weights, or neither")
    if args.mito_label_divisor < 2 or args.cristae_label_divisor < 2:
        raise ValueError("label divisor must be >= 2")
    if args.measure_only:
        return measure_saved_masks(
            args.input, args.output, pixel_size_map=args.pixel_size_map,
            pixel_size_nm=args.pixel_size_nm,
        )
    sizes = read_pixel_size_map(args.pixel_size_map)
    if not args.mito_config or not args.mito_weights:
        raise ValueError("Inference mode needs both --mito-config and --mito-weights; --measure-only needs neither")
    import torch
    torch.set_num_threads(args.threads)
    from empanada_napari.inference import Engine2d  # Import only; no Qt window created.
    use_gpu = (args.device == "cuda" or (args.device == "auto" and torch.cuda.is_available()))
    if args.device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA requested but torch.cuda.is_available() is False")
    m_cfg = load_config(args.mito_config, args.mito_weights)
    c_cfg = load_config(args.cristae_config, args.cristae_weights) if args.cristae_config else None
    if args.input.is_file():
        paths = [args.input]
    else:
        paths = sorted(x for x in args.input.rglob("*") if x.is_file() and x.suffix.lower() in (".tif", ".tiff"))
    if not paths:
        raise FileNotFoundError(f"No TIFF images found at {args.input}")
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "run_parameters.json").open("w") as fp:
        json.dump({**{k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
                   "torch_version": torch.__version__,
                   "cristae_classes": c_cfg["class_names"] if c_cfg else None}, fp, indent=2)

    print("Loading mitochondrial model...", flush=True)
    mito_engine = Engine2d(m_cfg, inference_scale=args.downsampling,
                           label_divisor=args.mito_label_divisor,
                           nms_threshold=args.nms_threshold, nms_kernel=args.nms_kernel,
                           confidence_thr=args.mito_confidence, semantic_only=False,
                           fine_boundaries=False, tile_size=args.tile_size,
                           use_gpu=use_gpu, use_quantized=False)
    cristae_engine = None
    if c_cfg:
        print("Loading cristae model...", flush=True)
        cristae_engine = Engine2d(c_cfg, inference_scale=args.downsampling,
                                  label_divisor=args.cristae_label_divisor,
                                  nms_threshold=args.nms_threshold, nms_kernel=args.nms_kernel,
                                  confidence_thr=args.cristae_confidence, semantic_only=False,
                                  fine_boundaries=False, tile_size=args.tile_size,
                                  use_gpu=use_gpu, use_quantized=False)
    all_rows = []
    error_rows = []
    for index, path in enumerate(paths, 1):
        relative = path.name if args.input.is_file() else path.relative_to(args.input).as_posix()
        safe_name = Path(relative).with_suffix("").as_posix().replace("/", "__")
        out_dir = args.output / safe_name
        if out_dir.exists() and (out_dir / "mitochondria_instances.tif").exists() and not args.overwrite:
            print(f"[{index}/{len(paths)}] SKIP existing inference: {relative}", flush=True)
            existing_csv = out_dir / "mitochondria_measurements.csv"
            if existing_csv.is_file():
                with existing_csv.open(newline="", encoding="utf-8") as stream:
                    all_rows.extend(csv.DictReader(stream))
            preview_path = out_dir / "TEM_segmentation_overlay.png"
            if not args.no_preview and not preview_path.exists():
                try:
                    image = load_grayscale_tiff(path)
                    mito = tifffile.imread(out_dir / "mitochondria_instances.tif")
                    cr_path = out_dir / "cristae_inside_mito.tif"
                    cristae = tifffile.imread(cr_path) if cr_path.exists() else None
                    save_overlay_preview(image, mito, cristae, preview_path,
                                         cristae_divisor=args.cristae_label_divisor,
                                         max_side=args.preview_max_side, dpi=args.preview_dpi)
                    print(f"  Preview saved: {preview_path}", flush=True)
                except Exception as exc:
                    print(f"ERROR generating preview for {relative}: {exc}", file=sys.stderr, flush=True)
                    traceback.print_exc()
                    error_rows.append({"image": relative, "error": f"preview: {exc!r}"})
            continue
        out_dir.mkdir(parents=True, exist_ok=True)
        try:
            print(f"[{index}/{len(paths)}] {relative}", flush=True)
            image = load_grayscale_tiff(path)
            with torch.inference_mode():
                mito_pan = mito_engine.infer(image)
                mito = relabel_mito(mito_pan, m_cfg, args.mito_label_divisor, args.min_mito_px)
                cristae = cristae_engine.infer(image) if cristae_engine is not None else None
            if mito.shape != image.shape or (cristae is not None and cristae.shape != image.shape):
                raise RuntimeError(f"Output shape mismatch for {relative}")
            tifffile.imwrite(out_dir / "mitochondria_instances.tif", mito)
            tifffile.imwrite(out_dir / "mitochondria_panoptic_raw.tif", mito_pan.astype(np.int32))
            if cristae is not None:
                tifffile.imwrite(out_dir / "cristae_panoptic_raw.tif", cristae.astype(np.int32))
                # Mask out only outside mitochondria; retain original panoptic class/instance IDs.
                tifffile.imwrite(out_dir / "cristae_inside_mito.tif",
                                 np.where(mito > 0, cristae, 0).astype(np.int32))
            ps = image_pixel_size(relative, sizes, args.pixel_size_nm)
            rows = measure_one(relative, image, mito, cristae, c_cfg["class_names"] if c_cfg else {},
                               args.cristae_label_divisor, ps, args.min_cristae_px)
            all_rows.extend(rows)
            write_csv(out_dir / "mitochondria_measurements.csv", rows, headers=list(rows[0]) if rows else ["image", "mito_id"])
            if not args.no_preview:
                preview_path = out_dir / "TEM_segmentation_overlay.png"
                save_overlay_preview(image, mito, cristae, preview_path,
                                     cristae_divisor=args.cristae_label_divisor,
                                     max_side=args.preview_max_side, dpi=args.preview_dpi)
                print(f"  Preview saved: {preview_path}", flush=True)
            print(f"  mitochondria: {len(rows)}, cristae: {'yes' if cristae is not None else 'no'}", flush=True)
        except Exception as exc:
            print(f"ERROR for {relative}: {exc}", file=sys.stderr, flush=True)
            traceback.print_exc()
            error_rows.append({"image": relative, "error": repr(exc)})
    write_csv(args.output / "all_mitochondria_measurements.csv", all_rows,
              headers=list(all_rows[0]) if all_rows else ["image", "mito_id"])
    write_csv(args.output / "errors.csv", error_rows, headers=["image", "error"])
    print(f"Done. {len(all_rows)} mitochondria measured; {len(error_rows)} failed images.")
    return int(bool(error_rows))


if __name__ == "__main__":
    raise SystemExit(main())
