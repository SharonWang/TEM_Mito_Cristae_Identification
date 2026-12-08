#!/usr/bin/env python3
"""Headless 2D TEM inference with empanada-napari Engine2d (tested against API 1.2.x).

Run with python, NOT `python -m napari`. No QApplication or display is created.
This is a starter workflow; inspect masks and validate models before quantitative use.
"""
import argparse
import csv
import json
import math
import os
import sys
import traceback
from pathlib import Path

# Do not ask the Qt/VisPy stack to initialize a GUI on an HPC login node.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QT_API", "pyside6")

import numpy as np
import tifffile
import yaml
from scipy import ndimage as ndi


def parser():
    """Build the CLI argument parser for model, image, and output settings.

    Returns:
        argparse.ArgumentParser ready to parse the inference options.
    """
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--input", required=True, type=Path, help="Single grayscale TIFF or directory containing TIFFs")
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--mito-config", required=True, type=Path, help="Empanada mitochondrial model YAML")
    p.add_argument("--mito-weights", required=True, type=Path, help="Local TorchScript .pth")
    p.add_argument("--cristae-config", type=Path, help="Optional cristae panoptic model YAML")
    p.add_argument("--cristae-weights", type=Path, help="Optional cristae TorchScript .pth")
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


def load_config(yaml_file, weights_file):
    """Read a model YAML and set the model location to the selected checkpoint.

    Args:
        yaml_file: Path to the Empanada model configuration YAML.
        weights_file: Path to a trusted local TorchScript .pth checkpoint.

    Returns:
        Configuration dictionary with normalized class IDs, the absolute
        checkpoint path, and quantized inference disabled.
    """
    if not yaml_file.is_file():
        raise FileNotFoundError(f"YAML not found: {yaml_file}")
    if not weights_file.is_file():
        raise FileNotFoundError(f"Weights not found: {weights_file}")
    with yaml_file.open(encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError(f"Invalid model YAML: {yaml_file}")
    required = ["labels", "thing_list", "class_names", "norms", "padding_factor"]
    missing = [k for k in required if k not in config]
    if missing:
        raise ValueError(f"Model YAML missing {missing}: {yaml_file}")
    # Override machine-specific paths in shared YAML with a validated HPC-local path.
    config["model"] = str(weights_file.resolve())
    config["model_quantized"] = None
    config["labels"] = [int(k) for k in config["labels"]]
    config["thing_list"] = [int(k) for k in config["thing_list"]]
    config["class_names"] = {int(k): str(v) for k, v in config["class_names"].items()}
    return config


def load_grayscale_tiff(path):
    """Read a single finite grayscale TIFF without changing its bit depth.

    Args:
        path: TIFF path. The image must be 2D with unsigned integer or
            floating-point samples. Floating samples must lie in [0, 255].

    Returns:
        Contiguous NumPy array with the original shape and dtype.
    """
    image = tifffile.imread(path)
    if image.ndim != 2:
        raise ValueError(f"Expected a single 2D grayscale image; got {image.shape}: {path}")
    if image.dtype.kind not in "uif":
        raise ValueError(f"Unsupported image dtype {image.dtype}: {path}")
    if not np.isfinite(image).all():
        raise ValueError(f"Image contains NaN or Inf: {path}")
    # Keep original bit depth. Empanada's Preprocessor scales by dtype maximum.
    if image.dtype.kind == "i":
        raise ValueError(f"Signed integer TIFF is unsupported; convert explicitly to unsigned: {path}")
    if image.dtype.kind == "f" and (np.min(image) < 0 or np.max(image) > 255):
        raise ValueError("Floating TIFF must be in [0,1] or [0,255]; rescale with a documented method first")
    return np.ascontiguousarray(image)


def relabel_mito(panoptic, config, divisor, min_pixels):
    """Split each mitochondrial panoptic ID into 4-connected components.

    Args:
        panoptic: 2D integer array of Empanada panoptic IDs.
        config: Model configuration containing exactly one thing class ID.
        divisor: Positive panoptic divisor used to decode class IDs.
        min_pixels: Minimum retained component area in pixels.

    Returns:
        uint32 mask with contiguous instance IDs starting at 1 and background 0.
    """
    thing_ids = set(config["thing_list"])
    if len(thing_ids) != 1:
        raise ValueError(f"Mito model should have exactly one instance class; got {thing_ids}")
    obj_class = next(iter(thing_ids))
    output = np.zeros(panoptic.shape, dtype=np.uint32)
    index = 0
    structure = ndi.generate_binary_structure(2, 1)
    for value in np.unique(panoptic):
        value = int(value)
        if value <= 0 or (value // divisor) != obj_class:
            continue
        cc, n = ndi.label(panoptic == value, structure=structure)
        if not n:
            continue
        counts = np.bincount(cc.ravel())
        for component in range(1, n + 1):
            if counts[component] < min_pixels:
                continue
            index += 1
            output[cc == component] = index
    return output


def measure_one(image_id, mito, cristae, class_names, cristae_divisor, pixel_size_nm, min_cristae_px):
    """Measure mitochondrial profiles and optional cristae overlap in 2D.

    Args:
        image_id: Image filename or relative path recorded in each row.
        mito: 2D mitochondria instance mask with background 0.
        cristae: Aligned 2D cristae panoptic mask, or None.
        class_names: Mapping of included cristae class IDs to names.
        cristae_divisor: Positive panoptic divisor used to decode cristae classes.
        pixel_size_nm: Nanometres per square pixel side, or None for pixel units.
        min_cristae_px: Minimum overlap pixels per cristae ID within a mitochondrion.

    Returns:
        List of per-instance dictionaries with areas, zero-based bounding
        boxes with exclusive upper bounds, and optional cristae counts and
        fractions. Unavailable calibrated or cristae values are empty strings.
    """
    rows = []
    area_um2_factor = ((pixel_size_nm / 1000.0) ** 2) if pixel_size_nm is not None else None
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


def write_csv(path, rows, headers=None):
    """Write measurement or error dictionaries to a UTF-8 CSV.

    Args:
        path: Output Path whose parent exists. An existing file is replaced.
        rows: Sequence of dictionaries with column names as keys.
        headers: Ordered column names, or None to infer them from the rows.

    Returns:
        None. Writes the header and rows at path.
    """
    if headers is None:
        headers = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=headers, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)



def save_overlay_preview(image, mito, cristae, output_path, *,
                         cristae_divisor=1000, max_side=1800, dpi=150):
    """Save a no-GUI 3-panel PNG; full-resolution segmentation TIFFs are untouched.

    Args:
        image: 2D grayscale TEM array.
        mito: Aligned 2D mitochondrial instance IDs.
        cristae: Aligned 2D cristae panoptic IDs, or None.
        output_path: PNG destination with an existing parent directory.
        cristae_divisor: Panoptic class divisor, default 1000.
        max_side: Maximum display image side in pixels, default 1800.
        dpi: PNG resolution in dots per inch, default 150.

    Returns:
        None. Writes the PNG overlay with mitochondria colored by instance
        and cristae colored by semantic class.
    """
    import matplotlib
    matplotlib.use("Agg", force=True)  # Must precede pyplot import on an HPC.
    import matplotlib.pyplot as plt
    from PIL import Image

    if image.ndim != 2 or mito.shape != image.shape:
        raise ValueError("Image and mitochondrial mask must be aligned 2D arrays")
    if cristae is not None and cristae.shape != image.shape:
        raise ValueError("Cristae mask does not match original image dimensions")
    if max_side <= 0 or dpi <= 0:
        raise ValueError("preview-max-side and preview-dpi must be positive")

    # Downsample only the display copies, NEVER the full-resolution saved masks.
    height, width = image.shape
    scale = min(1.0, max_side / max(height, width))
    if scale < 1.0:
        target = (max(1, round(width * scale)), max(1, round(height * scale)))
        # Normalize the TEM to uint8 for display, retaining its original TIFF on disk.
        low, high = np.percentile(image, [1, 99])
        if high <= low:
            low, high = float(np.min(image)), float(np.max(image))
        if high <= low:
            gray = np.zeros(image.shape, dtype=np.uint8)
        else:
            gray = (np.clip((image.astype(np.float32) - low) / (high - low), 0, 1) * 255).astype(np.uint8)
        tem_view = np.asarray(Image.fromarray(gray).resize(target, Image.Resampling.BILINEAR))
        mito_view = np.asarray(Image.fromarray(mito.astype(np.int32)).resize(target, Image.Resampling.NEAREST))
        cr_view = (np.asarray(Image.fromarray(cristae.astype(np.int32)).resize(target, Image.Resampling.NEAREST))
                   if cristae is not None else None)
    else:
        tem_view, mito_view, cr_view = image, mito, cristae

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    try:
        for ax in axes:
            ax.imshow(tem_view, cmap="gray", interpolation="nearest")
            ax.axis("off")
        axes[0].set_title("Original TEM")
        axes[1].imshow(np.ma.masked_equal(mito_view, 0), cmap="nipy_spectral",
                       alpha=0.45, interpolation="nearest")
        axes[1].set_title(f"Mitochondria (n={len(np.unique(mito)) - int(np.any(mito == 0))})")
        if cr_view is not None:
            cr_classes = np.where(cr_view > 0, cr_view // cristae_divisor, 0)
            axes[2].imshow(np.ma.masked_equal(cr_classes, 0), cmap="tab20",
                           alpha=0.55, interpolation="nearest", vmin=0, vmax=19)
            axes[2].set_title("Cristae predictions (class IDs)")
        else:
            axes[2].set_title("Cristae model not run")
        fig.tight_layout()
        fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
    finally:
        plt.close(fig)


def run_inference(args):
    """Segment one TIFF or a folder of TIFFs with configured Empanada models.

    Args:
        args: Namespace from parser().parse_args(). It supplies input and
            output Paths, mito model YAML and weights, optional paired cristae
            model files, inference and filtering settings, and preview options.
            An optional nm/pixel value applies uniformly to all images.

    Returns:
        0 when all images succeed or are reused, 1 if any image fails.
        Writes per-image instance TIFFs, measurement CSVs and optional PNGs;
        also writes a combined CSV, errors CSV, and run parameters JSON.
        Setup errors, including invalid settings or model paths, raise exceptions.
    """
    if args.pixel_size_nm is not None and (
        not math.isfinite(args.pixel_size_nm) or args.pixel_size_nm <= 0
    ):
        raise ValueError("--pixel-size-nm must be > 0")
    if not math.isfinite(args.downsampling) or args.downsampling <= 0 or args.tile_size < 0:
        raise ValueError("Invalid downsampling/tile size")
    if bool(args.cristae_config) != bool(args.cristae_weights):
        raise ValueError("Provide both --cristae-config and --cristae-weights, or neither")
    if args.mito_label_divisor < 2 or args.cristae_label_divisor < 2:
        raise ValueError("label divisor must be >= 2")
    if args.threads < 1:
        raise ValueError("--threads must be positive")
    input_root = args.input.resolve()
    output_root = args.output.resolve()
    if args.input.is_dir() and (output_root == input_root or input_root in output_root.parents):
        raise ValueError("Output directory must be outside the input image tree")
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
    relative_paths = [
        path.name if args.input.is_file() else path.relative_to(args.input).as_posix()
        for path in paths
    ]
    output_names = [
        Path(name).with_suffix("").as_posix().replace("/", "__")
        for name in relative_paths
    ]
    if len(set(output_names)) != len(output_names):
        raise ValueError("Multiple input TIFFs map to the same output folder")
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
    for index, (path, relative, safe_name) in enumerate(
        zip(paths, relative_paths, output_names), 1
    ):
        out_dir = args.output / safe_name
        if (
            (out_dir / "mitochondria_instances.tif").is_file()
            and (out_dir / "mitochondria_measurements.csv").is_file()
            and not args.overwrite
        ):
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
            if cristae is not None:
                tifffile.imwrite(out_dir / "cristae_panoptic_raw.tif", cristae.astype(np.int32))
                # Mask out only outside mitochondria; retain original panoptic class/instance IDs.
                tifffile.imwrite(out_dir / "cristae_inside_mito.tif",
                                 np.where(mito > 0, cristae, 0).astype(np.int32))
            rows = measure_one(relative, mito, cristae, c_cfg["class_names"] if c_cfg else {},
                               args.cristae_label_divisor, args.pixel_size_nm, args.min_cristae_px)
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


def main(argv=None):
    """Parse inference options and run headless segmentation.

    Args:
        argv: Sequence of CLI argument strings, or None to use process arguments.

    Returns:
        Integer status from run_inference. Invalid CLI syntax exits through argparse.
    """
    return run_inference(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
