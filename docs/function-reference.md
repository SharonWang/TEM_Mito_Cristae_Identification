# Function catalog

[Back to the project overview](../README.md)

## Downstream plotting in R

Source [R/downstream_plotting.R](../R/downstream_plotting.R) with R 4.1 or later. Plotting and table functions use `ggplot2`, `dplyr`, `tibble`, `readr`, `stringr`, and `scales`. PCA contours and biplots also need `MASS` and `ggrepel` respectively. The optional heatmap uses `ComplexHeatmap` and `circlize`. The R source documents inputs and returns with Roxygen comments.

| Task | Function calls |
| --- | --- |
| Themes, palettes and export | `theme_cell()`, `theme_pca()`, `theme_metric_violin()`, `theme_per_eos()`, `tem_group_palette()`, `tem_loading_palette()`, `scale_group_fill()`, `scale_group_color()`, `save_plot(p, "figure.pdf")` |
| Normalize keys and check joins | `normalize_image(paths)`, `normalize_mouse_id(ids)`, `clean_mouse_id(ids)`, `get_magnification(images)`, `normalize_mag_9(mags)`, `check_unique(data, c("Group", "image_key", "mito_id_key"))` |
| Read measurement tables | `read_mito_data(group, files)`, `read_mito_9(group, files)`, `tem_mito_id_columns()`, `find_input_file(name, directories)` |
| Read and check calibration | `read_pixel_map(group, data_dir)`, `read_pixel_map_9(group, directories)`, `check_calibration_pair(a, b)`, `fill_physical(data, target, source, factor)` |
| Prepare and summarize features | `as_num(x)`, `get_num(data, column)`, `invalid_range(x, lower, upper)`, `calculate_skewness(x)`, `feature_label(feature, labels)`, `prepare_metric_data(feature, mito, cristae)`, `calculate_metric_summaries(prepared)` |
| Plot PCA and UMAP | `plot_pca_loadings(loadings)`, `plot_mito_pca_flowjo(scores, variance_explained)`, `plot_mito_pca_biplot_group_colored(pca, scores)`, `plot_embedding_feature(scores, feature, embedding = "UMAP")` |
| Plot distributions | `plot_metric_violin(feature, mito, cristae, metric_stats = stats)`, `plot_per_eos_violin_9(metric, magnification, per_eos, per_mouse)`, `calculate_metric_stats(feature, group1, group2, mito, cristae)` |
| Compute and plot correlations | `calculate_spearman(data, features)`, `calculate_pair_correlation(data, x, y)`, `make_cross_correlation_matrix(correlations, group)`, `compare_mouse_correlations(x, y, group1, group2, mouse_correlations)`, `save_cor_matrix(mat, "cor.csv")`, `plot_correlation_heatmap(mat, "Spearman heatmap")`, `plot_mito_cristae_relationship(x, y, joint_data, group_correlations)` |

For new groups, pass a named `colors` vector and, if needed, a custom group order. For violin brackets, supply `feature`, `group1`, `group2`, and `p_value` or `FDR` columns matching `stat_type`. Correct p values over your chosen comparison family before plotting. Per-eosinophil plots use mouse summaries when supplied and require explicit opt-in for exploratory cell-level tests.

| Function | Source | Inputs | Returns / files written | Usage |
| --- | --- | --- | --- | --- |
| `export_pixel_sizes` | [Python source](../python/pixel_calibration.py) | TIFF directory, new CSV path, token-to-nm/pixel mapping, optional separator | Writes the CSV and returns the calibrated count and unresolved filenames with reasons | [Python example](#export_pixel_sizes) |
| Calibration `main` | [Calibration module](../python/pixel_calibration.py) | CLI arguments or process arguments | Writes the CSV, reports review items, and exits with status 0 on export or 2 on input errors | [CLI example](workflow-commands.md#3-export-one-csv-per-group) |
| Inference `main` | [Inference module](../python/mito_inference.py) | CLI arguments or process arguments | Returns the inference status | `main(argv)` |
| `parser` | [Inference module](../python/mito_inference.py) | None | Inference argument parser | `parser().parse_args(argv)` |
| `run_inference` | [Inference module](../python/mito_inference.py) | Parsed inference options | Writes masks, tables and previews. Returns 0 on success or 1 with image errors | [Python example](#run_inference) |
| `load_config` | [Inference module](../python/mito_inference.py) | Model YAML and checkpoint Paths | Model configuration dictionary | `load_config(yaml_path, weights_path)` |
| `load_grayscale_tiff` | [Inference module](../python/mito_inference.py) | TIFF path | Validated 2D NumPy array | `image = load_grayscale_tiff(tiff_path)` |
| `relabel_mito` | [Inference module](../python/mito_inference.py) | Panoptic mask, model config, ID divisor, minimum area in pixels | Consecutively numbered instance mask | `mito = relabel_mito(panoptic, config, 1000, 50)` |
| `measure_one` | [Inference module](../python/mito_inference.py) | Image ID, masks, cristae classes and divisor, pixel size, minimum cristae overlap | Per-mitochondrion measurement dictionaries | `rows = measure_one("image.tif", mito, None, {}, 1000, None, 3)` |
| `write_csv` | [Inference module](../python/mito_inference.py) | Output Path, row dictionaries, optional headers | Writes CSV and returns None | `write_csv(csv_path, rows)` |
| `save_overlay_preview` | [Inference module](../python/mito_inference.py) | Image, masks, PNG path and optional rendering options | Writes QC PNG and returns None | `save_overlay_preview(image, mito, None, png_path)` |
| `init_workspace` | [Refinement module](../python/mito_refinement.py) | Workspace, group triples, optional rebuild | Writes and returns the manifest path | `init_workspace(workspace, groups)` |
| `serve` | [Refinement module](../python/mito_refinement.py) | Workspace, optional loopback host and port | Runs the editor and saves corrections on request | `serve(workspace, port=8765)` |
| `export_results` | [Refinement module](../python/mito_refinement.py) | Workspace, output directory, review and preview switches | Writes masks and manifest, returns export records | `export_results(workspace, output, reviewed_only=True)` |
| Refinement `main` | [Refinement module](../python/mito_refinement.py) | CLI arguments for init, serve, or export | Returns 0 after the command completes | [CLI examples](workflow-commands.md#refine-mitochondrial-masks-locally) |
| `collect_review_pngs` | [PNG collector](../python/mito_review_pngs.py) | Results tree, optional review directory name and separator | Copies PNGs and returns destination paths | `collect_review_pngs(results_dir, review_dir="All_Cristae_PNG_Review", separator="__")` |
| PNG collector `main` | [PNG collector](../python/mito_review_pngs.py) | One or more group directories | Prints counts and returns 0 on success | `python -m python.mito_review_pngs RESULTS_DIR` |
| `measure_saved_masks` | [Morphometrics module](../python/mito_morphometrics.py) | Original TIFFs, existing results, and calibration | Writes per-image, combined and error CSVs; returns status | `measure_saved_masks(images, results, pixel_size_map=calibration)` |
| `read_pixel_size_map` | [Morphometrics module](../python/mito_morphometrics.py) | CSV path | Validated image-to-nm/pixel mapping | `sizes = read_pixel_size_map(calibration)` |
| `image_pixel_size` | [Morphometrics module](../python/mito_morphometrics.py) | Image path relative to the input, calibration mapping, optional fallback settings | Scale in nm/pixel | `image_pixel_size("field.tif", sizes)` |
| `feret_endpoints_xy` | [Morphometrics module](../python/mito_morphometrics.py) | Boolean mask crop and its row and column offsets | Diameter in pixels and native XY endpoints | `feret_endpoints_xy(crop, y0, x0)` |
| `morphometrics_for_instance` | [Morphometrics module](../python/mito_morphometrics.py) | TEM image, boolean mask crop, crop slices, optional scale | One dictionary of shape and intensity statistics | `morphometrics_for_instance(image, crop, slices, 2.0)` |
| Morphometrics `measure_one` | [Morphometrics module](../python/mito_morphometrics.py) | Image name and pixels, instance mask, optional cristae data and scale | One measurement row per mitochondrial profile | `measure_one("field.tif", image, labels, None, {}, 1000, 2.0, 3)` |
| Morphometrics `parser`, `run_morphometrics`, `main` | [Morphometrics module](../python/mito_morphometrics.py) | CLI options or parsed arguments | Builds the parser or runs the selected mode and returns status | `run_morphometrics(parser().parse_args(argv))` or `main(argv)` |

## Cristae prediction functions

| Module | Functions and individual example calls |
| --- | --- |
| [Prediction](../python/cristae_prediction.py) | `parser().parse_args(argv)` parses options. `run_prediction(args)` writes results and returns a status. `main(argv)` runs the validated command. |
| [Prediction](../python/cristae_prediction.py) | `starts_for_bbox(y0, y1, height, 512, 384)` chooses tile origins. `predict_one_mito(model, device, gray, labels, mito_id, box, 512, 384)` returns cropped probabilities and the ROI. |
| [Prediction](../python/cristae_prediction.py) | `full_preview(gray, labels, binary, png_path)` writes the overview. `closeups(gray, labels, binary, boxes, rows, review_dir)` writes QC panels. `write_csv(csv_path, rows)` writes measurements. |
| [U-Net](../python/cristae_unet.py) | `model = model_class()(16)` constructs the architecture. `model(tensor)` returns logits for a two-channel TEM and parent mask input. |
| [Helpers](../python/cristae_common.py) | `safe_stem(path, root)` gives the output stem. `list_pairs(images, refined)` matches image and mask paths. `load_pair(image, mask)` reads aligned arrays. `gray_uint8(image_array)` applies training-compatible preprocessing. |
| [Helpers](../python/cristae_common.py) | `bbox_for_ids(labels, 50)` yields parent boxes. `filtered_components(binary, 3)` returns a filtered mask and count. `skeleton_length_px(binary)` estimates length in pixels. |
| [Helpers](../python/cristae_common.py) | `load_pixel_sizes(csv_path)` loads scale values. `make_preview(gray, mito_mask, cristae_mask)` builds an RGB panel. `write_json(path, metadata)` writes metadata. |

## Cristae training functions

| Module | Individual calls |
| --- | --- |
| [Patch preparation](../python/cristae_patch_preparation.py) | `center_crop_start(center, side, total)` gives the crop origin. `read_sample_map(path)` loads sample IDs. `prepare_patches(parser().parse_args(argv))` writes the workspace and returns manifest rows. `main(argv)` runs the command. |
| [Annotation](../python/cristae_annotation.py) | `serve(workspace)` opens the editor. `save_annotation(workspace, patch_id, labels, "reviewed")` saves a patch and returns its foreground pixel count. `export(workspace, dataset_dir)` writes the dataset and returns metadata rows. `main(argv)` serves or exports. |
| [Training](../python/cristae_training.py) | `Dataset(dataset_dir, "train", augment=True)[index]` loads one triplet as tensors. `check_metadata(dataset_dir, False)` validates the split. `masked_loss(logits, targets, roi)` returns the training loss. `score(model, loader, device)` returns the validation loss and patch scores. |
| [Training](../python/cristae_training.py) | `train_model(parser().parse_args(argv))` writes training reports and returns the checkpoint path. `main(argv)` runs the command. |

## Cristae morphology functions

Import these from [`python.cristae_morphology`](../python/cristae_morphology.py).

| Task | Individual calls |
| --- | --- |
| Run analysis | `parser().parse_args(argv)` parses arguments. `run_morphology(args)` writes tables and returns status. `main(argv)` validates and runs the command. |
| Measure one mitochondrial crop | `measure_instance(parent, predicted)` returns 2D metrics and sample counts. `add_physical_units(row, nm)` adds calibrated values. |
| Summarize measurements | `summarize_image(rows, group, image, mouse, nm)` returns one image row. `summarize_mouse(images, group, mouse_id)` returns one mouse row. |
| Read metadata | `load_sample_map(path)` returns mouse IDs. `calibration_from_existing(csv_path)` reads a single scale from a prediction table. |
| Measure skeletons | `native_skeleton_length(sk)` returns weighted pixel length. `coords, adjacency, length = make_graph(sk)` builds the graph. `graph_components(adjacency)` returns connected nodes. `_degree_image(coords, degrees, sk.shape)` maps degrees back to the image. |
| Estimate alignment and spacing | `orientations_from_skeleton(sk, degrees_image)` returns axial alignment and sample counts. `spacing_between_components(labels, count)` returns boundary distances and sample count. |
| Summarize finite values and write results | `mean_or_nan(values)`, `median_or_nan(values)`, and `sdev_or_nan(values)` summarize finite values. `write_csv(path, rows, fields)` saves the selected columns. |

## Refinement helpers

Import these from `python.mito_refinement`. Image coordinates use native pixels.

| Task | Calls |
| --- | --- |
| Resolve groups | `resolve_groups(args)` reads CLI options. `validate_groups(groups)` returns validated, named path triples. |
| Locate images and masks | `safe_stem(image, root)` returns the inference directory name. `corrected_path(ws, item)` gives the correction destination. `mask_source(ws, item)` finds the saved correction or original prediction. |
| Read TIFFs | `load_image(tiff_path)` returns grayscale pixels. `load_mask(mask_path, image.shape)` returns writable uint32 labels. |
| Save review data | `now()` returns a UTC timestamp. `write_json(path, entries)` saves metadata. `atomic_tiff(path, mask)` saves labels. |
| Render overlays | `lo, hi = robust_limits(image)` gets display limits. `preview_crop(image, mask, 0, 0, 1, 500, 500, lo, hi)` returns a viewport. `make_red_preview(image, mask, png_path)` writes a QC PNG. |
| Rasterize Edits | `bounds = bounding_box(points, 8, image.shape)` clips the region. `raster_stroke(points, bounds, 8)` returns a boolean brush footprint. |
| Edit a workspace | `editor = Editor(ws)` opens the manifest. `editor.select(key)` loads an image. `editor.summary()` reports state. `editor.push_undo(bounds)` snapshots a region. `editor.act({"key": key, "mode": "undo"})` applies an operation. `editor.save(key, "reviewed")` saves the correction. |

## `export_pixel_sizes`

```python
import json
from pathlib import Path
from python.pixel_calibration import export_pixel_sizes

calibrations = json.loads(Path("config/trem2_pixel_sizes_nm.json").read_text())
count, needs_review = export_pixel_sizes(
    "../WT_DP_TEM", "../WT_DP_pixel_sizes.csv", calibrations
)
print(count, needs_review)
```

## `run_inference`

Run this from the repository root in the activated HPC Conda environment. Set `MITO_WEIGHTS` as above and export it if calling Python from the shell.

```python
import os
from python.mito_inference import parser, run_inference

argv = [
    "--input", "../WT_DP_TEM",
    "--output", "../MitoNet_TEM_refined_WT_DP_results",
    "--mito-config", "MitoNet_TEM_refined_balanced.yaml",
    "--mito-weights", os.environ["MITO_WEIGHTS"],
    "--device", "cpu", "--tile-size", "1024", "--downsampling", "2", "--threads", "4",
]
status = run_inference(parser().parse_args(argv))
```
