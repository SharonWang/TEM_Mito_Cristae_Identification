# TEM Mitochondria and Cristae Identification

Reusable workflows for identifying mitochondria and cristae in transmission electron microscopy (TEM) images and analyzing the resulting measurements.

## Project status

- Pixel calibration, mitochondrial segmentation and refinement, morphometrics, and binary cristae identification are available. Study-specific model validation and downstream R analysis remain separate steps.
- Python and Bash: image processing, mitochondria/cristae identification, and measurement export.
- R: downstream analysis and visualization.
- This README is the function catalog and individual usage guide. Update it whenever functions are added or changed.

## Workflow

| Stage | Purpose | Language | Status |
| --- | --- | --- | --- |
| Input preparation | Assign verified spatial calibration and export a CSV | Python / Fiji | Available |
| Mitochondria identification | Identify mitochondria and export instance masks and measurements | Python / Bash | Available |
| Manual refinement | Review and correct full-resolution mitochondrial masks | Python / browser | Available |
| Morphometrics | Collect review PNGs and measure calibrated mitochondrial profiles | Python / Bash | Available |
| Cristae identification | Segment binary cristae profiles inside refined mitochondrial masks | Python | Available for 13,500× TEM |
| Cristae morphology | Collect review PNGs and measure 2D cristae profiles from saved predictions | Python | Available for 13,500× TEM |
| Optional cristae training | Prepare native-resolution patches, annotate locally, and train a compatible U-Net | Python / browser | Available for 13,500× TEM |
| Measurement and QC | Export measurements and quality-control outputs | Python / Bash | Planned |
| Downstream analysis | Summarize measurements and create figures | R | Planned |

## Setup and pixel calibration

### 1. Create the Conda environment on HPC

Run these commands from the repository root on a Linux x86-64 HPC system after loading the site's Conda module or initializing Conda in your shell. The [environment file](empanada_tem.yml) pins CPU builds for the Empanada workflow.

```bash
conda env create --file empanada_tem.yml
conda activate empanada_tem
python -c 'import torch, torchvision; print(torch.__version__, torchvision.__version__)'
```

The CSV exporter also runs independently with Python 3.8 or later and requires only the standard library.

### 2. Measure pixel size in Fiji

1. Download the Fiji distribution for your graphical workstation, then extract and launch it. Use a folder on D: for this project's Windows setup. [Fiji downloads](https://imagej.net/software/fiji/downloads)
2. Open an original TIFF. If it has trusted spatial metadata, check pixel width, pixel height, and units in **Image → Properties**. Otherwise, draw a straight line over the full scale bar and choose **Analyze → Set Scale**. Enter the bar length in nm and leave **Global** unchecked. The pixel size is the known length in nm divided by the line length in pixels. [Fiji spatial calibration](https://imagej.net/imaging/spatial-calibration)
3. Verify that pixels are square and that each filename token identifies a consistent pixel size for the acquisition and image sampling. Recheck the calibration when binning, export scaling, or acquisition settings differ. The CSV stores one scalar per image.
4. Save a JSON object mapping each verified filename token to its pixel size in nm/pixel. The [Trem2 study example](config/trem2_pixel_sizes_nm.json) preserves the three supplied values for that dataset.

### 3. Export one CSV per group

Run from the repository root. This example assumes the four image folders are siblings of the repository.

```bash
for group in Trem2KO_DP Trem2KO_DN WT_DP WT_DN; do
  python -m python.pixel_calibration "../${group}_TEM" "../${group}_pixel_sizes.csv" \
    --calibrations config/trem2_pixel_sizes_nm.json || break
done
```

- For a new study, pass its TIFF directory, a new output CSV path, and its calibration JSON. Use `--separator _` for filenames with underscore-delimited tokens.
- Each CSV contains `image,pixel_size_nm` with one row per matched TIFF. The command lists unmatched or ambiguous filenames on stderr and preserves existing CSVs.
- Review every reported filename in Fiji and add verified values to the CSV before downstream measurements. If all images need review, the CSV contains only its header.

## Run mitochondrial identification on HPC

Run inside a cluster compute allocation after creating the Conda environment above. Use the checkpoint and matching YAML from [Figshare DOI 10.6084/m9.figshare.35247724](https://doi.org/10.6084/m9.figshare.35247724). Signed-in owners can also use the [Figshare account page](https://figshare.com/account/articles/35247724). The repository includes a [portable copy of the YAML](MitoNet_TEM_refined_balanced.yaml). Make `MitoNet_TEM_refined_balanced.pth` available in shared storage on HPC and set `MITO_WEIGHTS` to its path.

```bash
conda activate empanada_tem
MITO_WEIGHTS=/path/to/MitoNet_TEM_refined_balanced.pth

bash scripts/run_mito_batch.sh MitoNet_TEM_refined_balanced.yaml "$MITO_WEIGHTS" \
  ../Trem2KO_DN_TEM ../MitoNet_TEM_refined_Trem2KO_DN_results \
  ../WT_DP_TEM     ../MitoNet_TEM_refined_WT_DP_results \
  ../Trem2KO_DP_TEM ../MitoNet_TEM_refined_Trem2KO_DP_results \
  ../WT_DN_TEM     ../MitoNet_TEM_refined_WT_DN_results
```

- Pass any number of input/output pairs. Inputs can be single grayscale TIFFs or directories searched recursively. Keep each output directory outside the input tree.
- Defaults are CPU, 1024-pixel tiles, downsampling 2, and four PyTorch threads. Set `DEVICE`, `TILE_SIZE`, `DOWNSAMPLING`, or `THREADS` before the command to override them. Match thread count to your allocation. The supplied Conda file uses CPU builds.
- The launcher disables Albumentations update checks, creates a Numba cache under `TMPDIR` or `/tmp` unless `NUMBA_CACHE_DIR` is set, and stops on the first failed group.
- Review `errors.csv` and the overlay PNGs before using the measurements. Use a fresh output directory when changing models or inference settings. Reruns reuse images that already have a mask and measurements CSV.
- Measurements from the batch command are in pixels. The calibration CSV is separate at this stage. For a single image or a uniformly calibrated batch, the Python command accepts `--pixel-size-nm` to populate physical area. Use `python run_tem_headless_empanada_tem_updated.py --help` for all options.

| Output | Contents |
| --- | --- |
| `<image>/mitochondria_instances.tif` | Full resolution instance labels, with background 0 |
| `<image>/mitochondria_measurements.csv` | One row per detected mitochondrial profile |
| `<image>/TEM_segmentation_overlay.png` | Visual QC preview |
| `all_mitochondria_measurements.csv` | Combined measurements for the input |
| `errors.csv`, `run_parameters.json` | Image failures and run settings |

## Refine mitochondrial masks locally

Copy the original TEM images and their matching HPC result folders to D:. This Bash example assumes MobaXterm and runs from the repository root, with the image and result folders there too. Pass absolute paths if those folders are elsewhere. In PowerShell, use `$PY = 'D:/Programs/napari/envs/napari-0.10.0/envs/empanada_tem/python.exe'` and invoke it with `& $PY`.

```bash
PY="/drives/d/Programs/napari/envs/napari-0.10.0/envs/empanada_tem/python.exe"
"$PY" -c "import sys; print(sys.executable)"
"$PY" -c "import numpy, tifffile, matplotlib, PIL, scipy; print('All packages OK')"

"$PY" refine_mito_browser_4groups.py init \
  --group Trem2KO_DN Trem2KO_DN_TEM MitoNet_TEM_refined_Trem2KO_DN_results \
  --group Trem2KO_DP Trem2KO_DP_TEM MitoNet_TEM_refined_Trem2KO_DP_results \
  --group WT_DN WT_DN_TEM MitoNet_TEM_refined_WT_DN_results \
  --group WT_DP WT_DP_TEM MitoNet_TEM_refined_WT_DP_results \
  --workspace mito_refine_workspace_4groups

"$PY" refine_mito_browser_4groups.py serve --workspace mito_refine_workspace_4groups
```

1. Repeat `--group NAME IMAGE_DIR RESULTS_DIR` for each group. Check the match counts and missing-mask warnings. The manifest stores absolute paths, so keep the referenced folders in place during review.
2. Open [the local editor](http://127.0.0.1:8765/) on the same computer. Select an image, edit the mask, and save its review status before switching. Corrections go under `corrected_masks/` in the workspace. Stop the server with Ctrl+C when finished.
3. Export reviewed masks to a fresh destination. The exporter writes `MitoNet_TEM_manually_refined_<GROUP>_results` folders and an export manifest. Add `--previews` to save QC overlays.

```bash
"$PY" refine_mito_browser_4groups.py export \
  --workspace mito_refine_workspace_4groups \
  --output refined_mito_results --reviewed-only
```

## Upload refinements and measure morphology on HPC

For the four-group study, use the same absolute workspace path for serving and exporting. This exports all images with matched masks, including pending or uncertain entries. Check each group's review status in `mito_refinement_export_manifest.csv` before analysis. A reviewed-only export can leave masks missing when measuring a full original TIFF directory.

```bash
WORKSPACE='D:\Xiaonan\work\projects\Svet\TEM\Jialing_data\mito_refine_workspace_4groups'
"$PY" refine_mito_browser_4groups.py serve --workspace "$WORKSPACE"
# Stop the browser editor with Ctrl+C after saving your edits.
"$PY" refine_mito_browser_4groups.py export \
  --workspace "$WORKSPACE" --output mito_refine_export --previews
```

Upload the entire `mito_refine_export` folder to HPC, preserving its group/image subdirectories. In the examples below, place it next to the original `*_TEM` folders and their `*_pixel_sizes.csv` files.

```bash
conda activate empanada_tem
groups=(Trem2KO_DN Trem2KO_DP WT_DN WT_DP)

bash scripts/run_refined_mito_batch.sh collect - ../mito_refine_export "${groups[@]}"
bash scripts/run_refined_mito_batch.sh measure .. ../mito_refine_export "${groups[@]}"
```

- `collect` copies each group's overlay PNGs into its own `png/` folder and prefixes names with their image folder. Reruns refresh matching copies. Use a fresh export folder for a new review snapshot.
- `measure` reads the original grayscale TIFF, its refined instance mask, and the verified `image,pixel_size_nm` mapping. Use image paths relative to the input folder if TIFF basenames repeat. Measurement mode leaves the masks unchanged and runs without loading PyTorch or Empanada.
- To run a single group with custom paths, use the original command below.

```bash
python run_tem_headless_empanada_tem_morphometrics.py \
  --input ../WT_DP_TEM \
  --output ../mito_refine_export/MitoNet_TEM_manually_refined_WT_DP_results \
  --measure-only --pixel-size-map ../WT_DP_pixel_sizes.csv
```

| Output | Contents |
| --- | --- |
| `<image>/mitochondria_morphometrics.csv` | One row per mitochondrial profile, including shape, raw TEM intensity, and calibrated lengths (µm) and area (µm²) |
| `all_mitochondria_morphometrics.csv` | Combined profile measurements for one group |
| `morphometrics_errors.csv` | Missing masks, unresolved calibrations, or other image failures. The command returns a nonzero status when images fail. |

The geometry uses 2D masks. Feret diameter uses the distance between boundary pixel centers. The metrics follow definitions from E-MitoMetriX where possible, and equivalence to Fiji has not been validated.

## Identify cristae inside refined mitochondria on HPC

Run in a compute allocation with the `empanada_tem` environment active. Set `ROOT` to the study directory and `MODEL` to the trusted `best_cristae_unet.pt` checkpoint from [Figshare DOI 10.6084/m9.figshare.35247724](https://doi.org/10.6084/m9.figshare.35247724). The repository includes the matching architecture and preprocessing from the binary cristae tool bundle. Keep the checkpoint in local or shared model storage.

```bash
conda activate empanada_tem
ROOT=/path/to/study
MODEL=/path/to/Cristae_UNet_binary_v1/best_cristae_unet.pt
groups=(Trem2KO_DN Trem2KO_DP WT_DN WT_DP)
sources=()

for group in "${groups[@]}"; do
  sources+=(--source "$group" "$ROOT/${group}_TEM"
    "$ROOT/mito_refine_export/MitoNet_TEM_manually_refined_${group}_results")
done

python predict_binary_cristae.py "${sources[@]}" \
  --model "$MODEL" --output "$ROOT/Cristae_UNet_binary_ASC_13500_results" \
  --device auto --threads 4 --tile-size 512 --stride 384 \
  --min-cristae-px 3 --review-per-image 12
```

- Pass any number of `--source GROUP TEM_IMAGES REFINED_MITO_RESULTS` triples. The predictor selects TIFFs with a 13,500× filename token and checks for each refined mask before inference.
- Inference uses native image pixels inside each parent mitochondrion. The default minimum parent area is 50 pixels and the minimum cristae component is 3 pixels. The supplied checkpoint uses a saved threshold of 0.60.
- `auto` uses CUDA if available, otherwise CPU. The supplied Conda environment pins CPU builds.
- For physical units, pass `--pixel-size-map` with `group,image,pixel_size_nm` columns. Use relative TIFF paths for duplicate basenames. Use `--pixel-size-nm` only for a verified uniform scale.
- Review the overview and closeup PNGs. Use a fresh output directory when changing models, refined masks, or inference settings.

| Output | Contents |
| --- | --- |
| `Cristae_binary_<GROUP>_13500_results/<image>/cristae_binary.tif` | Native-resolution binary cristae mask with values 0 and 1 |
| `per_mito_cristae.csv`, `all_per_mito_cristae.csv` | Per-image and combined per-mito records with area, occupancy, skeleton length and connected-component count |
| `TEM_binary_cristae_overlay.png`, `review_mito_closeups/` | Overview and up to 12 per-mito QC panels per image by default |
| `prediction_metadata.json`, `run_parameters.json`, `errors.csv` | Image provenance, run settings and image failures |

## Review cristae PNGs and measure morphology on HPC

From the repository root, reuse `ROOT` and the `sources` array from the identification step.

```bash
PREDICTIONS="$ROOT/Cristae_UNet_binary_ASC_13500_results"

python -m python.mito_review_pngs "$PREDICTIONS" \
  --review-dir All_Cristae_PNG_Review --separator '__'

python analyze_binary_cristae_morphology.py "${sources[@]}" \
  --predictions "$PREDICTIONS" \
  --output "$ROOT/Cristae_UNet_binary_ASC_13500_morphology"
```

- The collector copies both overview and closeup PNGs from all groups. It joins relative path components with `__`, preserving group and image names in each filename. It skips the flat review folder on reruns and stops before copying if two source names would collide.
- Review the PNGs before using the morphology tables. Analysis reads existing masks for 13,500× TIFFs and writes to a separate directory. Use `--overwrite` to recompute an existing analysis.
- Physical units use the scale recorded in the prediction CSV when present. Supply `--pixel-size-map` with `group,image,pixel_size_nm` to set scales explicitly, or `--pixel-size-nm` for a verified uniform scale. Without calibration, physical-unit columns are blank.
- For per-mouse summaries, pass `--sample-map` with `group,image,mouse_id`. Use image paths relative to each group’s TEM directory when basenames repeat.

| Output | Contents |
| --- | --- |
| `per_mito_cristae_extended.csv`, `all_per_mito_cristae_extended.csv` | Per-image and combined per-mito records with profile area, occupancy, skeleton lengths, width, spacing, alignment, tortuosity and QC flags |
| `per_image_cristae_summary.csv` | Per-image counts, area-weighted occupancy and densities |
| `per_mouse_cristae_summary.csv` | Optional per-mouse counts and summaries |
| `morphology_errors.csv` | Failed image measurements |

These metrics describe segmented 2D profiles. Width, spacing, branch counts, and tortuosity depend on the quality of those profiles and should be checked against the overlays.

## Train a binary cristae U-Net on 13,500× TEM

Use this workflow when you need a new checkpoint. The model learns manual binary cristae annotations inside one selected mitochondrion per patch. The prepared patches contain the native-resolution TEM and parent mask as the two input channels.

### 1. Prepare annotation patches on HPC

```bash
conda activate empanada_tem
python prepare_cristae_patches.py \
  --source EATE ../EATE_TEM ../mito_refine_export/MitoNet_TEM_manually_refined_EATE_results \
  --source LATE ../LATE_TEM ../mito_refine_export/MitoNet_TEM_manually_refined_LATE_results \
  --workspace ../cristae_binary_workspace_13500 \
  --per-image 8 --patch-size 512 --downsampling 1 --val-fraction 0.2 --seed 2026
```

- Repeat `--source GROUP TEM_IMAGES REFINED_MITO_RESULTS` for other study groups. The command matches 13,500× TIFFs to refined masks and samples up to eight distinct mitochondria per image with these settings.
- For biological sample-level validation, add `--sample-map sample_map.csv` with `group,image,sample_id` columns. Reuse the same ID for all images of the same biological sample, including across groups where applicable. Use relative image paths when basenames repeat. The split keeps each sample entirely in training or validation.
- Without a sample map, the split keeps patches from the same image together. Different images from one mouse can still cross the split, so use this mode to test the workflow.

### 2. Annotate locally and export reviewed patches

Copy the entire workspace to D: and use your local Windows Python environment. From the repository root in MobaXterm, set `WORKSPACE` to the copied folder.

```bash
PY="/drives/d/Programs/napari/envs/napari-0.10.0/envs/empanada_tem/python.exe"
WORKSPACE="../cristae_binary_workspace_13500"
"$PY" annotate_cristae_browser.py --workspace "$WORKSPACE"
# Stop the editor with Ctrl+C after saving your annotations.
"$PY" annotate_cristae_browser.py --workspace "$WORKSPACE" \
  --export ../cristae_binary_dataset_13500
```

Open [the local annotation editor](http://127.0.0.1:8765/). Mark cristae within the highlighted parent mitochondrion, then save each accepted patch as **reviewed**. The export includes reviewed patches only. Review examples from both splits before exporting.

### 3. Train on HPC

Upload the entire dataset export, including `metadata.csv`, then run in a compute allocation. The supplied environment uses CPU PyTorch. For GPU training, use a compatible CUDA-enabled environment and a GPU allocation.

```bash
conda activate empanada_tem
python train_binary_cristae_unet.py \
  --data ../cristae_binary_dataset_13500 --out ../Cristae_UNet_binary_v1 \
  --epochs 50 --patience 12 --batch-size 2 --base-width 16 \
  --device auto --threads 4 --allow-image-split
```

Keep `--allow-image-split` for an exploratory image-level run such as the preparation example above. Omit it when the dataset was prepared with a biological sample map. The trainer checks that actual TIFF triplets match the metadata and that sample IDs do not cross splits.

| Output | Use |
| --- | --- |
| `best_cristae_unet.pt` | Best validation-loss checkpoint with a validation-selected threshold, accepted by `predict_binary_cristae.py --model` |
| `history.csv`, `validation_threshold_sweep.csv` | Review learning curves and the threshold choice |
| `model_info.json` | Record the dataset, sample split and chosen threshold |

Use separate held-out biological samples for a final evaluation. The validation set is already used to select the checkpoint and threshold.

## Function catalog

| Function | Source | Inputs | Returns / files written | Usage |
| --- | --- | --- | --- | --- |
| `export_pixel_sizes` | [Python source](python/pixel_calibration.py) | TIFF directory, new CSV path, token-to-nm/pixel mapping, optional separator | Writes the CSV and returns the calibrated count and unresolved filenames with reasons | [Python example](#export_pixel_sizes) |
| Calibration `main` | [Calibration module](python/pixel_calibration.py) | CLI arguments or process arguments | Writes the CSV, reports review items, and exits with status 0 on export or 2 on input errors | [CLI example](#3-export-one-csv-per-group) |
| Inference `main` | [Inference module](python/mito_inference.py) | CLI arguments or process arguments | Returns the inference status | `main(argv)` |
| `parser` | [Inference module](python/mito_inference.py) | None | Inference argument parser | `parser().parse_args(argv)` |
| `run_inference` | [Inference module](python/mito_inference.py) | Parsed inference options | Writes masks, tables and previews. Returns 0 on success or 1 with image errors | [Python example](#run_inference) |
| `load_config` | [Inference module](python/mito_inference.py) | Model YAML and checkpoint Paths | Model configuration dictionary | `load_config(yaml_path, weights_path)` |
| `load_grayscale_tiff` | [Inference module](python/mito_inference.py) | TIFF path | Validated 2D NumPy array | `image = load_grayscale_tiff(tiff_path)` |
| `relabel_mito` | [Inference module](python/mito_inference.py) | Panoptic mask, model config, ID divisor, minimum area in pixels | Consecutively numbered instance mask | `mito = relabel_mito(panoptic, config, 1000, 50)` |
| `measure_one` | [Inference module](python/mito_inference.py) | Image ID, masks, cristae classes and divisor, pixel size, minimum cristae overlap | Per-mitochondrion measurement dictionaries | `rows = measure_one("image.tif", mito, None, {}, 1000, None, 3)` |
| `write_csv` | [Inference module](python/mito_inference.py) | Output Path, row dictionaries, optional headers | Writes CSV and returns None | `write_csv(csv_path, rows)` |
| `save_overlay_preview` | [Inference module](python/mito_inference.py) | Image, masks, PNG path and optional rendering options | Writes QC PNG and returns None | `save_overlay_preview(image, mito, None, png_path)` |
| `init_workspace` | [Refinement module](python/mito_refinement.py) | Workspace, group triples, optional rebuild | Writes and returns the manifest path | `init_workspace(workspace, groups)` |
| `serve` | [Refinement module](python/mito_refinement.py) | Workspace, optional loopback host and port | Runs the editor and saves corrections on request | `serve(workspace, port=8765)` |
| `export_results` | [Refinement module](python/mito_refinement.py) | Workspace, output directory, review and preview switches | Writes masks and manifest, returns export records | `export_results(workspace, output, reviewed_only=True)` |
| Refinement `main` | [Refinement module](python/mito_refinement.py) | CLI arguments for init, serve, or export | Returns 0 after the command completes | [CLI examples](#refine-mitochondrial-masks-locally) |
| `collect_review_pngs` | [PNG collector](python/mito_review_pngs.py) | Results tree, optional review directory name and separator | Copies PNGs and returns destination paths | `collect_review_pngs(results_dir, review_dir="All_Cristae_PNG_Review", separator="__")` |
| PNG collector `main` | [PNG collector](python/mito_review_pngs.py) | One or more group directories | Prints counts and returns 0 on success | `python -m python.mito_review_pngs RESULTS_DIR` |
| `measure_saved_masks` | [Morphometrics module](python/mito_morphometrics.py) | Original TIFFs, existing results, and calibration | Writes per-image, combined and error CSVs; returns status | `measure_saved_masks(images, results, pixel_size_map=calibration)` |
| `read_pixel_size_map` | [Morphometrics module](python/mito_morphometrics.py) | CSV path | Validated image-to-nm/pixel mapping | `sizes = read_pixel_size_map(calibration)` |
| `image_pixel_size` | [Morphometrics module](python/mito_morphometrics.py) | Image path relative to the input, calibration mapping, optional fallback settings | Scale in nm/pixel | `image_pixel_size("field.tif", sizes)` |
| `feret_endpoints_xy` | [Morphometrics module](python/mito_morphometrics.py) | Boolean mask crop and its row and column offsets | Diameter in pixels and native XY endpoints | `feret_endpoints_xy(crop, y0, x0)` |
| `morphometrics_for_instance` | [Morphometrics module](python/mito_morphometrics.py) | TEM image, boolean mask crop, crop slices, optional scale | One dictionary of shape and intensity statistics | `morphometrics_for_instance(image, crop, slices, 2.0)` |
| Morphometrics `measure_one` | [Morphometrics module](python/mito_morphometrics.py) | Image name and pixels, instance mask, optional cristae data and scale | One measurement row per mitochondrial profile | `measure_one("field.tif", image, labels, None, {}, 1000, 2.0, 3)` |
| Morphometrics `parser`, `run_morphometrics`, `main` | [Morphometrics module](python/mito_morphometrics.py) | CLI options or parsed arguments | Builds the parser or runs the selected mode and returns status | `run_morphometrics(parser().parse_args(argv))` or `main(argv)` |

### Cristae prediction functions

| Module | Functions and individual example calls |
| --- | --- |
| [Prediction](python/cristae_prediction.py) | `parser().parse_args(argv)` parses options. `run_prediction(args)` writes results and returns a status. `main(argv)` runs the validated command. |
| [Prediction](python/cristae_prediction.py) | `starts_for_bbox(y0, y1, height, 512, 384)` chooses tile origins. `predict_one_mito(model, device, gray, labels, mito_id, box, 512, 384)` returns cropped probabilities and the ROI. |
| [Prediction](python/cristae_prediction.py) | `full_preview(gray, labels, binary, png_path)` writes the overview. `closeups(gray, labels, binary, boxes, rows, review_dir)` writes QC panels. `write_csv(csv_path, rows)` writes measurements. |
| [U-Net](python/cristae_unet.py) | `model = model_class()(16)` constructs the architecture. `model(tensor)` returns logits for a two-channel TEM and parent mask input. |
| [Helpers](python/cristae_common.py) | `safe_stem(path, root)` gives the output stem. `list_pairs(images, refined)` matches image and mask paths. `load_pair(image, mask)` reads aligned arrays. `gray_uint8(image_array)` applies training-compatible preprocessing. |
| [Helpers](python/cristae_common.py) | `bbox_for_ids(labels, 50)` yields parent boxes. `filtered_components(binary, 3)` returns a filtered mask and count. `skeleton_length_px(binary)` estimates length in pixels. |
| [Helpers](python/cristae_common.py) | `load_pixel_sizes(csv_path)` loads scale values. `make_preview(gray, mito_mask, cristae_mask)` builds an RGB panel. `write_json(path, metadata)` writes metadata. |

### Cristae training functions

| Module | Individual calls |
| --- | --- |
| [Patch preparation](python/cristae_patch_preparation.py) | `center_crop_start(center, side, total)` gives the crop origin. `read_sample_map(path)` loads sample IDs. `prepare_patches(parser().parse_args(argv))` writes the workspace and returns manifest rows. `main(argv)` runs the command. |
| [Annotation](python/cristae_annotation.py) | `serve(workspace)` opens the editor. `save_annotation(workspace, patch_id, labels, "reviewed")` saves a patch and returns its foreground pixel count. `export(workspace, dataset_dir)` writes the dataset and returns metadata rows. `main(argv)` serves or exports. |
| [Training](python/cristae_training.py) | `Dataset(dataset_dir, "train", augment=True)[index]` loads one triplet as tensors. `check_metadata(dataset_dir, False)` validates the split. `masked_loss(logits, targets, roi)` returns the training loss. `score(model, loader, device)` returns the validation loss and patch scores. |
| [Training](python/cristae_training.py) | `train_model(parser().parse_args(argv))` writes training reports and returns the checkpoint path. `main(argv)` runs the command. |

### Cristae morphology functions

Import these from [`python.cristae_morphology`](python/cristae_morphology.py).

| Task | Individual calls |
| --- | --- |
| Run analysis | `parser().parse_args(argv)` parses arguments. `run_morphology(args)` writes tables and returns status. `main(argv)` validates and runs the command. |
| Measure one mitochondrial crop | `measure_instance(parent, predicted)` returns 2D metrics and sample counts. `add_physical_units(row, nm)` adds calibrated values. |
| Summarize measurements | `summarize_image(rows, group, image, mouse, nm)` returns one image row. `summarize_mouse(images, group, mouse_id)` returns one mouse row. |
| Read metadata | `load_sample_map(path)` returns mouse IDs. `calibration_from_existing(csv_path)` reads a single scale from a prediction table. |
| Measure skeletons | `native_skeleton_length(sk)` returns weighted pixel length. `coords, adjacency, length = make_graph(sk)` builds the graph. `graph_components(adjacency)` returns connected nodes. `_degree_image(coords, degrees, sk.shape)` maps degrees back to the image. |
| Estimate alignment and spacing | `orientations_from_skeleton(sk, degrees_image)` returns axial alignment and sample counts. `spacing_between_components(labels, count)` returns boundary distances and sample count. |
| Summarize finite values and write results | `mean_or_nan(values)`, `median_or_nan(values)`, and `sdev_or_nan(values)` summarize finite values. `write_csv(path, rows, fields)` saves the selected columns. |

### Refinement helpers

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

### `export_pixel_sizes`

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

### `run_inference`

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

## Repository organization

Create the following directories as their first real contents are added; this is the intended layout, not a list of existing files.

```text
TEM_Mito_Cristae_Identification/
├── README.md                 # Workflow, function catalog, and usage
├── AGENTS.md                 # Repository working conventions
├── empanada_tem.yml          # Linux x86-64 CPU Conda environment
├── python/                   # Reusable Python modules, grouped by stage
├── scripts/                  # Bash entry points and orchestration
├── R/                        # Reusable R analysis and plotting functions
├── palettes/                 # User-provided palettes and their metadata
├── config/                   # Reusable configuration templates
├── examples/                 # Minimal examples calling reusable functions
├── tests/                    # Checks appropriate to implemented functionality
└── docs/                     # Detailed methods and supporting guides
```

- Group functions by workflow stage and responsibility.
- Keep reusable functions separate from study-specific configuration and execution.
- Convert supplied scripts into reusable functions; keep entry points thin.
- Document calibration and measurement units explicitly.
- Save supplied palettes with their names, ordered colors, and intended mappings; reference them from plotting functions.
- Document new dependencies and update the catalog and examples with every function change.

## Working directory and version control

| Setting | Value |
| --- | --- |
| Working directory | `D:/Xiaonan/CODEX_projects/TEM_Mito_Cristae_Identification` |
| Repository | `D:/Xiaonan/CODEX_projects/TEM_Mito_Cristae_Identification/TEM_Mito_Cristae_Identification` |
| GitHub | [SharonWang/TEM_Mito_Cristae_Identification](https://github.com/SharonWang/TEM_Mito_Cristae_Identification) |

- Make project changes only inside the D: working directory; do not modify C:.
- Verify each change, create a descriptive commit, and push to the configured remote.
- Never commit private images, credentials, or generated study outputs without an explicit reason and authorization.
