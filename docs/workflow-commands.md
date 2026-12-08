# Workflow command reference

[Back to the project overview](../README.md)

Run the examples from the repository root. Replace example paths with your study paths.

## Setup and pixel calibration

### 1. Create the Conda environment on HPC

Run these commands from the repository root on a Linux x86-64 HPC system after loading the site's Conda module or initializing Conda in your shell. The [environment file](../empanada_tem.yml) pins CPU builds for the Empanada workflow.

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
4. Save a JSON object mapping each verified filename token to its pixel size in nm/pixel. The [Trem2 study example](../config/trem2_pixel_sizes_nm.json) preserves the three supplied values for that dataset.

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

Run inside a cluster compute allocation after creating the Conda environment above. Use the checkpoint and matching YAML from [Figshare DOI 10.6084/m9.figshare.35247724](https://doi.org/10.6084/m9.figshare.35247724). Signed-in owners can also use the [Figshare account page](https://figshare.com/account/articles/35247724). The repository includes a [portable copy of the YAML](../MitoNet_TEM_refined_balanced.yaml). Make `MitoNet_TEM_refined_balanced.pth` available in shared storage on HPC and set `MITO_WEIGHTS` to its path.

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
