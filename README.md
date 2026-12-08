# TEM Mitochondria and Cristae Identification

A reusable workflow for identifying mitochondria in transmission electron microscopy (TEM) images, refining their masks, and measuring mitochondrial shape and cristae profiles.

## Environment setup

| Where | Setup |
| --- | --- |
| **HPC** | Load Conda for your cluster, then create the Linux x86-64 CPU environment from [empanada_tem.yml](empanada_tem.yml). Run inference, measurement, and training inside a compute allocation. |
| **Local workstation** | Use Fiji to verify image scale and a local browser to refine or annotate masks. The browser tools use Python with NumPy, tifffile, Pillow, and SciPy. See [Fiji setup](docs/workflow-commands.md#2-measure-pixel-size-in-fiji) and the [Windows Python example](docs/workflow-commands.md#refine-mitochondrial-masks-locally). |
| **Model files** | Keep the MitoNet and cristae checkpoints in HPC model storage. Their source is [Figshare DOI 10.6084/m9.figshare.35247724](https://doi.org/10.6084/m9.figshare.35247724). A portable [MitoNet YAML](MitoNet_TEM_refined_balanced.yaml) is in this repository. |

Run from the repository root on HPC.

```bash
conda env create --file empanada_tem.yml
conda activate empanada_tem
python -c 'import torch, torchvision; print(torch.__version__, torchvision.__version__)'
```

Create the environment once and activate it for each new HPC session. Use a compatible CUDA environment and a GPU allocation for GPU inference or training.

## Introduction figures

Click a figure to view it at full size.

| Per-eosinophil mitochondrial summaries | Mitochondrial morphology | Cristae structure |
| :---: | :---: | :---: |
| [![Mitochondrial counts, density and area per eosinophil section](docs/figures/eosinophil-mitochondrial-summary.png)](docs/figures/eosinophil-mitochondrial-summary.png) | [![Mitochondrial shape, size and grayscale intensity](docs/figures/mitochondrial-morphology.png)](docs/figures/mitochondrial-morphology.png) | [![Cristae coverage, spacing, alignment and branching](docs/figures/cristae-structure.png)](docs/figures/cristae-structure.png) |

The figures illustrate measurement concepts. The current scripts export **2D profile measurements**. Per-eosinophil plotting uses cell-level summaries supplied by the user, which require eosinophil boundaries and assignment of profiles to cells. See the [measurement conventions](docs/workflow-commands.md#upload-refinements-and-measure-morphology-on-hpc) for details such as how the script calculates Feret diameter.

## Workflow at a glance

| Stage | Main result |
| --- | --- |
| [1. Mitochondrial identification](#1-mitochondrial-identification) | Refined mitochondrial instance TIFFs |
| [2. Mitochondrial analysis](#2-mitochondrial-analysis) | Calibrated mitochondrial morphology CSVs |
| [3. Cristae identification](#3-cristae-identification) | Binary cristae TIFFs within parent mitochondria |
| [4. Cristae analysis](#4-cristae-analysis) | Extended cristae measurements and summaries |
| [5. Cristae model training](#5-cristae-model-training) | Optional new U-Net checkpoint for stage 3 |
| [6. Downstream plotting](#6-downstream-plotting) | R figures and descriptive summaries |

## 1. Mitochondrial identification

```mermaid
flowchart LR
    images["Original TEM TIFFs"] --> infer["HPC: MitoNet inference"]
    infer --> masks["Instance masks and QC overlays"]
    masks --> review["Local: review and refine"]
    review --> refined["Export refined masks to HPC"]
```

1. **HPC:** Run MitoNet with the TEM TIFFs, model YAML, and checkpoint. [Batch command and settings](docs/workflow-commands.md#run-mitochondrial-identification-on-hpc)
2. **Local:** Copy the original TIFFs and matching result folders to the workstation. Initialize the review workspace, open the editor, and save each correction and review status. [Browser refinement commands](docs/workflow-commands.md#refine-mitochondrial-masks-locally)
3. **Local → HPC:** Export the refined masks and upload the entire export tree. Keep the group and image hierarchy for stages 2 and 3. [Export and transfer commands](docs/workflow-commands.md#upload-refinements-and-measure-morphology-on-hpc)

**Handoff:** `mito_refine_export/MitoNet_TEM_manually_refined_<GROUP>_results/<image>/mitochondria_instances.tif`.

## 2. Mitochondrial analysis

```mermaid
flowchart LR
    fiji["Fiji: verify pixel size"] --> scales["Pixel-size CSV per group"]
    scales --> measure["HPC: measure saved masks"]
    masks["Original TIFFs and refined masks"] --> measure
    measure --> tables["Mitochondrial morphology tables"]
```

1. **Local:** Verify spatial scale in Fiji and export `image,pixel_size_nm` for each group. Resolve ambiguous or missing scales before analysis. [Calibration and CSV commands](docs/workflow-commands.md#2-measure-pixel-size-in-fiji)
2. **HPC:** Optionally collect the refinement overlays into each group’s `png/` folder. Measure the saved masks with the original TIFFs and matching calibration CSV. [Batch and single-group commands](docs/workflow-commands.md#upload-refinements-and-measure-morphology-on-hpc)
3. Check `morphometrics_errors.csv`. Use the per-image `mitochondria_morphometrics.csv` files or the group-level `all_mitochondria_morphometrics.csv` for shape, size, and intensity measurements.

## 3. Cristae identification

```mermaid
flowchart LR
    images["13,500× TEM TIFFs"] --> infer["HPC: tiled binary U-Net"]
    masks["Refined parent masks"] --> infer
    model["Pretrained or newly trained checkpoint"] --> infer
    infer --> outputs["Binary masks, tables, and overlays"]
```

1. **HPC:** Pair each group’s 13,500× TEM TIFFs with its refined masks. Supply `best_cristae_unet.pt` and a fresh results directory. [Prediction command and settings](docs/workflow-commands.md#identify-cristae-inside-refined-mitochondria-on-hpc)
2. Predict at native pixel resolution within each parent mitochondrion. Supply a group/image pixel-size CSV for physical units in the prediction tables.
3. Check `errors.csv` and inspect the overlay and closeup PNGs. Keep the entire `Cristae_UNet_binary_ASC_13500_results/` tree, including `cristae_binary.tif` and prediction CSVs, for stage 4.

## 4. Cristae analysis

```mermaid
flowchart LR
    results["Saved prediction results"] --> review["Collect and review PNGs"]
    review --> measure["HPC: measure 2D profiles"]
    masks["Original TIFFs and refined masks"] --> measure
    measure --> tables["Per-mito, per-image, and optional mouse tables"]
```

1. **HPC:** Collect overviews and closeups into `All_Cristae_PNG_Review` and inspect the predictions. Flattened filenames retain the source group and image names.
2. Measure morphology from the binary predictions and matched originals and refined masks. Use a separate output directory. Supply a calibration map when scales are absent from prediction and a sample map for per-mouse summaries. [PNG collection and morphology commands](docs/workflow-commands.md#review-cristae-pngs-and-measure-morphology-on-hpc)
3. Check `morphology_errors.csv` and the QC flags. Use `all_per_mito_cristae_extended.csv`, `per_image_cristae_summary.csv`, and the optional `per_mouse_cristae_summary.csv`.

## 5. Cristae model training

Use this separate workflow to train a new checkpoint. The supplied checkpoint lets you run stage 3 directly.

```mermaid
flowchart LR
    inputs["13,500× TEM and refined masks"] --> patches["HPC: prepare native-resolution patches"]
    patches --> annotate["Local: annotate and export reviewed patches"]
    annotate --> train["HPC: train and tune threshold on validation"]
    train --> checkpoint["U-Net checkpoint for stage 3"]
```

1. **HPC:** Prepare native-resolution TEM and parent-mask patches. Use biological sample IDs to keep all images from each sample in the same split. [EATE/LATE patch preparation](docs/workflow-commands.md#1-prepare-annotation-patches-on-hpc)
2. **Local:** Annotate cristae in the browser and export reviewed patches from both splits. Upload the complete export, including `metadata.csv`, to the cluster. [Annotation and export commands](docs/workflow-commands.md#2-annotate-locally-and-export-reviewed-patches)
3. **HPC:** Train the two-channel U-Net. Review the history and validation threshold sweep before using `best_cristae_unet.pt` in stage 3. Reserve `--allow-image-split` for pilot runs and use separate biological samples for final evaluation. [Training settings and outputs](docs/workflow-commands.md#3-train-on-hpc)

## 6. Downstream plotting

```mermaid
flowchart LR
    tables["Mitochondrial and cristae CSVs"] --> qc["Check IDs, calibration, and QC"]
    qc --> summaries["Prepare measurements and summaries in R"]
    summaries --> plots["PCA, UMAP, violins, and correlation figures"]
    scores["Precomputed PCA or UMAP scores"] --> plots
```

1. Source [R/downstream_plotting.R](R/downstream_plotting.R) from the repository root. It defines functions and palettes without loading study data. See the [R dependencies and function catalog](docs/function-reference.md#downstream-plotting-in-r).
2. Read the morphology CSVs, verify image and mitochondrial IDs before joining, and apply study QC. Violin plots use `Group` and `image_key`. Provide `mouse_id` for mouse summaries or a separate long cell table for per-eosinophil plots.
3. Pass cleaned tables and any precomputed PCA or UMAP coordinates to the plotting functions. Use `save_plot()` to write a figure.

```r
source("R/downstream_plotting.R")
files <- c(WT_DN = "path/to/WT_DN/all_mitochondria_morphometrics.csv")
mito <- read_mito_data("WT_DN", files, magnifications = 13500)
p <- plot_metric_violin("Mito_Area_um2", mito, show_stats = FALSE)
save_plot(p, "mitochondrial-area.pdf", outdir = "figures")
```

Image-level comparisons are exploratory. Use biological replicate IDs and the appropriate paired or unpaired design for mouse-level comparisons. The plotting functions take precomputed PCA or UMAP coordinates.

## Command and function references

| Workflow | Reusable functions |
| --- | --- |
| Pixel calibration | `export_pixel_sizes()` |
| Mitochondrial identification and refinement | `run_inference()`, `init_workspace()`, `serve()`, `export_results()` |
| Mitochondrial analysis | `measure_saved_masks()` |
| Cristae identification | `run_prediction()`, `predict_one_mito()` |
| Cristae review and analysis | `collect_review_pngs()`, `run_morphology()`, `measure_instance()` |
| Cristae model training | `prepare_patches()`, `save_annotation()`, `export()`, `train_model()` |
| Downstream plotting | `plot_metric_violin()`, `plot_per_eos_violin_9()`, `plot_mito_pca_flowjo()`, `plot_embedding_feature()` |

See the [full HPC and local command examples](docs/workflow-commands.md) and the [function catalog with inputs, outputs, and individual usage examples](docs/function-reference.md). Repository working conventions are in [AGENTS.md](AGENTS.md).
