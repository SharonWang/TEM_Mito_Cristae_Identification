# TEM Mitochondria and Cristae Identification

Reusable workflows for identifying mitochondria and cristae in transmission electron microscopy (TEM) images and analyzing the resulting measurements.

## Project status

- Pixel calibration CSV export is available. Identification and downstream analysis are planned.
- Python and Bash: image processing, mitochondria/cristae identification, and measurement export.
- R: downstream analysis and visualization.
- This README is the function catalog and individual usage guide. Update it whenever functions are added or changed.

## Workflow

| Stage | Purpose | Language | Status |
| --- | --- | --- | --- |
| Input preparation | Assign verified spatial calibration and export a CSV | Python / Fiji | Available |
| Mitochondria identification | Identify mitochondria and export masks | Python / Bash | Planned |
| Cristae identification | Identify cristae within mitochondria | Python / Bash | Planned |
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

## Function catalog

| Function | Source | Inputs | Returns / files written | Usage |
| --- | --- | --- | --- | --- |
| `export_pixel_sizes` | [Python source](python/pixel_calibration.py) | TIFF directory, new CSV path, token-to-nm/pixel mapping, optional separator | Writes the CSV and returns the calibrated count and unresolved filenames with reasons | [Python example](#export_pixel_sizes) |
| `main` | [Python source](python/pixel_calibration.py) | CLI arguments or process arguments | Writes the CSV, reports review items, and exits with status 0 on export or 2 on input errors | [CLI example](#3-export-one-csv-per-group) |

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
