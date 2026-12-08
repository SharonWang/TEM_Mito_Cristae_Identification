# TEM Mitochondria and Cristae Identification

Reusable workflows for identifying mitochondria and cristae in transmission electron microscopy (TEM) images and analyzing the resulting measurements.

## Project status

- Initial repository setup; no analysis functions or executable pipeline have been added yet.
- Python and Bash: image processing, mitochondria/cristae identification, and measurement export.
- R: downstream analysis and visualization.
- This README is the function catalog and individual usage guide. Update it whenever functions are added or changed.

## Workflow

| Stage | Purpose | Language | Status |
| --- | --- | --- | --- |
| Input preparation | Validate images, metadata, and spatial calibration | Python / Bash | Planned |
| Mitochondria identification | Identify mitochondria and export masks | Python / Bash | Planned |
| Cristae identification | Identify cristae within mitochondria | Python / Bash | Planned |
| Measurement and QC | Export measurements and quality-control outputs | Python / Bash | Planned |
| Downstream analysis | Summarize measurements and create figures | R | Planned |

Exact input formats, dependencies, methods, and output schemas will be documented alongside the implemented functions.

## Function catalog

No functions are available yet. Each new function must be listed here with a link to its implementation and its individual usage section below.

| Stage | Function | Source | Inputs | Returns / files written | Usage |
| --- | --- | --- | --- | --- | --- |
| — | No functions implemented | — | — | — | — |

## Using individual functions

Installation and executable examples will be added when the first functions are implemented. For each function, this guide will include:

- **Purpose:** what the function does and when to use it.
- **Setup:** dependencies and installation instructions.
- **Inputs:** parameter names, types, required values, defaults, units, and file formats.
- **Example:** a minimal call using the actual function signature.
- **Outputs:** return values, saved files, schemas, units, and output locations.
- **QC and limitations:** checks, interpretation, and known constraints.

Python functions must include detailed docstrings. R functions must include roxygen2 documentation. Bash entry points must document arguments, outputs, and example commands.

## Repository organization

Create the following directories as their first real contents are added; this is the intended layout, not a list of existing files.

```text
TEM_Mito_Cristae_Identification/
├── README.md                 # Workflow, function catalog, and usage
├── AGENTS.md                 # Repository working conventions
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
