# Repository working instructions

## Scope and paths

- This project creates a reusable TEM mitochondria/cristae identification and analysis pipeline.
- Working directory: `D:/Xiaonan/CODEX_projects/TEM_Mito_Cristae_Identification`.
- Git repository: `D:/Xiaonan/CODEX_projects/TEM_Mito_Cristae_Identification/TEM_Mito_Cristae_Identification`.
- Make all changes within the D: working directory. Do not modify files, install tools, or write configuration on C:.
- If Git reports dubious ownership, use a command-scoped `-c safe.directory=<repository absolute path>` override; do not change global Git configuration.

## Implementation and documentation

- Use Python/Bash for TEM image processing and mitochondria/cristae identification.
- Use R for downstream analysis and visualization.
- Convert supplied scripts into reusable functions rather than standalone study-specific scripts.
- Give every Python function a detailed docstring documenting input types, defaults, units, constraints, returned values, and files written or other side effects.
- Give every R function roxygen2 comments documenting each input with `@param`, outputs with `@return`, and usage with `@examples`. Document files written and units where relevant.
- Document Bash arguments, outputs, dependencies, and usage.
- Preserve user-provided palettes for reuse, including color order and category mappings when supplied.
- Organize scripts logically by stage and responsibility whenever functions are updated. Follow the intended layout in README.md and create directories only when needed.
- Keep study-specific parameters separate from reusable functions.

## README and delivery

- Maintain README.md as the GitHub front-page summary of all implemented functions and how to use each individually.
- Prefer concise tables and bullet points over long prose.
- For every added or changed function, update the catalog, source links, inputs, outputs, dependencies, and minimal usage examples.
- Distinguish planned features from implemented functionality. Never present placeholder commands as executable examples.
- Verify changes with checks appropriate to their scope.
- Commit each completed set of changes with a descriptive message and push to the configured remote, as requested by the user.
- Preserve unrelated user changes. If push fails, report the actual failure and the local commit status.
