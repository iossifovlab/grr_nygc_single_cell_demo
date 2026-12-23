# NYGC Single-Cell GRR

## Project overview

This Genomic Resource Repository (GRR) organizes data from single-cell studies across assays and platforms. Studies live under `summary/<study>/`. Each directory containing a `genomic_resource.yaml` defines one resource, and its path from the repository root is its resource ID.

See `README.md` for setup and data access, and `about.md` for repository contents and label definitions.

For resource types and management commands, consult the GRR documentation. For framework background, see the GAIn documentation and paper. [GRR documentation](https://iossifovlab.com/gaindocs/grr.html) · [GAIn documentation](https://iossifovlab.com/gaindocs/index.html) · [GAIn paper](https://doi.org/10.64898/2026.07.08.737273)

## Working in this repository

- Activate the `grr` Conda environment and point GAIn at the current checkout as described in `README.md`. **Do not source `set_sc_v0.sh` or `set_sc_v1.sh` while working on or validating this checkout.** Those scripts point GAIn at the shared institutional GRRs.
- A colleague is revising the label vocabulary. Preserve labels on existing resources unless the maintainer asks for a change. For new study resources, set `dataset` to the study ID and use the vocabulary in `about.md` to select labels appropriate to the resource type.
- Treat existing DVC-tracked files and their indexes as read-only. Write derived files to new paths. For the maintainer’s handoff, identify data files over half a MB for DVC. A `.tbi` index goes in DVC whenever the file it indexes does, regardless of the index's size. Generated statistics go in Git regardless of size, except full compressed categorical histograms, which go in DVC.
- Work on the branch the maintainer provides. For resource changes, use `grr_manage resource-repair` on the affected resources and `grr_manage repo-index` from the repository root where possible before tracking. Report the local check results, including any checks that require the new files to be tracked.
- Stop after local validation and leave the files ready for the maintainer to inspect. The maintainer handles `dvc add`, shared DVC operations, Git staging, commits, and pushes.

## Adding or expanding a study

Follow the add-study skill at `.agents/skills/add-study/SKILL.md`. Start with the paper name and source directory, inspect the supplied files, and propose a GRR layout. Wait for the maintainer to approve the layout before copying files or creating resources.
