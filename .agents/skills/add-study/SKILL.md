---
name: add-study
description: Propose and, after maintainer approval, build or expand a single-cell study in the NYGC GRR using a named paper and a local directory of downloaded files.
---

# Add or expand a study

## Inspect the inputs

- Start with the paper name and supplied download directory. Verify the publication, inventory the local files and indexes, and record provenance when available. Use read-only access for inspection.
- Identify each file's assay and format, sample and cell identifiers, and reference genome where relevant. Inspect representative headers or records and use file or deposit metadata to verify the assembly. For H5AD, read annotations and dimensions in backed read-only mode. For indexed fragments, use a bounded query to check format and barcode conventions.
- For every H5AD input, inspect both `obs` (cell annotations) and `var` (feature annotations) in backed read-only mode. For files that will be converted to H5AD, check the equivalent annotation tables in the source. If either table has no annotation columns beyond its index, flag the affected file in the proposal and ask the maintainer for guidance before ingesting it. Describe which identifiers are available and whether a matching annotation source was found.
- Check existing directory names and resource definitions in `summary/` for each proposed resource group. Compare groups that hold the same kind of data, including whether a matrix contains one assay or combines assays. Use an existing study ID when expanding a study. For a new study, follow the existing author-year-title naming convention and check for a collision.

## Propose a layout and wait

Show the proposed `summary/<study>/` tree, resource types, and filenames. Point out the closest naming precedents and flag any new group names for review. Map the source files to their destinations and say which files will be copied, converted, or generated. Include `dataset_summary` in the plan.

For each metadata table, give its output path, what one row represents, its unique key, and the source fields on both sides of each join. Explain how paired assays and unmatched records will be represented when relevant. Flag missing files, uncertain reference assemblies, unresolved joins, or insufficient inputs for a metadata resource. Wait for maintainer approval before copying files, converting data, or creating resources.

If a source file needs conversion for the chosen GRR resource type, name the input and output formats in the proposal. For example, propose H5AD for an RDS file containing a Seurat expression object.

## Build primary resources

After approval, copy the agreed files and associated indexes and write any approved converted outputs to new paths in the proposed directories. For matrix conversions, verify that the cell and feature IDs, metadata, and intended matrix were preserved. Write the `genomic_resource.yaml` files using comparable resources as templates. Use applicable GRR types and labels, and cite the paper and known data sources. Preserve existing resources outside the approved changes.

## Build derived resources

- Create or update cell metadata with one row per cell or nucleus in its identifier namespace, and sample metadata with one row per `sample_id`. Use the available fields and document any barcode or ID transformations. Report gaps the source data cannot fill.
- Verify key uniqueness and the joins between cells, samples, and primary data. Use the actual identifier fields and count unmatched keys where possible. For fragment resources, set `cell_meta_resource_id` to the correct resource and distinguish barcode spot checks from full coverage checks.
- Once the primary resources and both metadata resources are in place, follow [dataset-summary](../dataset-summary/SKILL.md) to write and verify the dataset summary. Use the current checkout and available local files. Leave DVC checkout and other DVC operations to the maintainer. Report gaps in evidence if needed files are unavailable.

## Validate and hand off

- Register a new study in the Included studies section of `about.md`. Repair changed resources with `grr_manage resource-repair` and rebuild the root index with `grr_manage repo-index` where possible before tracking. Follow the read-only rules in `AGENTS.md` when repairing resources with existing DVC-tracked outputs. Open a representative changed resource through the local GRR when the needed files and loader are available.
- After repair, verify that each H5AD resource has both `statistics/describe_obs.csv` and `statistics/describe_var.csv`. If either is missing, report the affected resource and the reason. Ask the maintainer for guidance before finalizing that resource unless they already approved the omission.
- Run `python management_tools/validate_study.py <study>`. Distinguish expected pre-tracking findings about new untracked files from resource defects. Fix defects within the approved scope and report checks that require tracking or could not be completed.
- Include a compact tree of the delivered study with actual data filenames. For large groups, show representative filenames or a filename pattern and the file count. Link the generated cell metadata table and rendered dataset summary. Report resource counts, verified cell and sample counts and joins, validation results, and outstanding issues. Identify the files for DVC and Git using `AGENTS.md`. Leave the files in the working tree for the maintainer to inspect. The maintainer handles DVC operations, Git staging, commits, and pushes.
