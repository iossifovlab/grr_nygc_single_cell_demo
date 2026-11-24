---
name: add-study
description: Add a new single-cell study (publication) to summary/<study>/ in the NYGC single-cell GRR from data files that are already on disk. Use when asked to add, ingest, or onboard a dataset/study/paper, or to add a resource group (fragments, h5ad, cell/sample metadata, supplementary tables, pseudobulk tracks) to an existing study.
---

# Add a study to the GRR

Read `CLAUDE.md` first; it has the layout, the git/DVC rules, and the
validate → repair → index cycle. This skill is the end-to-end procedure.

**Inputs you need from the user** (ask if missing; don't go looking for or
downloading data on your own): the publication (DOI or URL), and the local
paths of the already-downloaded files (h5ad, fragment files with `.tbi`,
supplementary tables, sample tables, ...) with where each came from (URL).

## 0. Set up

- `conda activate grr`; `git status --short` (baseline). Then
  `git switch master && git pull --ff-only && git switch -c study/<studyID>`.
  Never work on `master` (see Git workflow in CLAUDE.md).
- Study ID: `<firstauthor lowercase><year><FirstTitleWord>`, e.g.
  `menon2026Massivescale`. Check `ls summary/` for clashes.
- Pick the closest existing study as a template (same assay/source, see the
  table in CLAUDE.md) and read its YAMLs. cellxgene h5ad + IGVF fragments:
  `menon2026Massivescale`. cellxgene h5ad + one fragment file:
  `wang2025Molecular`. GEO bigWigs: `zemke2024Epigenetic`.

## 1. Inspect the data (cheaply)

- h5ad: `anndata.read_h5ad(p, backed="r")`. Record shape, `obs` columns
  (sample/donor/cell-type fields), `var` (gene IDs → which GENCODE/Ensembl
  release → `gene_models` label), `uns` (schema, reference). Never load `X`.
- Fragments: `tabix -l` for contigs (chr naming → which reference genome),
  `zcat | head` for column layout, and a bounded `tabix f chr1:1-1000000 | head`.
  Note how the `cell` column is formatted (e.g. `sample#BARCODE-1`).
- Tables: header plus a few rows; for excel, list the sheet names.
- Establish the genome build (GRCh38.p13/p14, ucsc-hg38, ...) from evidence
  (h5ad uns, deposit metadata, paper methods). Use an existing
  `reference/...` resource. If no suitable one exists, stop and ask; adding
  references is out of scope.

## 2. Build the cell and sample metadata

Write a script `summary/<study>/tools/build_metadata.py` (kept in git for
provenance and rerunnable) that writes:

- `10x_multiomics_cell_meta_data/barcode_namespace.csv.gz`: one row per cell;
  columns `barcode, sample_id, donor_id, <cell-type columns>`, plus useful
  per-cell fields (region, tissue). `barcode` must equal the fragment file
  `cell` values. If the h5ad uses a different form, transform it and document
  the transform in the resource `meta.description`.
- `samples_meta_data/samples_namespace.csv.gz`: one row per `sample_id` with
  donor-level and sample-level fields (`donor_id`, sex, disease, tissue,
  development_stage, ...).

Verify the joins and report the numbers:
- every cell's `sample_id` is in the sample table;
- the sample table has no unused rows (or explain them);
- for each fragment file, the share of its barcodes (from a bounded region)
  that appear in `barcode_namespace` — expect high overlap for 10x Multiome
  (cells that failed QC exist only in fragments).

If the study has no per-cell annotation, say so and skip; don't invent one.

## 3. Create the resources

For each resource: make the directory, put the data file in it (copy, or
`ln`/`cp --reflink` as the user prefers; ask once if not stated), then write
`genomic_resource.yaml` by adapting the template study's config:
- `fragment_score`: set `table.filename`, `zero_based: true` for 10x BED-like
  fragments, `header_mode: none` unless there's a header. Score columns:
  `cell` (str, categorical histogram with
  `plot_function: fragment_count_dist_plot.py:plot_fragment_per_cell_count`)
  and `count` (int). Create the plot-script symlink into `../tools/` or
  `../../tools/`, and copy `tools/fragment_count_dist_plot.py` from another
  study.
- Per-sample fragments: one sub-directory per file, named by the file/sample
  accession. Put per-sample facts in the labels (`sample_id`, `donor_id`,
  region, ...), taken from the sample table.
- `ann_data`: `file:`; add the `gene_models` label.
- `data_frame`: `file`, `format` (`csv`/`tsv`/`excel`), and for excel
  `parameters: {sheet_name: ...}`. One resource per sheet that matters.
  `meta.summary` is the table's caption from the paper (e.g.
  "Supplementary Table 3a | Top 50 marker genes per cluster.").
- `meta.summary` must describe *that* resource. The sample table is not
  "Cell barcodes and cell-type annotations"; don't copy-paste.
- Labels: see CLAUDE.md. Set `cell_meta_resource_id` on fragment resources.

Then `dvc add` every data file over 1 MB (you can pass many paths in one call).

## 4. Validate and repair

```bash
python management_tools/validate_study.py <study>   # fix all ERRORs except "no .MANIFEST"/"no index.html"
for d in $(find summary/<study> -name genomic_resource.yaml -not -path '*/dataset_summary/*' -printf '%h\n'); do
  (cd "$d" && grr_manage resource-repair -j 8) || echo "FAILED: $d"
done
```
- For hundreds of fragment files, run the loop in the background with
  `--logfile` per resource. Repair computes fragment statistics, so it is
  slow (minutes per GB). Re-running repair on a resource that is already up
  to date is cheap, so a failed loop can simply be restarted. Report
  failures; don't silently skip them.
- Fragment resources nearly always get a full histogram
  `statistics/histogram_cell.json.gz` because there are many barcodes.
  After the first repair pass, run
  `dvc add $(find summary/<study> -path '*/statistics/*.json.gz')`, then run
  the repair loop again. The second pass is fast and records the `.dvc`
  pointers in the manifests. See "Data files: git vs DVC" in CLAUDE.md.
- After repair, open a resource from Python against **this checkout** (not
  the institutional GRR) to prove it loads:
  ```python
  from gain.genomic_resources.repository_factory import build_genomic_resource_repository
  grr = build_genomic_resource_repository({"id": "local", "type": "directory", "directory": "<repo root>"})
  r = grr.get_resource("summary/<study>/rna_expression_matrix")
  ```

## 5. dataset_summary

Write `summary/<study>/dataset_summary/genomic_resource.yaml` (`type: basic`)
modeled on `wang2025Molecular` / `johansen2025Crossspecies`:
1. Two short paragraphs: the study's question and main finding, then what is
   in this GRR, with counts in explicit units (cells, samples, donors, files).
2. Citation link: first author et al., full title, venue, year.
3. The `<pre>` tree listing **every** top-level group (metadata groups
   included) with resource counts. Leaf links go to `../<path>/index.html`;
   directory links go to `../../../index.html#/summary/<study>/<path>`.
4. One paragraph per group: what it contains and how to join it (barcode
   format, `sample_id`).
5. Labels: the study-wide set.

Every number must come from the data you inspected, not just from the paper.
Mark paper-only claims as such. Then repair this resource too.

## 6. Register and finish

- Add the study to "Included studies" in `about.md` (alphabetical; same
  link format as existing entries).
- `grr_manage repo-index` at the root.
- `validate_study.py <study>` gives 0 errors. Explain any remaining warnings.
- Final report to the user:
  - resources created (counts per group);
  - cells, samples, and donors, with the join-check results;
  - the reference genome and gene models chosen, and the evidence for them;
  - the validator output;
  - anything unresolved or assumed;
  - `git status` summary.

  Commit on the `study/<studyID>` branch. Commit only this study's files,
  the `about.md` entry, and the regenerated root index files. Ask before
  pushing or opening a pull request.
