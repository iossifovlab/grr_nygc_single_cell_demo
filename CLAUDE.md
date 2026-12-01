# NYGC Single-Cell GRR — guide for agents

A GAIn Genomic Resource Repository (GRR) of published single-cell (mostly
10x Multiome) studies. Every directory containing a `genomic_resource.yaml`
is one *resource*. Its resource ID is its path from the repo root, for example
`summary/wang2025Molecular/rna_expression_matrix`. User-facing docs: `README.md`
(setup and access) and `about.md` (repo description and label definitions;
it is rendered as the site's About page).

## Environment

- Use the `grr` conda env (`conda activate grr`). It provides `grr_manage`,
  `grr_browse`, `dvc`, and the `gain` Python package. Check with
  `grr_manage --version`.
- The repo is managed by several people on at least two clusters (NYGC, CSHL).
  Paths, DVC caches, and data locations differ by machine. Do NOT hardcode
  them in shared files. Machine- or user-specific notes go in
  `CLAUDE.local.md`, which is gitignored. Never edit `.dvc/config` or
  `.dvc/config.local`.
- Do not `source set_sc_v0.sh` / `set_sc_v1.sh` while working on the repo.
  They point GAIn at the shared institutional GRR instead of this checkout.

## GAIn: the tools behind this repo

`grr_manage`, `grr_browse`, and the `gain` Python package come from GAIn,
developed by the same group and released on bioconda as `gain-core`.
- Source: https://github.com/iossifovlab/gain (design decisions are written
  up as ADRs there; code comments cite them, e.g. "ADR 0032").
- Docs: https://iossifovlab.com/gaindocs/index.html (GRRs:
  https://iossifovlab.com/gaindocs/grr.html)
- Preprint: https://www.biorxiv.org/content/10.64898/2026.07.08.737273v1
- To learn how a resource type, config key, or `grr_manage` step behaves,
  first read the installed source, since it matches the version in use:
  `python -c "import gain, os; print(os.path.dirname(gain.__file__))"`,
  then look under `genomic_resources/`. Check `grr_manage --version`
  against the docs.

## Layout

- `summary/<study>/` holds one directory per publication. The study ID is
  `<firstauthor><year><FirstTitleWord>`, as in `menon2026Massivescale`.
  The `dataset` label of every resource in the study must equal it.
- `reference/<Species>/{genome,gene_models}/...` holds genomes and gene models.
  Study resources point at these through the `reference_genome` and
  `gene_models` labels.
- `management_tools/` has maintenance scripts. Run `validate_study.py`
  before and after every change (see below). `add_labels.py` and
  `del_labels.py` edit labels without disturbing the rest of the YAML.
- Generated files: per resource, `.MANIFEST`, `index.html`, and
  `statistics/`; at the root, `.CONTENTS.json.gz`, `.CONTENTS.sqlite3.gz`,
  and `index.html`. `grr_manage` writes them. Never hand-edit them, and don't
  read them: they are huge.
- The repo has ~45k files. Search configs with
  `grep -r --include=genomic_resource.yaml`; don't grep the whole tree.

## Standard study layout

Copy from the closest existing study instead of writing configs from scratch:

| Group | type | Best example |
|---|---|---|
| `dataset_summary/` | `basic`: study description plus an HTML `<pre>` tree of all groups with counts | `wang2025Molecular`, `johansen2025Crossspecies` |
| `rna_expression_matrix/` | `ann_data` (h5ad) | `wang2025Molecular` |
| `atac_fragments/` | `fragment_score` (tabix). Use one resource if a single file; otherwise one sub-directory per sample, named by sample/file ID | single: `wang2025Molecular`; per-sample: `menon2026Massivescale` |
| `10x_multiomics_cell_meta_data/` | `data_frame` on `barcode_namespace.csv.gz` | `wang2025Molecular` |
| `samples_meta_data/` | `data_frame` on `samples_namespace.csv.gz` | `wang2025Molecular` |
| `supplementary_table/<S#>[/<sheet>]` | `data_frame` (csv/tsv/excel + `parameters.sheet_name`) | `wang2025Molecular` |
| `pseudobulk_*/<cell_type>/...` | `position_score` (bigWig) | `zemke2024Epigenetic` |
| `tools/` | not a resource; holds `fragment_count_dist_plot.py` | any |

Conventions that link resources:
- `barcode_namespace.csv.gz` has one row per cell: first column `barcode`,
  then `sample_id`, `donor_id`, and the cell-type columns (`class`,
  `cell_type`, author annotations, ...). The `barcode` values must match the
  `cell` column of the fragment files exactly; check with a tabix query.
- `samples_namespace.csv.gz` has one row per sample, keyed by `sample_id`
  (plus `donor_id`, sex, disease, tissue, development_stage, ...).
- Every fragment resource sets the label
  `cell_meta_resource_id: summary/<study>/<cell-meta-dir>`.
- Each fragment resource's `fragment_count_dist_plot.py` is a relative
  symlink to `tools/` (`../tools/...` or `../../tools/...`).
- `meta.description` cites the paper as a Markdown link and has a
  `Downloaded from: <url>` line.

## Labels

The label vocabulary is being revised by a colleague. Don't normalize or
"fix" labels in existing studies, and don't invent a vocabulary file. For new
resources, use the label names and values documented in the `about.md` table
and copy the label set of a sibling study. Always set `dataset`,
`species`, `assay`, `vendor`, `sequencing_platform`, and
`reference_genome`; set `modalities` and `data_types` on data resources.

## The shared DVC cache: treat data files as read-only

Each cluster where the GRR is deployed has one shared DVC cache. Its location
is set in `.dvc/config` (NYGC) and overridden per machine by
`.dvc/config.local`; `.dvc/bamdev-config.local` is the CSHL template.
The caches are kept in sync across clusters with Globus. **DVC-tracked files
in the working tree are symlinks or hardlinks into that cache, and the cache
copy is the only copy on the cluster.** Writing to one corrupts it for
everyone, and Globus may then spread the damage to the other cluster.

- Never open a DVC-tracked file (or its `.tbi`) for writing or appending. Use
  read-only modes: `anndata.read_h5ad(p, backed="r")`, never `"r+"`, and
  `h5py.File(p, "r")`.
- Never run in-place tools on them: `bgzip`/`gzip` without `-c`,
  `tabix` re-indexing, `sed -i`, `truncate`, `touch`, `chmod`, `chown`,
  or `cp`/`mv`/`>` *onto* an existing data path.
- To derive something (a re-sorted file, a converted table), write a **new**
  file under a new name. Check that the output path is not a symlink, then
  `dvc add` it.
- To replace a tracked file, first `dvc unprotect <file>`, which turns it
  into an independent copy. Then write it and `dvc add` it again. Ask the
  user before doing this to an existing resource's data.
- Never delete or modify anything inside the cache directory itself.
- `.dvc/config`, `.dvc/config.local`, and the cache settings are off-limits.

## Data files: git vs DVC

- Data files over 1 MB are tracked by DVC: `dvc add <file>` writes
  `<file>.dvc` and the per-directory `.gitignore` (autostage is on). Commit
  the `.dvc` file, never the data.
- Small data files (≤ 1 MB, such as sample tables and small supplementary
  tables) may be committed to git directly.
- Exception: files under a resource's `statistics/` go in git whatever
  their size (for example, `fragments.json` of several MB).
- Exception to that exception: when a categorical score has more than 100
  distinct values (typically the `cell` score of fragment files),
  `resource-repair` writes the full histogram to
  `statistics/histogram_<score>.json.gz` and a small
  `statistics/truncated/histogram_<score>.json`. The `.json.gz` goes in DVC.
  GAIn never runs DVC itself; it only logs a warning asking for it. So after
  repair, `dvc add` each new `statistics/*.json.gz`, then run
  `resource-repair` again so the `.MANIFEST` lists the `.dvc` pointer. The
  truncated file stays in git.
- Never run `dvc push`, `dvc gc`, `dvc fetch/pull`, or `dvc checkout --force`
  without explicit permission. They touch shared storage.

## Workflow for any change to resources

1. `python management_tools/validate_study.py <study>` gives the baseline.
2. Edit or create the `genomic_resource.yaml` files; `dvc add` new data.
3. `validate_study.py <study>` again. Fix ERRORs. Expect "no .MANIFEST" at
   this point.
4. `cd <resource dir> && grr_manage resource-repair -j <N>` for **each
   changed resource only**. Large fragment files: see `--region-size` in
   `--help`. Never run `grr_manage repo-repair` (the whole repo, hours)
   without asking.
5. `grr_manage repo-index` from the root. It rebuilds the root index and
   search from the existing manifests and is cheap.
6. `validate_study.py <study>` must report 0 errors.
7. Commit on your branch (see Git workflow). Leave `git_file_sizes.txt`
   and other untracked files you didn't create alone.

To add a whole new study, use the `add-study` skill
(`.claude/skills/add-study/SKILL.md`).

## Deployment: two kinds

1. **The website** (password-protected):
   https://grr-nygc-ai-consortium.iossifovlab.com/latest/ is built from
   `master`, and `.../v0/` from the frozen `v0` branch. A CI pipeline, defined
   outside this repo, **republishes it automatically on every push to
   `master`**, so merging a pull request changes the live site. It serves
   only git-tracked content (configs, descriptions, statistics, index pages),
   never DVC-tracked data.
2. **The cluster GRRs** (the shared copies at NYGC and CSHL that users reach
   through the `set_sc_v*.sh` scripts, with the data): Ivan updates these
   **manually**, in a multi-step process, when he judges `master` to be in a
   stable state. Not every `master` commit is released to the clusters, and
   there is no formal "ready for release" convention yet. Agents never
   perform or trigger this release.

So:
- Never push to `master` or `v0` yourself.
- Before a branch is proposed for merging: `validate_study.py` reports
  0 errors for every touched study, `grr_manage repo-index` has been run,
  and `about.md` is updated if a study was added.

## Git workflow

- Human maintainers often commit directly to `master`. **Agents never do.**
  Agent work goes on a short-lived branch created from an up-to-date
  `master` (`git pull --ff-only` first). Name it `claude/<topic>`, or
  `study/<studyID>` when adding a study. One topic per branch.
- Commit only the files you created or changed for the task. Ask the user
  before pushing a branch or opening a pull request, and never merge a pull
  request yourself; a human reviews and merges it.
- Many contributors aren't git experts. When asking them to act on git or
  GitHub, explain the step briefly in plain words.

## Working in parallel

- Assign one agent per study and one git branch per study (`study/<studyID>`).
  Agents must not edit another study's directory.
- The root generated files (`.CONTENTS*`, `index.html`) and `about.md`
  conflict across branches. When merging, take either side, then rerun
  `grr_manage repo-index` and re-add the `about.md` entries. Don't resolve
  conflicts in generated files by hand.
