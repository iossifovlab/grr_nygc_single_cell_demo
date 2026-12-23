# Reproduce the ATAC-only atlas fragments

Activate the `grr` Conda environment and run the preparation from this resource directory. The script uses Python, h5py, pysam with htslib, curl, and a C++17 compiler (`g++`).

```bash
conda activate grr
python prepare_fragments.py --workers 36 --scratch-dir /path/to/scratch --output-dir /path/to/new-output
```

Choose a fresh output directory. Allow about 320 GB on the scratch volume for downloaded sources and compressed windows, and about 125 GB on the output volume for the merged BGZF table and index. The command checks every original input against its recorded byte count and SHA-256, creates temporary files within the chosen scratch directory, and removes them when the run finishes. The optional `--input-dir` accepts independently supplied original downloads in the study download manifest's original folder layout.

- The [native manifest](provenance/native_manifest.json) records the exact URLs, paths within the original per-library download folder, byte counts, and checksums for the 93 original 10x Cell Ranger fragment files and their 93 indexes. Dropbox ETags are recorded in a separate field.
- The [atlas map provenance](provenance/atlas_map_provenance.json) records the original peak Loom and the evidence behind the atlas mapping. The preparation downloads and verifies the Loom, reads the original `Name`, `barcode`, `CellID`, and `Method` fields, and constructs the ATAC-only barcode map in temporary storage. The [published cell metadata](../cell_meta_data/index.html) provides the same identifiers, and the [full GRR histogram](statistics/histogram_cell.json.gz) records per-nucleus fragment row counts.
- The contig table is regenerated in GRCh38.p13 reference order using the verified GRR reference FAI and the contigs in the downloaded native indexes. The [original input checksum record](provenance/derived_inputs_manifest.json) preserves the earlier intermediate checksums and allows the regenerated contig table to be checked byte for byte.

The [Python preparation script](prepare_fragments.py) invokes the [window merger](merge_fragments.cc). It queries the native indexed tables in 8 Mb windows and assigns each fragment to the window containing its start. An exact `(library_id, atac_barcode)` lookup selects atlas nuclei and replaces the native barcode with the published `CellID`. Within each contig, rows are merged by start, with equal starts ordered by library and native row order. End coordinates, duplicate rows, and read-pair support are preserved. The [Tabix preparation script](index_fragments.py) assembles the compressed windows, indexes each contig with htslib, and adjusts the per-contig index offsets to the merged BGZF table. The preparation records [output checksums and build totals](build_manifest.json).

The [per-library coverage](provenance/library_coverage.tsv) and [aggregate inspection](provenance/validated_scope.json) give the results of the original independent native file scan. The scan found 55,585,795 native library/barcode pairs outside the atlas. Among the included nuclei, the native fragment row count equals the published `passed_filters` value for 325,424 of 359,309. Use the full GRR histogram for fragment row counts and the published cell metadata for `passed_filters`.
