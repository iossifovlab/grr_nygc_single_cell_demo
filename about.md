# About the NYGC Single-Cell GRR

The NYGC Single-Cell Genomic Resource Repository (GRR) organizes genomic and single-cell multiomic data collected for the NYGC AI Initiative. Its purpose is to make datasets from different studies easier to discover, inspect, and use within a common framework.

GRRs are part of GAIn, a framework for annotating genetic variants, genomic positions, and intervals, as described in our [preprint](https://doi.org/10.64898/2026.07.08.737273). A GRR organizes data into *resources*, each identified by a path-like ID and accompanied by a definition describing its contents, format, and metadata. Further technical details are available in the [GRR documentation](https://iossifovlab.com/gaindocs/grr.html).

## Repository contents

The resources are organized under two top-level directories:

- **`summary`** contains study-specific datasets organized by publication, including RNA expression matrices, ATAC fragment files, pseudobulk chromatin-accessibility tracks, cell and sample metadata, and supplementary tables. Each study includes a `dataset_summary` resource that provides information about the publication and explains how its resources are organized. A `cell_metadata` resource contains cell barcodes and cell-type annotations, allowing cell-type information to be associated with different data resources within the study.

- **`reference`** contains reference genome assemblies and gene models for human, macaque, marmoset, and mouse. These resources are selected to correspond to the reference genomes and gene annotations used in the included studies.


## Included studies

- **[clarence2025Multiomic](https://grr-nygc-ai-consortium.iossifovlab.com/latest/summary/clarence2025Multiomic/dataset_summary/index.html):** [Multiomic single-cell profiling identifies critical regulators of postnatal brain](https://doi.org/10.1038/s41588-025-02083-8)
- **[galvao2024Multimodal](https://grr-nygc-ai-consortium.iossifovlab.com/latest/summary/galvao2024Multimodal/dataset_summary/index.html):** [Multimodal single-cell profiling reveals neuronal vulnerability and pathological cell states in focal cortical dysplasia](https://doi.org/10.1016/j.isci.2024.111337)
- **[johansen2025Crossspecies](https://grr-nygc-ai-consortium.iossifovlab.com/latest/summary/johansen2025Crossspecies/dataset_summary/index.html):** [Cross-species consensus atlas of the primate basal ganglia](https://doi.org/10.64898/2025.12.15.694496)
- **[lattke2026Singlecell](https://grr-nygc-ai-consortium.iossifovlab.com/latest/summary/lattke2026Singlecell/dataset_summary/index.html):** [Single-Cell Multiomic Atlas of Human Cortical Development in Down Syndrome](https://doi.org/10.1038/s41591-026-04211-1)
- **[liu2026Multiomics](https://grr-nygc-ai-consortium.iossifovlab.com/latest/summary/liu2026Multiomics/dataset_summary/index.html):** [Multiomics and deep learning dissect regulatory syntax in human development](https://doi.org/10.1038/s41586-026-10326-9)
- **[menon2026Massivescale](https://grr-nygc-ai-consortium.iossifovlab.com/latest/summary/menon2026Massivescale/dataset_summary/index.html):** [Massive-scale single-nucleus multi-omics identifies novel rare noncoding drivers of Parkinson’s disease](https://doi.org/10.64898/2026.03.05.709922)
- **[wang2025Molecular](https://grr-nygc-ai-consortium.iossifovlab.com/latest/summary/wang2025Molecular/dataset_summary/index.html):** [Molecular and cellular dynamics of the developing human neocortex at single-cell resolution](https://doi.org/10.1038/s41586-024-08351-7)
- **[zemke2023Conserved](https://grr-nygc-ai-consortium.iossifovlab.com/latest/summary/zemke2023Conserved/dataset_summary/index.html):** [Conserved and divergent gene regulatory programs of the mammalian neocortex](https://doi.org/10.1038/s41586-023-06819-6)
- **[zemke2024Epigenetic](https://grr-nygc-ai-consortium.iossifovlab.com/latest/summary/zemke2024Epigenetic/dataset_summary/index.html):** [Epigenetic and 3D genome reprogramming during the aging of the human hippocampus](https://doi.org/10.1126/science.adt8307)
- **[zhang2021Singlecell](https://grr-nygc-ai-consortium.iossifovlab.com/latest/summary/zhang2021Singlecell/dataset_summary/index.html):** [A single-cell atlas of chromatin accessibility in the human genome](https://doi.org/10.1016/j.cell.2021.10.024)


## Browsing resources

Use **Table view** to search and filter resources by type, or **Hierarchical view** to navigate the repository's directory structure. Select a resource to inspect its description, data type, metadata, and available statistics. The search field supports SQLite full-text search syntax, including `AND`, `OR`, and quoted phrases.

## Metadata labels

Resources are annotated with a set of metadata labels that describe different aspects of their contents. These include the source study (`dataset`), biological context (`species`, `organ`, `brain_region`), experimental methods (`vendor`, `assay`, `sequencing_platform`), and data characteristics (`modalities`, `data_types`, `resolution`, `processing_level`, `file_format`). These labels help users identify and compare resources across studies. For example, someone interested in human ATAC-seq data could look for resources labeled `species: human` and `modalities: ATAC`, then use additional labels to distinguish among the available datasets. The table below defines each label and provides examples of its values.


| Label                     | Short definition                                                                                          | Allowed values / examples                                                                                                                      | Example                          |
| ------------------------- | --------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------- |
| **`vendor`**              | Organization that developed/provides the experimental technology or assay system.                         | `10x_Genomics`, `Bio-Rad`, `Parse_Biosciences`, `Vizgen`, `unknown`                                                                            | `10x_Genomics`                   |
| **`assay`**               | Specific experimental protocol or assay used to generate the biological data.                             | `10x_Multiome`, `MERSCOPE`, `10x_ATAC`, `SHARE-seq`, `snm3C-seq`, `Patch-seq`, 'Xenium'                                                        | `10x_Multiome`                   |
| **`sequencing_platform`** | Instrument/platform used to sequence the resulting libraries. This is distinct from the assay technology. | `Illumina`, `PacBio`, `Oxford_Nanopore`, `unknown`                                                                                             | `Illumina`                       |
| **`resolution`**          | Biological unit at which the measurements are represented.                                                | `bulk`, `single_cell`, `single_nucleus`, `cell_type`, `pseudo_bulk_cell_type`                                                                  | `single_nucleus`                 |
| **`modalities`**          | Molecular measurement(s) represented in the dataset. **Can contain multiple values.**                     | `RNA`, `ATAC`, `DNA_methylation`, `3D_genome`, `protein`, etc.                                                                                 | `[RNA, ATAC]`                    |
| **`data_types`**          | Specific type of data within each modality. **Can contain multiple values.**                              | `gene_expression`, `peak_counts`, `fragments`, `atac_signal`, `atac_contribution`, `expression_signal`, `methylation signal`, `contact_signal` | `[gene_expression, peak_counts]` |
| **`file_format`**         | Format in which the data are stored.                                                                      | `h5ad`, `h5`, `mtx`, `tsv`, `bed`, `bedGraph`, `pairs`, `bigWig`, etc.                                                                         | `h5ad`                           |
| **`processing_level`**    | Degree to which the raw sequencing data have been processed.                                              | `raw`, `processed`, `normalized`, `annotated`, `aligned`, `RPKM_normalized`                                                                    | `processed`                      |
| **`dataset`**             | The dataset the resource belongs to.                                                                      | `zemke2023Conserved`, `liu2026Multiomics`                                                                                                      | `liu2026Multiomics`              |
| **`species`**             | The species the resource belongs to.                                                                      | `human`, `macaque`, `marmoset`, `mouse`                                                                                                        | `human`                          |
| **`brain_region`**        | The brain region.                                                                                         | `m1`, `mop`                                                                                                                                    | `m1`                             |
| **`organ`**               | Organ.                                                                                                    | `heart`, `lung`, `brain`                                                                                                                       | `heart`                          |
| **`cell_meta_resource_id`** | Id of the `data_frame` resource that holds the cell metadata table (one row for each cell) of this fragment resource. `binning_tool` reads the cell groups from that table. | The id of a cell metadata resource of the same study | `summary/zemke2023Conserved/10x_multiomics_cell_meta_data` |
| **`sample_id`** | Id of the sample of this resource. With `cell_meta_resource_id`, `binning_tool` reads only the table rows whose `sample_id` column has this value. Without the label, it reads the whole table, as for a file that merges several samples. | A sample name or accession of the study | `Mop_2C_rep1` |


## Data access

Large data files are managed separately from the Git-tracked resource definitions. For instructions on setting up the repository, accessing the underlying datasets, and examples of working with the resources, see the [NYGC Single-Cell GRR GitHub repository](https://github.com/iossifovlab/grr_nygc_single_cell_demo).
