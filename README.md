# Xenium analysis of human mesoderm development

R scripts used to analyze the 10x Genomics Xenium data in:

> Rekler D.\*, Dangot A.\*, Olender T., Kalcheim C. and Grinstein M.
> **Mapping the Molecular Landscape of Human Mesoderm Development with Single-Cell Spatial Transcriptomics.**
> Manuscript in preparation. (\* equal contribution)

The study profiles four human embryos (Carnegie stages 10, 12, 14 and 15) with the Xenium Prime 5K panel. Regions of interest, such as mesoderm and notochord, are selected in Xenium Explorer. Their cells are then extracted, merged across sections and clustered with Seurat.

## Repository contents

| File | Purpose |
|---|---|
| `xenium_crop_v1.R` | Main analysis of selected tissues: extracts the cells chosen in Xenium Explorer from several regions, merges them and clusters them |
| `xenium_trajectory_v1.R` | Trajectory and pseudotime analysis with Monocle3 |
| `xenium_functions_V1.R` | Helper functions sourced by `xenium_crop_v1.R` |
| `params_neural_tube_26.R` | Example parameters file for `xenium_crop_v1.R` |
| `Neural_tube_info.csv` | Example metadata table listing the selected areas to extract |

## Workflow

1. Select the areas of interest in Xenium Explorer and export the cells of each area as a CSV.
2. List the exported files in a metadata table, for example `Neural_tube_info.csv`.
3. Set the run parameters, for example in `params_neural_tube_26.R`.
4. Run `xenium_crop_v1.R`. It builds one filtered Seurat object per Xenium region, extracts the listed areas from the matching object, and merges only the extracted cells for joint analysis.
5. Run `xenium_trajectory_v1.R` on the saved Seurat object to calculate pseudotime.

## Requirements

The analysis was run in R with Seurat v5.3.0. The scripts load these packages: `Seurat`, `sf`, `ggplot2`, `dplyr`, `patchwork`, `scCustomize`, `jsonlite`, `gridExtra`, `grid`, `ggplotify` and `randomcoloR`.

`hdf5r` is also needed to read the `.h5` count matrices.

```r
install.packages(c("Seurat", "sf", "ggplot2", "dplyr", "patchwork", "scCustomize",
                   "jsonlite", "gridExtra", "ggplotify", "randomcoloR", "hdf5r"))
```

The trajectory script also needs `monocle3` (v1.3.7 was used) and `SeuratWrappers` (v0.4.0). Both are installed from GitHub; see the [Monocle3 installation guide](https://cole-trapnell-lab.github.io/monocle3/docs/installation/) and the [SeuratWrappers repository](https://github.com/satijalab/seurat-wrappers).

### Helper not in this repository

`xenium_crop_v1.R` calls `singleList_enrichR()`, a function from the authors' general scRNA-seq scripts that runs GO enrichment on the top PCA genes. It is not included here. Without it, skip that line; later steps do not depend on it.

## Before running

`source()` and data paths are absolute paths on the authors' cluster. Change them to match your system. The parent of the output folder must already exist.

## Inputs

**Xenium output folders.** Each must contain `cell_feature_matrix.h5`.

**Cell selections.** One CSV per selected area, exported from Xenium Explorer (`*_cells_stats.csv`). The script skips the first two lines and reads the `Cell ID` column.

**Metadata table.** A CSV that the parameters file reads into `metadata_all`. Each row describes one selected area and tells the script which region object to extract it from. `Neural_tube_info.csv` is an example with 86 selections from four embryos:

```text
file,structure,sub_structure,Number,embryo,region,stage
NG_8_cells_stats.csv,NP,NG,8,1,5,9
NP_30_cells_stats.csv,NP,NP,30,2,3,12
ENT_42_cells_stats.csv,NP,ENT,42,2,1,12
```

| Column | Content |
|---|---|
| `file` | Name of the selection CSV in `csv_files_path` |
| `structure` | General tissue group (not used by the script) |
| `sub_structure` | Tissue label, matching the `experiments` vector |
| `Number` | Section number |
| `embryo` | Embryo number |
| `region` | Region number, matching `region_i` in the script |
| `stage` | Developmental stage |
| `side` | Optional: side of the embryo, for tissues selected separately on the left and right. Not in the example |

`sub_structure`, `Number` and, if present, `side` together must identify each selection uniquely.

The `region` numbers are labels defined in `xenium_crop_v1.R`. Regions 1, 3, 4 and 5 come from slide 0037810. Region 6 is the label given to Region 1 of slide 0029402.

## Parameters

Run parameters are kept in a separate R file. `params_neural_tube_26.R` is an example from a neural tube analysis. Copy it, edit the values, and run it where `xenium_crop_v1.R` says `# RUN params file!!!`:

```r
source("params_neural_tube_26.R")
```

| Parameter | Meaning | Example file |
|---|---|---|
| `save.dir` | Output folder | cluster path |
| `csv_files_path` | Folder with the Xenium Explorer selection CSVs | cluster path |
| `metadata_all` | Metadata table, read from a CSV | `Neural_tube_info.csv` |
| `experiment_name` | Prefix of the saved `.rds` file | `Neural_stages` |
| `normalization.method` | Normalization method | `RNA` |
| `pca.num` | Number of principal components | 30 |
| `res.num` | Resolution used to name the first results folder | 0.8 |

The clustering resolutions themselves are set by `res_grid` in `xenium_crop_v1.R`. The script does not use `object.reduction`, `plot_users_genes` or `test_conditions`, and it redefines `folder.1` to `folder.4`.

The example values are not the manuscript settings, which are listed [below](#settings-used-in-the-manuscript).

Choose the tissues to analyze with the `experiments` vector. Sets used for other tissues are kept in the script as comments.

## Steps

1. **Load and filter each region** as a separate object. Keep cells with at least 30 transcripts and no more than the 98th percentile.
2. **Extract** the selected cells from the matching region object and add their metadata.
3. **Merge** the extracted selections into one Seurat object.
4. **Normalize and scale** all genes, using the median transcript count per cell of the merged object as the scale factor.
5. **Score the cell cycle and regress it out** (`S.Score` and `G2M.Score`), using the `cc.genes` list supplied with Seurat.
6. **Run PCA and UMAP.**
7. **Cluster** at resolutions 0.8, 1 and 1.5, and find markers at each one.
8. **Export** plots, tables, cluster assignments and the Seurat object.

The last part of the script, which highlights cells from an earlier analysis, is exploratory. It needs a second Seurat object called `analysis1` and can be skipped.

## Trajectory analysis: `xenium_trajectory_v1.R`

This script runs Monocle3 on a clustered Seurat object saved by `xenium_crop_v1.R`. Set the parameters at the top of the script:

| Parameter | Meaning |
|---|---|
| `seurat.file` | Input Seurat object (`.rds`) |
| `cluster.col` | Metadata column with the clusters |
| `root.cluster` | Cluster of the earliest embryonic stage, where pseudotime starts |
| `save.dir` | Output folder |
| `experiment_name` | Prefix of the output files |

The script converts the object to a Monocle3 cell data set and keeps the Seurat clusters and UMAP. It then learns one shared trajectory graph (`learn_graph()`), orders the cells from the root cluster (`order_cells()`), and saves the pseudotime values in the Seurat object.

The values in the script are an example for the notochord. For another dataset, change the input file and the root cluster.

## Settings used in the manuscript

| Setting | Mesoderm | Notochord |
|---|---|---|
| Transcripts per cell | ≥ 30 and ≤ 98th percentile | ≥ 30 and ≤ 98th percentile |
| Cell-cycle regression | Yes | Yes |
| Principal components | 30 | 20 |
| Clustering resolution | 1.5 | 1.5 |

For the notochord, a larger area was selected first. The object was then reduced to the relevant cells, and scaling, PCA, UMAP and clustering were repeated.

## Output

Results are saved in this layout:

```text
<save_dir>/
├── 1_QC_plots/                       QC and elbow plots
├── solution_pca<N>_res<R>/
│   ├── 2_markers/                    UMAPs, marker tables, heatmaps, cluster assignments
│   ├── 3_automatic_annotation/       folder for cell-type annotation
│   └── 4_.../                        folder for further analyses
├── <experiment_name>_trajectory.png  trajectory plots (trajectory script)
└── *.rds                             Seurat objects
```

Marker tables contain positive markers with adjusted p < 0.05, found with `FindAllMarkers()` (`min.pct = 0.2`, `logfc.threshold = 0.2`). These are the settings in `xenium_functions_V1.R`.

The cluster assignment CSV files are intended for viewing the clusters in Xenium Explorer.

## Data availability

To be added: repository and accession number.

## Citation

If you use this code, please cite the manuscript above. The full reference will be added on publication.

## Contact

Questions about the code: Tsviya Olender, Department of Molecular Genetics, Weizmann Institute of Science. Please open an issue in this repository.
