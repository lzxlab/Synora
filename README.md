# Synora 1.3.0 (stable)

- **Stable 1.3.0** | [lzxlab/Synora](https://github.com/lzxlab/Synora) (this repository)
- **Experimental 1.4.0** | [GabrielJuntengLi/Synora](https://github.com/GabrielJuntengLi/Synora)

Synora measures how cells are distributed around a tissue boundary. It combines
local mixing with the orientation of neighboring cells to locate the interface.
Signed distances then let you ask where a cell group concentrates and how its
prevalence changes with depth.

![Synora boundary detection and spatial analysis](Synora_Figure.png)

## Choosing a version

Use stable 1.3.0 for the single-panel workflow. Choose experimental 1.4.0
to evaluate Core and Extended panels with separate post-derivation QC.
Both versions use the same boundary detection and signed distances.

| Behavior | 1.3.0 (stable) | 1.4.0 (experimental) |
| --- | --- | --- |
| Feature selection | One broad panel | Core by default, Extended adds families |
| Inner and outer boundary summaries | Included when available | Pooled by default in both panels |
| Rarefied richness | On for eligible diversity estimates | Off unless requested or a depth is supplied |
| Skewness and excess kurtosis | Included | Independent opt-ins in either panel |
| Mean and mean absolute distance, boundary-to-nest ratio | Included | Extended |
| Boundary score versus distance correlation | On by default | Off in Core, on in Extended |
| Noise and MissingAnnotation in flat output | Retained by default | Omitted by default, including pairs involving either region |
| Support checks | `MIN_RELIABLE_N = 20` at derivation, noise and missing fraction limits of 0.05 at export | No default study thresholds. Use `ApplySpatialQC()` after derivation |
| Feature dictionary | Includes formulas and suggested transformations | Adds biological interpretations |

## Installation

Use R 4.0 or later. From the repository root, run `remotes::install_local(".")`
to install the checked-out source. To install from GitHub, use the repository
for this edition.

```r
remotes::install_github("lzxlab/Synora")
```

Both releases install as `Synora`. Use separate R libraries to keep both
installed, restart R when switching, and check `packageVersion("Synora")`.
For reproducibility, pin the commit with `ref` in `install_github()`.

## From cells to a feature table

Each row represents one cell with an ID, coordinates and a numeric input
label. The simulated example uses the binary `CT` label for boundary detection
and as two illustrative groups. For real data, `CELL_TYPE_COLUMN` can refer to
an independent cell annotation. Omit it for sample-level summaries alone.

```r
library(Synora)
data("DummyData", package = "Synora")

boundary <- GetBoundary(
  INPUT = DummyData[[3]], CELL_ID_COLUMN = "Cell_ID",
  X_POSITION = "X", Y_POSITION = "Y", INPUT_COLUMN = "CT",
  RADIUS = 20, NEST_SPECIFICITY = 0.25, BOUNDARY_SPECIFICITY = 0.05
)
distance <- GetDist2Boundary(boundary)
groups <- c("0", "1")
metrics <- GetSpatialMetrics(
  distance, CELL_TYPE_COLUMN = "CT", CELL_TYPES_OF_INTEREST = groups,
  SAMPLE_ID = "demo"
)
metrics$Overview

long <- FlattenSpatialMetrics(metrics, INCLUDE_QC = TRUE)
wide <- FlattenSpatialMetrics(metrics, WIDE = TRUE)
dictionary <- attr(long, "SynoraFeatureDictionary")
head(dictionary[c("Feature", "Formula", "RecommendedTransform")])
```

`GetBoundary()` assigns Nest, Boundary, Outside and Noise. With the default
direction, distance is positive toward Nest, zero at the boundary and negative
outside. Keep the coordinate scale consistent across samples. An odds ratio
above one indicates increasing odds of group membership per 10 distance
units of positive Nest depth by default.

The long table holds estimates, confidence limits where available, `Detail`
and `Caveat`. The wide table has one row per sample. Alongside each estimate,
it stores a `__caveat` column and, where available, `__ci_low`, `__ci_high`
and `__detail` columns. Select `wide[dictionary$Feature]` for just the
measurements. Keep the structured object for auditing.

| Question | Where to look in `metrics` |
| --- | --- |
| How common is a group in the sample? | `$CellTypeAbundance` |
| What fraction of a region belongs to the group? | `$Compartments`, which also reports enrichment relative to sample abundance |
| Where do the cells of this group reside? | `$CellTypeLocalization` |
| How does composition vary across regions? | `$Diversity` and `$CompositionalDivergence` |
| Is there enough positive Nest depth to interpret penetration? | `$SpatialOpportunity` before `$DeepNest` and `$InfiltrationGradient` |

An unavailable gradient can reflect absent Nest depth or a single group in the
model. Check `Gradient_Status` before interpreting an estimate. A missing
value does not establish biological exclusion.

## Working with the 1.3.0 panel

`GetSpatialMetrics()` returns a `SynoraSpatialMetrics` object with one table
per measurement domain. The single panel includes regional fractions,
boundary-to-nest ratio, composition, enrichment, allocation, diversity and
divergence, distance distributions, depth-weighted composition, gradients
and boundary score summaries. Availability depends on the supplied columns
and the observed cells.

- With stratified annotations, `Boundary_Inner` and `Boundary_Outer` describe
  subsets of Boundary. Summing all three double counts cells.
- Automatic rarefaction uses the floor of the 10th percentile of valid sample
  capacities within each cohort. Specify `RAREFACTION_N` for a shared depth
  or set `SKIP_RAREFIED_RICHNESS = TRUE` to omit rarefaction.
- `SKIP_INFILTRATION_GRADIENT` and `SKIP_DISTANCE_CORRELATIONS` can disable
  the corresponding fits. Skewness and excess kurtosis have no separate
  switches in this release.

### Support and export

`MIN_RELIABLE_N` defaults to 20. It flags small denominators and affects
spatial opportunity status. Fraction estimates retain their measured values.
`FlattenSpatialMetrics()` adds caveats to affected estimates when the sample
noise or missing annotation fraction exceeds 0.05. Configure these limits
with `NOISE_FRACTION_THRESHOLD` and `MISSING_ANNOTATION_THRESHOLD`.

```r
selected <- GetSpatialMetrics(
  distance, CELL_TYPE_COLUMN = "CT", SAMPLE_ID = "demo",
  CELL_TYPES_OF_INTEREST = groups,
  MIN_RELIABLE_N = 20, SKIP_RAREFIED_RICHNESS = TRUE
)
flat <- FlattenSpatialMetrics(
  selected, DROP_NOISE = TRUE, DROP_MISSING_ANNOTATION = TRUE, INCLUDE_QC = TRUE
)
head(flat[c("Feature", "Value", "Caveat")])
```

The two export options also remove divergence pairs involving the omitted
regions. Whole-sample denominators and the saved structured result are
unchanged. For a 1.4 workflow with Core and Extended panels and separate
`ApplySpatialQC()` support rules, see the
[1.4.0 documentation](https://github.com/GabrielJuntengLi/Synora).

## Cohort workflows

For an in-memory cohort, supply a named list of distance tables or use
`SAMPLE_COLUMN` to split a single table. Keep group definitions consistent
using `CELL_TYPES_OF_INTEREST`. A named list can combine related annotations.
Overlapping groups restrict the interpretation of compositional statistics.

For file-based runs, `GetBoundary()`, `GetDist2Boundary()` and
`GetSpatialMetrics()` share the `ChunkSlides()` interface. The example
below creates a one-sample manifest and previews the assignment.

```r
input_path <- tempfile(fileext = ".rds")
saveRDS(distance, input_path)
manifest <- data.frame(SampleID = "demo", DistanceFile = input_path)
plan <- GetSpatialMetrics(
  manifest, CHUNK = TRUE, N_JOBS = 1, PLAN = TRUE,
  OUT_DIR = tempdir(), CELL_TYPE_COLUMN = "CT", CELL_TYPES_OF_INTEREST = groups
)
```

Use `PLAN = FALSE` to process the manifest, `CHUNK_ID` to select a job or
`GetSpatialMetricsFiles()` for explicit output paths. Use separate output
directories when changing release or settings because completed files are
skipped on resume. `SynoraFormats()` lists available storage formats.

For comparable rarefaction across separate jobs, plan the depth across
the cohort with `RarefactionPlan()` and join `RAREFACTION_N` by sample ID.
Use `DistanceBinBreaks()` for shared distance bins when computing entropy.

## Documentation and support

See `?Synora`, `?GetSpatialMetrics` and `?FlattenSpatialMetrics` for arguments
and definitions. [Release notes](NEWS.md) cover changes between versions.
Report problems to the [issue tracker](https://github.com/lzxlab/Synora/issues)
with your package version and a reproducible example.

Licensed under GPL-3.

## Citation

> Li J-T, et al. *Synora: vector-based boundary detection for spatial omics.*
> bioRxiv (2026). [doi:10.64898/2026.02.26.708395](https://doi.org/10.64898/2026.02.26.708395)
