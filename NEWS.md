# Synora 1.3.0

## Measurements and export

- `GetSpatialMetrics()` returns a structured `SynoraSpatialMetrics` object.
  Replace earlier wide-table calls with `FlattenSpatialMetrics(x, WIDE = TRUE)`.
  The default long export includes formulas, confidence limits where
  available, caveats and a `SynoraFeatureDictionary` attribute.
- The single panel includes regional composition, group allocation,
  enrichment, diversity, divergence, signed distance, depth-weighted
  penetration, gradient models and boundary score summaries.
- Inner and outer summaries use the stratified boundary column when available.
  Skewness and excess kurtosis are included. Rarefaction runs by default
  for eligible diversity estimates. Use `SKIP_RAREFIED_RICHNESS = TRUE`
  to omit it.
- `MIN_RELIABLE_N` defaults to 20 at derivation. The flat export retains
  Noise and MissingAnnotation by default. Noise and missing annotation
  fraction caveats each use a 0.05 threshold.
- Use `INPUT_COLUMN` in `GetBoundary()` and `COMPARTMENT_COLUMN` in
  `GetDist2Boundary()` in place of the deprecated `ANNO_COLUMN` aliases.
  `GetSpatialMetrics()` still uses `ANNO_COLUMN` for the fixed compartments.
- Distance entropy uses the resolved bin grid. The old per-bin fraction
  and composition tables are no longer returned.

## Cohorts

- `CHUNK = TRUE` supports file manifests, planning and resumable processing
  for all three stages. `GetSpatialMetricsFiles()` supports explicit paths.
- `RarefactionCapacity()`, `CohortRarefactionPlan()` and `RarefactionPlan()`
  support consistent rarefaction depths across jobs. `DistanceBinBreaks()`
  provides a shared distance grid. `SynoraFormats()` reports format availability.
