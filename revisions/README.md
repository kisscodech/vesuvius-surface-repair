# Real mesh gaps on PHerc0500P2

In the strict cohort, collar was closer than Villa to a second tracing in **54 of 64 gaps**. Each observation is a region of missing vertices already present in a published surface. The test estimates agreement with nearby geometry in another published mesh. A hole in a mesh does not establish physical damage to the papyrus, and agreement cannot prove correct winding or legibility.

[Selection rule](SELECT.md) · [Selected pairs](selected.csv) · [Aggregates](scores.json) · [Source-level summaries](source-stats.csv) · [Inputs](cross-inputs.json)

## Main results

The table reports the median of per-gap mean distances to the nearest triangle of a fixed reference patch, in micrometers. Each gap has equal weight. The primary and relaxed-only sets have disjoint source component IDs. The sensitivity subset reuses observations.

| Cohort | Gaps | Nodes | Villa | Collar | Biharmonic | Triharmonic | Collar wins vs Villa |
|---|---:|---:|---:|---:|---:|---:|---:|
| Strict | 64 | 1,095 | 6.84 | 2.64 | 2.50 | 2.64 | 54/64 |
| Additional relaxed matches | 65 | 839 | 8.20 | 5.13 | 4.54 | 5.13 | 54/65 |
| Across tracing series, relaxed | 5 | 51 | 8.20 | 7.00 | 5.98 | 7.81 | 4/5 |

The strict median paired reduction was 3.45 µm, or 1.56 voxels. The 95th percentile of mean gap error was 19.27 µm for Villa and 6.51 µm for collar. Reversing the reference triangulation gave 54/64 wins. Median paired reductions were positive for 13 of 16 strict source meshes and 18 of 20 additional sources. One reference, 20250628074500, supplied 27 strict matches. Excluding those leaves 31/37 wins. Ordinary biharmonic interpolation achieved a lower median and beat collar on 38/64 strict gaps. The evidence supports local higher-order interpolation against the installed comparator. The adaptive weighting still needs improvement.

- Largest strict gain came from 20250609204953 gap 32, target 20250716055230. Mean distance fell from 37.81 to 13.93 µm.
- Largest strict regression came from 20250611172135 gap 43, target 20250716055233. Mean distance rose from 2.11 to 5.09 µm.
- The largest relaxed-only regression came from 20250716055229 gap 18, target 20250628074500. Mean distance rose from 2.66 to 6.24 µm.

## Method and limitations

All 46 present, nonsuperseded transforms in the pinned PHerc0500P2 volume 20250526151718 were checked as both possible source and target, without self-pairing. Voxel size is 2.215 µm. Grid steps are approximately 38.98 voxels on 39 meshes and 77.96 voxels on seven. Twenty-six segment IDs begin before August 2025 and twenty are from August or September. These groups identify two acquisition or tracing series for an exploratory check only. Their names do not certify authorship, manual review or processing independence.

1. The [existing geometric screen](../repair.py) returned 976 proposals, all on earlier segments. This study is conditional on that screen. Unknowns are actual interior gaps with clean surrounding geometry. The raw surface remains unmodified.
2. The 976 × 45 pairings give 43,920 possible comparisons. A nearest-vertex bound eliminated pairs with fewer than 80% of rim points within 4 voxels plus 1.6 target steps of any target vertex. Every retained triangle has a corner within that step bound. The [3,098 survivors](cross-matches.csv) were checked against finite target triangles near the observed axial rim. A strict match requires 80% within 2 voxels and 20° under a consistent orientation sign. The relaxed limits are 4 voxels and 30°. All distances are in scan coordinates. Length and area checks use the actual grid step. Mesh suitability checks are in [the original overlap protocol](../OVERLAP.md).
3. Of 250 passing at least the relaxed rim test, 74 lacked target coverage, 12 had a geometry warning and four had inconsistent grid correspondence. This left 74 strict and 86 additional continuous candidate pairs. We chose one reference per source gap using only rim measurements. The tie-break and ranking rule was written after screening counts and before reading the error scores. No boundary projection excluded a chosen pair. Only five pairs with continuous coverage crossed the August split, all under the relaxed criterion. The other comparisons can share tracing or interpolation history.
4. The installed Villa converter used the same five-node margin as the geometry solver. The [node table](cross-nodes.csv) includes all scored pairs, including alternate targets. [Verification](checks.py) confirmed the 46 canonical sets of valid float32 XYZ coordinates are distinct even if reordered, deduplicated or padded differently. The 129 selected observed rim sets are also distinct. These checks cannot rule out partial copies, correlated errors or nearby gaps on the same sheet. This is a single-scroll, exploratory transfer study. Do not treat the 129 measurements as independent human labels.

## Replay

From the parent repair directory with its pinned environment and [converter](../README.md), run the following. The first command fetches only 63,236,817 bytes of public geometry when no data are cached. It uses the bundled URL and hash manifest. The other commands work offline. Set the optional VILLA_TIFXYZ2OBJ path if the pinned Windows converter is installed elsewhere.

```text
python revisions/cross_data.py --fetch
python revisions/cross_match.py
python revisions/score.py
python revisions/checks.py
```

To verify already supplied results without fitting again, run the first, third and fourth commands. Repeating cross_match.py regenerates the comparisons. Geometry lives under revisions/data and should remain outside a source archive. Inputs are from [Giorgio Angelotti et al., Vesuvius Challenge – CT Scans of Herculaneum Papyri](https://scrollprize.org/data), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). We derived mesh comparisons and statistics. No CT images, ink readings or personal information are needed for this experiment.
