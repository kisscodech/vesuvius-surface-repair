# Do other meshes cover real gaps?

**Exploratory check, 30 December 2026.** Of 79 real gaps in two inventories, one on PHerc0814 had a close rim match and continuous coverage in a second mesh. There the collar repair was closer to the second mesh than the installed Volume Cartographer tool by 7.10 µm on average. Relaxing the matching criteria yielded one additional usable case, where the converter was closer by 7.60 µm. Both cases use the same CT scan. They give no reliable estimate of how often either method is better.

[All pairings and self-checks](results/overlap.csv) · [Distances by missing node](results/overlap-nodes.csv) · [Comparison code](overlap.py) · [Source frames and hashes](survey-inputs.json)

## The two comparisons

Distances are unsigned distances from each proposed XYZ node to its nearest point on a fixed patch of the second mesh. The table reports means in µm. PHerc0814 volume 20250804134230 has 9.362 µm voxels. Both meshes in each pair use that same coordinate frame.

| Rim criterion | Source segment and gap | Second segment | Nodes | Collar | Installed 583a11a converter | Harmonic | Biharmonic | Triharmonic |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Main | 20250926051122 #38 | 20250925182632 | 154 | 20.72 | 27.82 | 68.44 | 22.99 | 20.72 |
| Relaxed only | 20250925161630 #21 | 20250926051122 | 121 | 30.79 | 23.18 | 20.53 | 27.98 | 30.79 |

- **Gap 38** had 43 of 49 rim points within 2 voxels with consistent normals. The median rim distance was 0.267 voxel. On the 154 missing nodes, mean distances in voxels were 2.21 for collar and 2.97 for the converter. Their respective 95th percentiles were 5.82 and 6.93. Collar was closer at 86 nodes. The reference crop covers target rows 110–131 and columns 922–940, inclusive.
- **Gap 21** matched at 50 of 64 rim points under the main criterion, just below 80%. Under the relaxed criterion 56 matched. The median rim distance was 0.647 voxel. Mean distances in voxels were 3.29 for collar and 2.48 for the converter, with 95th percentiles of 9.64 and 7.00. Collar was closer at 30 nodes. The reference crop spans rows 196–221 and columns 1631–1649.
- **Changing the diagonal** used to triangulate every reference quad preserved both directions. With the opposite diagonal the respective mean distances in voxels were 2.25 and 2.94 on gap 38, and 3.25 and 2.40 on gap 21. The collar rule selected pure triharmonic interpolation on both.
- **Two ambiguous matches** passed the relaxed proximity test but failed the coordinate check. Gap 22 on segment 20250925182632 and gap 7 on 20250926051122 mapped to widely separated regions of their respective target meshes. Their maximum affine residuals exceeded 500 and 200 grid intervals. Using the closest surface anywhere on the target could switch between windings within a single gap. We excluded both before comparison.

## Scope and method

1. [The public mesh survey](more.py) took up to six sorted segment IDs per inventory with an eligible transformed mesh for the selected CT frame. It skipped superseded transforms and the exact meshes used in the native circular test. The 32 meshes used 78,660,942 bytes. The existing [repair screen](repair.py) passed 64 PHerc0814 gaps, 15 PHerc0009B gaps, two each on PHerc0139 and PHerc1667, and none on PHerc0800 or PHerc0841. The overlap screen covers the two inventories with at least five passed gaps. This conditions the sample on the collar proposal already passing its local geometry checks.
2. Match every accepted gap to each of the five other meshes for the same inventory. Use only observed nodes sharing an axial edge with the gap. Estimate source normals from centered differences where possible, falling back to a one-sided difference. Keep unmatched or indeterminate normals in the denominator. The candidate target faces must have all three vertices, axial edges from 10 to 32 voxels and cross-product magnitude above 100 squared voxels. Both inventories use a nominal step of 20 voxels.
3. Compute nearest point-to-triangle distances for each rim vertex. Search all retained faces that can come within 10 voxels, including edge and vertex projections. The main criterion requires at least 80% of the rim to be within 2 voxels and 20° of the nearest face normal under a common orientation sign. The relaxed sensitivity check uses 4 voxels and 30°. These are exploratory cutoffs. All 79 self-comparisons passed the main criterion. Of 395 cross-mesh pairings, only one passed the main criterion and four passed the relaxed criterion. None of the 75 PHerc0009B pairings placed a rim point within 10 voxels.
4. Check whether the nearest target triangles belong to one local chart. Fit an affine map from matched source grid coordinates to target triangle centroids in grid coordinates. Require every residual to be at most one grid interval. Add a two-node margin to the target rectangle. Require complete coverage, bounded edge lengths and consistent face orientations across both triangulations. This check was added after seeing matches on widely separated parts of a target mesh.
5. Freeze the reference rectangle before scoring. Run the [collar rule](collar.py), three fixed interpolation orders and the [official converter wrapper](villa_cli.py) on the same source crop with five known rows and columns surrounding the missing component. Compare all predictions at float32 precision to all triangles of the fixed reference patch. Include every node without thresholding the interior distances. Verify no closest point lies on the perimeter of that crop.

## Limits and reproduction

The second meshes may share growth procedures, starting points, registration errors or previous repairs. The close rim correspondence on gap 21 is especially regular. The meshes cannot be assumed independent. Distance to a nearby surface also discounts tangential displacement. A gap in a published mesh does not establish that an actual papyrus layer is missing or continuous there. The observations warrant local CT review before accepting edits. No source geometry was changed.

From the repair directory with the installed converter and downloaded public meshes, run the following offline. If only the manifest is available, use `survey.py --fetch` first to restore the pinned tifxyz inputs under a 100 MB transfer cap. The comparison itself makes no CT requests.

```powershell
& ..\.venv\Scripts\python.exe -B .\more.py
& ..\.venv\Scripts\python.exe -B .\overlap.py
```

In the pair table, equal source and target IDs denote self-checks. A blank median means the median exceeds the 10-voxel search limit. Target boxes use zero-based row and column indices with exclusive stops. The per-node table uses the original zero-based source grid indices.

Derived from the [Vesuvius Challenge public data](https://scrollprize.org/data) under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The [official catalog](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/metadata.min.json) links the mesh and CT frames.
