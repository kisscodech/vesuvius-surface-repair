# Transferring real gap shapes to known surfaces

**Secondary experiment, 30 December 2026.** We copied ten missing-region outlines from PHerc1447 onto five complete mesh regions per outline, one per other scroll. The [frozen collar method](FREEZE.md) recovered the withheld coordinates more closely than the installed Volume Cartographer converter in 41 of 50 cases. Its median paired reduction in mean absolute normal displacement was 5.16 µm, or 0.63 voxel when each difference is divided by its own scan spacing. Against fixed triharmonic interpolation the median paired reduction was zero, with 12 wins, 21 ties and 17 losses. This test gives little evidence that adapting the mixture helps with these shapes.

## All 50 cases, including flagged repairs

Errors are in µm. Each case contributes one mean error, regardless of size. Normal displacement uses centered differences on the withheld reference, following the [primary protocol](PROTOCOL.md). XYZ is Euclidean displacement. The last column counts cases where collar achieved lower, equal or higher normal error than the row method.

| Method | Median normal | 95th percentile normal | Median XYZ | Flagged | Collar wins / ties / losses |
|---|---:|---:|---:|---:|---:|
| Harmonic | 12.65 | 53.24 | 12.81 | 2 | 49 / 0 / 1 |
| Biharmonic | 6.04 | 16.36 | 6.41 | 2 | 37 / 1 / 12 |
| Triharmonic | 5.24 | 16.10 | 5.60 | 2 | 12 / 21 / 17 |
| Collar | 4.82 | 14.98 | 5.53 | 2 | — |
| [SciPy objective comparator](baseline.py) | 11.43 | 23.61 | 11.79 | 1 | 41 / 0 / 9 |
| [Installed converter, 583a11a](villa_cli.py) | 10.91 | 23.63 | 11.45 | 1 | 41 / 0 / 9 |

All 50 SciPy solves reported convergence. The converter filled all 970 masked nodes. Both the converter and collar passed the local geometry screen on 48 cases. On that common subset the median normal errors were 10.47 and 4.74 µm respectively, with 39 collar wins.

| Target | Median collar | Median converter | Collar wins out of 10 |
|---|---:|---:|---:|
| PHerc0009B | 3.80 | 11.12 | 9 |
| PHerc0211 | 2.68 | 7.35 | 9 |
| PHerc0343 | 8.17 | 15.00 | 9 |
| PHerc0814 | 2.87 | 3.50 | 6 |
| PHerc0841 | 6.97 | 13.40 | 8 |

Both collar flags occurred on PHerc0841. The untouched reference also triggered the screen for both crops. Component 25 produced an edge-length flag on both collar and reference. The converter passed there despite 92.98 µm mean normal error. On component 6, collar had a collapsed face while the converter and reference showed a fold. These cases warrant checking the CT before interpreting the reference or accepting a repair.

## Reproduce the transfer

Run `& ..\.venv\Scripts\python.exe -B .\shapes.py` from the repair directory with the six [verified native meshes](native-sha256.json) and the converter installed. [The script](shapes.py) reuses the frozen evaluation code and the converter wrapper. [The complete results](results/shapes.csv) record all predictions as errors, solver status, mask silhouettes and placement.

1. Find 8-connected invalid components in the PHerc1447 mesh. Keep every component whose bounding box plus five surrounding rows and columns contains no other invalid node and fits inside the mesh. This gives ten masks of 4–62 nodes. Preserve orientation and grid shape across targets. Physical dimensions can change with mesh spacing.
2. Exclude every padded window from [the circular native experiment](native.py). For each of the other meshes initialize NumPy's default generator with seed 30. Place masks by descending padded area, breaking ties by component number. Select uniformly from complete remaining boxes in row-major order and exclude the entire selected box before placing the next mask. All 50 fit. The padded boxes have no grid overlap with each other or the native circular windows. Scrolls and masks recur, so the cases are correlated.
3. In the CSV, source_row/source_col and row/col are zero-based upper-left coordinates of the tight bounding box on source and target. The mask column stores one binary string per row separated by a slash. A 1 is withheld. Expand the box by pad on each side for evaluation. The villa columns measure the independent SciPy solver and the cli columns measure the installed converter. The reference_safe column applies the geometry screen to the untouched mesh for context.

These are deliberately hidden coordinates on surfaces that had values. The experiment tests shape transfer, leaves the ten original gaps unchanged and cannot validate a natural repair, sheet identity or downstream readability. The meshes come from the [Vesuvius Challenge public data](https://scrollprize.org/data), with exact paths in [native.py](native.py).
