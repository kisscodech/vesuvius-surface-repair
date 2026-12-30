# Surface recovery results

Each row in the source tables represents one masked region. Each region has equal weight. Errors are in micrometers. Normal error is the mean absolute displacement along the local normal of the hidden reference mesh. The 95th percentile is over region means. Wins and ties compare those means. The paired gain is the median of within-region differences, positive when collar is better. The geometry screen is shown separately. Raw rows include rejected solutions.

The official comparator is the pinned Windows executable, including its own optimization and stopping rules. The SciPy approximation is a sensitivity check only. A mask can cover multiple nodes on the same sheet. Scroll inventories overlap between experiments and repeated observations are correlated. Do not pool counts for significance testing.

## Held-out ATLAS surfaces

216 masks, 33,048 hidden nodes. Median paired gain against the executable was 1.113 µm (0.123 voxel at each scan’s spacing). The SciPy solver reported convergence for 197 masks.

| Method | Median normal | p95 normal | Median XYZ | Collar wins | Ties | Flagged |
|---|---:|---:|---:|---:|---:|---:|
| Collar | 1.607 | 5.200 | 1.691 | — | — | 0 |
| Villa executable | 2.909 | 7.234 | 3.006 | 195 | 0 | 0 |
| Harmonic | 2.219 | 7.480 | 2.342 | 160 | 7 | 1 |
| Biharmonic | 1.616 | 5.207 | 1.700 | 93 | 40 | 0 |
| Triharmonic | 2.318 | 6.406 | 2.581 | 177 | 1 | 0 |
| Villa objective in SciPy | 2.958 | 7.256 | 3.136 | 196 | 0 | 0 |

On the 216 proposals passing the collar geometry checks, median normal error was 1.607 µm for collar versus 2.909 µm for Villa on the same masks. Collar won 195 of these.

| Inventory or size | Masks | Villa median | Collar median | Paired gain | Wins |
|---|---:|---:|---:|---:|---:|
| PHerc0343 | 36 | 2.109 | 1.284 | 0.878 | 34 |
| PHerc0358 | 36 | 3.003 | 1.805 | 1.232 | 33 |
| PHerc0483 | 36 | 2.274 | 1.380 | 0.951 | 32 |
| PHerc0490 | 36 | 3.164 | 1.698 | 1.393 | 32 |
| PHerc0841 | 36 | 3.784 | 1.812 | 1.642 | 33 |
| PHerc0846 | 36 | 3.293 | 1.506 | 1.113 | 31 |
| Radius 3 | 72 | 1.798 | 1.037 | 0.708 | 68 |
| Radius 6 | 72 | 3.078 | 1.618 | 1.521 | 63 |
| Radius 10 | 72 | 4.898 | 2.427 | 1.980 | 64 |

Largest regression by mean normal error was PHerc0846B-x02055-y05700-z11189 at row 99, column 103. Collar gave 6.22 µm and Villa 3.14 µm. The collar geometry screen returned “passed”.

[Per-mask values](results/test.csv) · [Converter values](results/cli-test.csv)

## Original tifxyz spacing

98 masks, 14,338 hidden nodes. Median paired gain against the executable was 10.541 µm (1.214 voxel at each scan’s spacing). The SciPy solver reported convergence for 90 masks.

| Method | Median normal | p95 normal | Median XYZ | Collar wins | Ties | Flagged |
|---|---:|---:|---:|---:|---:|---:|
| Collar | 16.228 | 68.356 | 17.029 | — | — | 2 |
| Villa executable | 34.130 | 102.703 | 36.738 | 85 | 0 | 1 |
| Harmonic | 39.804 | 160.836 | 40.849 | 92 | 0 | 6 |
| Biharmonic | 17.970 | 91.109 | 21.080 | 73 | 2 | 2 |
| Triharmonic | 16.203 | 67.144 | 16.923 | 35 | 31 | 4 |
| Villa objective in SciPy | 32.726 | 108.546 | 34.725 | 84 | 0 | 1 |

On the 96 proposals passing the collar geometry checks, median normal error was 16.082 µm for collar versus 31.833 µm for Villa on the same masks. Collar won 83 of these.

| Inventory or size | Masks | Villa median | Collar median | Paired gain | Wins |
|---|---:|---:|---:|---:|---:|
| PHerc0009B | 24 | 26.502 | 16.248 | 10.963 | 22 |
| PHerc0211 | 20 | 17.235 | 13.473 | 5.384 | 17 |
| PHerc0343 | 20 | 57.138 | 29.287 | 15.213 | 17 |
| PHerc0814 | 5 | 21.957 | 10.978 | 11.207 | 4 |
| PHerc0841 | 24 | 45.388 | 24.666 | 13.802 | 20 |
| PHerc1447 | 5 | 18.098 | 11.141 | 6.957 | 5 |
| Radius 3 | 34 | 13.584 | 7.836 | 6.085 | 29 |
| Radius 6 | 34 | 33.311 | 16.015 | 14.090 | 31 |
| Radius 10 | 30 | 68.590 | 42.993 | 19.751 | 25 |

Largest regression by mean normal error was 20260221022814-20 at row 93, column 195. Collar gave 95.46 µm and Villa 72.73 µm. The collar geometry screen returned “passed”.

[Per-mask values](results/native.csv) · [Converter values](results/cli-native.csv)

## Transferred gap outlines

50 masks, 970 hidden nodes. Median paired gain against the executable was 5.156 µm (0.632 voxel at each scan’s spacing). The SciPy solver reported convergence for 50 masks.

| Method | Median normal | p95 normal | Median XYZ | Collar wins | Ties | Flagged |
|---|---:|---:|---:|---:|---:|---:|
| Collar | 4.820 | 14.977 | 5.525 | — | — | 2 |
| Villa executable | 10.913 | 23.632 | 11.451 | 41 | 0 | 1 |
| Harmonic | 12.648 | 53.242 | 12.811 | 49 | 0 | 2 |
| Biharmonic | 6.039 | 16.361 | 6.410 | 37 | 1 | 2 |
| Triharmonic | 5.237 | 16.097 | 5.600 | 12 | 21 | 2 |
| Villa objective in SciPy | 11.432 | 23.615 | 11.794 | 41 | 0 | 1 |

On the 48 proposals passing the collar geometry checks, median normal error was 4.740 µm for collar versus 10.472 µm for Villa on the same masks. Collar won 39 of these.

| Inventory or size | Masks | Villa median | Collar median | Paired gain | Wins |
|---|---:|---:|---:|---:|---:|
| PHerc0009B | 10 | 11.116 | 3.804 | 6.552 | 9 |
| PHerc0211 | 10 | 7.347 | 2.680 | 3.432 | 9 |
| PHerc0343 | 10 | 14.995 | 8.165 | 6.489 | 9 |
| PHerc0814 | 10 | 3.501 | 2.875 | 0.416 | 6 |
| PHerc0841 | 10 | 13.404 | 6.969 | 5.909 | 8 |

Largest regression by mean normal error was 20260225160055 at row 102, column 79. Collar gave 4.85 µm and Villa 2.76 µm. The collar geometry screen returned “passed”.

[Per-mask values](results/shapes.csv)
