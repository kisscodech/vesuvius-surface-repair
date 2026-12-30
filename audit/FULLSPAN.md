# Full-span XY check

Proposed 30 December 2026 after reviewing the center-slab screen. This additional diagnostic is exploratory. The original paired scores do not change.

The original 21-plane window extends 40 voxels each way from the center. On PHerc0814 gap 38 only 53 of 154 filled nodes lie in that span. On PHerc0009B gap 15 only 25 of 35 do. A low angular discrepancy on that subset alone does not establish the orientation at the ends.

At every changed grid node, take the center of the nearest CT voxel and require all voxels in a 53 × 53 XY neighborhood on that slice. Estimate the projected mesh tangent from the centered row and column coordinate differences, crossed with the XY plane normal. Treat projections shorter than 20% of the 3D unit normal as too close to horizontal sheets for stable XY assessment. As in the previous angular test, estimate the CT direction from a 2D structure tensor with 1.2-pixel Gaussian smoothing before gradients, 5-pixel smoothing of squared products, coherence ≥ 0.35 and total power > 1. The 26-pixel radius accounts for both Gaussian kernels and the central gradient. Measure undirected angular mismatch at the center only. Count each proposed node once, regardless of segment length.

Before scoring, set the full-span review rule to withhold automatic selection for any missing neighborhood, under 80% reliable node directions, median disagreement over 12° or over 10% reliable directions differing by more than 30°. A pass means ready to inspect. This does not test thickness, identify a specific layer among parallel layers, establish that the mesh is correct or grant permission to use any edit. Thresholds are heuristic. The central screen and this check have different sampling weights and their scores need not agree.

## Cross-check on earlier examples

On the original eight visible real gaps, both algorithms passed this check at two sites and were flagged at the other six. In this comparison only, the original collar proposals and Villa were scored before any subsequent CT-guided displacement. Three supplemental public blocks, 6 MiB total, ensured both had raw coverage at every node. The earlier three masked examples were also checked against the unmodified published mesh. The detector held two of those three unmodified reference patches due to limited directional evidence. Treat a hold as a review question, never proof of a bad repair.

| Real gap | Nodes | Reliable for collar | Median angular mismatch | Above 30° | Decision |
|---|---:|---:|---:|---:|---|
| PHerc0814 #38 | 154 | 150 | 5.32° | 1 | Inspect |
| PHerc0009B #15 | 35 | 32 | 9.36° | 1 | Inspect |
| PHerc0814 #4 | 36 | 30 | 10.46° | 5 | Hold |

See [all comparisons](fullspan.csv) including the five PHerc1447 gaps. Different proposals can sample slightly different image positions. The angular metric measures consistency, not position error.

From the repair directory, after preparing the original viewer data, run `python -m audit.recheck --fetch` to fetch the three additional blocks and recreate the table. Use `python -m audit.recheck` for an offline repeat. Run `python -m pytest -q audit/test_fullspan.py` for positive, negative, incomplete-coverage and invalid-input controls. The synthetic negative control rotates only the tissue outside the earlier central window.

For a local check, call `node_check(filled_xyz, hole, root, tiles=False, details=True)` from `audit.fullspan`. Supply one interior, 8-connected Boolean mask and its filled mesh in the exact source frame. Use a local compatible Zarr v2 level-0 array or set `tiles=True` for z_y_x.bin cache files. The caller is responsible for matching volume IDs. The returned coordinates and per-node judgments are intended for local review.

## Original masked score replay

Run `python -m audit.replay` after the three original masked experiments. This reruns the collar estimator, independently recomputes its reference-normal score with explicit centered differences and tests whether the original masked inputs can leak through the solver. On all 364 masks (48,356 nodes) predictions and weights were identical after replacing hidden NaNs with an arbitrary finite XYZ triple. The geometry flags matched and the largest difference from the original reported scores was under 5 × 10⁻¹⁴ µm. See [the replay record](replay.json). The same estimator and data were used. This is a consistency check, not an independent replication of the acquisition or the external converter.
