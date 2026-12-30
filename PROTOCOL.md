# Surface repair experiment, 30 December 2026

## Fixed before evaluation

Can a local, geometry-only interpolator recover deliberately withheld nodes of a papyrus surface more faithfully than an existing tool's geometric objective? This tests agreement with a published mesh. It cannot establish correctness in an actual gap.

Use the two revision-pinned public ATLAS-15k shards 6 and 12 listed in atlas.py, only rows marked 3DINK_PRIZE_ALLOWED. Pool A/B suffixes by inventory number. Use PHerc0306 and PHerc0800 for development only. All other inventories are held out. Rank patches in each inventory by SHA-256 of the ATLAS ID, take the first 36 eligible distinct IDs. Assign radii 3, 6, 10 grid intervals cyclically in that order. Use one circular mask per patch, centered on the fully observed (2r + 11) square nearest the center in grid coordinates, ties in row-major order. Selection uses the validity mask alone. Never feed true values in the mask to any solver. Record mask location, identifier and all comparisons. Patches can overlap and errors within a scroll may be correlated.

Evaluate harmonic, biharmonic and triharmonic interpolation and a convex mixture chosen by temporarily masking two additional axial rings and minimizing visible-ring squared XYZ error. Compare against an independent solver for the pinned Villa InpaintSurface objective. Report solver status. The official executable remains a separate check. Freeze one candidate before evaluating the held-out set. Reject nonphysical proposals with the same local geometry screen in collar.py. Include rejections in the raw evaluation and report counts separately.

Primary outcome is the median across holes of within-hole mean absolute displacement along the reference surface normal in micrometers. Use centered row and column differences of the original mesh only for scoring. Also report XYZ Euclidean error, 95th percentile of hole means, paired wins and results by scroll and size. Round all predictions to float32 as for tifxyz export. Report failures and effect size in voxels, including whether the difference is likely to matter. Compare only the same hides across methods.

Secondary experiments on other meshes or mask shapes must be labeled separately. Imaging and visual inspection are independent safeguards, not part of the fitting process. No ink, letter or join interpretation. No contribution will be represented as validated on natural gaps on these numbers alone.
