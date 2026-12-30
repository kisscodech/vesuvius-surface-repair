# CT-guided repair of papyrus surfaces

Repair small interior holes in a Vesuvius Challenge `tifxyz` mesh without moving its observed vertices. The tool estimates the missing shape from the rim, then uses the local direction of the papyrus in the CT scan to adjust the fit. It saves a **separate proposal, a mask of changed nodes and a record of every decision**. It runs on a CPU.

In the example below, the surface crosses a dark region between layers. The three methods sample the same scan. The dashed cyan line is another tracing of the area, chosen by its agreement with the visible rim. The CT solver does not see that tracing.

![PHerc0009B gap 13. Three flattened CT samples above and matching XY sections below. The CT-guided result follows the second tracing most closely.](figures/PHerc0009B-13.png)

*PHerc0009B, 109 absent nodes. Mean distance to the second mesh was 39.79 µm for Villa, 23.28 µm for geometry alone and 11.69 µm with CT guidance. [Vesuvius Challenge CT, CC BY-NC 4.0, cropped and annotated](DATA.md).*

## Try the same case

Use Python 3.11 in a clean environment. No account, GPU, trained model or Villa installation is needed for this demo. It retrieves the selected public surface and 20 local CT blocks (about 40 MiB plus the mesh), checks their SHA-256 hashes and writes `example-output/`.

```sh
python -m pip install numpy scipy tifffile Pillow
python demo.py --fetch
```

The demo verifies exactly 109 newly proposed positions and unchanged coordinates everywhere else. Open `example-output/example-output.tifxyz` on PHerc0009B volume **20250521125136**. The sibling `proposed.tif` marks the changes. In `provenance.json`, search for component 13 to inspect the method weights and conflicts. Rerun offline with `python demo.py --output second-review`. Every run requires a new output directory.

## What changed on real mesh gaps?

The primary comparison used **ten previously untested source gaps on five meshes** from PHerc0009B and PHerc0814. Each had a second continuous mesh in the same scan frame that matched at least 80% of the observed rim within two voxels and 20°. We compared each proposed point to the nearest triangle of that fixed patch, averaged within a gap and took the median across gaps. All ten are included, even if a safety check withheld the proposal.

| Method | Median distance to second mesh | Gaps closer than Villa |
|---|---:|---:|
| Villa `vc_tifxyz2obj --inpaint` (583a11a) | 26.44 µm | — |
| Mixed interpolation from the rim | 16.18 µm | 8/10 |
| Fixed triharmonic interpolation | 15.10 µm | 9/10 |
| **Rim interpolation with CT guidance** | **12.60 µm** | **9/10** |

The CT step improved five gaps over geometry alone, worsened one and left four small gaps unchanged. Eight gaps passed the checks for inspection, totaling 762 of 834 requested nodes. Two were withheld. All eight retained proposals were closer to the second mesh than Villa on these cases. Reversing the triangulation gave the same overall 9/10 win count. [All measurements](results/extended/guided.csv) · [Aggregates](results/extended/comparison.json) · [Peer selection](extended/README.md) · [Converter checks](results/extended/interchange.json).

![PHerc0814 gap 37. The CT update corrects a geometry-only regression against the second tracing.](figures/PHerc0814-37.png)

*PHerc0814 gap 37. The geometry-only fill was farther from the second tracing than Villa. CT guidance brought it closer. [Image credit and terms](DATA.md).*

### Where it fails

- [PHerc0009B gap 14](figures/PHerc0009B-14.png) had higher error than Villa. Strong local orientation conflicts stopped the export.
- [PHerc0009B gap 27](figures/PHerc0009B-27.png) passed, yet CT motion increased the distance from 19.49 to 20.29 µm. Checks can miss errors.
- Six other new gaps met only a looser rim criterion. Five had CT available. Four of those five were closer than Villa, but their median was slightly **worse** with CT than with geometry alone. [Sensitivity results](results/extended/comparison.json).
- On [64 strictly matched PHerc0500P2 gaps](revisions/README.md) at different grid spacings, geometry alone scored 2.64 µm versus Villa's 6.84 µm and won 54 times. Fixed biharmonic interpolation scored 2.50 µm. CT refinement was disabled on those grids. On [four gaps within one automatic tracing](extended/SECOND.md), Villa had a lower median. We keep these comparisons separate.

**The evidence measures agreement with alternate geometry.** A missing mesh region can be intentional. It need not correspond to physical damage. Some references can reflect the same underlying automatic tracing or earlier repairs. Parallel layers can also produce plausible directions on the wrong sheet. The measurements do not establish the true winding, readable text or additional readable area. Review each change in CT.

## Use your own data

```sh
python repair.py source.tifxyz proposed-only
python repair.py source.tifxyz checked-copy --ct /path/to/matching.zarr/0
```

The input directory should contain only `x.tif`, `y.tif`, `z.tif` (single-plane float32) and a `meta.json` with format tifxyz and two positive scale values. A negative or nonfinite coordinate marks an absent node. Extra sidecars require separate review. To restrict work to complete gaps, pass `--selection selection.tif` with nonzero pixels only at missing nodes. Original metadata beyond scale is not propagated. Keep your volume association and provenance.

The optional CT path must match the mesh’s exact level-zero coordinate frame. The reader accepts uncompressed Zarr v2, uint8, 128³ chunks, Z/Y/X order and slash-separated keys. Use `--tiles` with a directory of matching `z_y_x.bin` blocks instead. CT mode requires scale [0.05, 0.05], or 20 voxels per mesh step. Missing coverage, weak evidence, geometric defects or strong angular conflicts cause a hold. A hold leaves the input gap unchanged in the output.

## Method and audit trail

1. Isolate 8-connected gaps of at most 320 nodes in boxes up to 21 × 21 with a five-node clean rim. Hold all observed positions fixed.
2. Solve harmonic, biharmonic and triharmonic extensions. Temporarily hide two additional rings and fit nonnegative weights summing to one on those known nodes. Apply the weights to the three original fills.
3. On gaps of at least 64 nodes, estimate local layer normals from 3D CT structure tensors at edge midpoints. Fit normal offsets by robust least squares, capped at six voxels. Smaller fills retain the geometry solution.
4. Screen edge lengths, triangle orientation, 3D direction conflicts and XY consistency across **every proposed node**. Keep weak and missing measurements explicit. The XY check can also reject intact surfaces.

[Reproduce tests and figures](REPRODUCE.md) · [CT method choices](GUIDANCE.md) · [Full-span checks](audit/FULLSPAN.md) · [Original 364 deliberately masked tests](RESULTS.md) · [Data and licenses](DATA.md).

Original software is [MIT licensed](LICENSE). The comparison figures have separate data terms. OpenAI Codex assisted with implementation, experiments and documentation. This is an independent contribution to the [Vesuvius Challenge](https://scrollprize.org/2026_open_problems).
