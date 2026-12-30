# Can a second public mesh check a real gap?

**Additional same-frame validation, 30 December 2026.** We searched three scan volumes for holes in public tifxyz geometry that another segment covers. Ten gaps in new source meshes met the strict rule. On eight of ten, the collar fill was closer than the installed Villa converter to the second mesh. Fixed triharmonic interpolation achieved a lower median and won nine of ten against Villa. The evidence supports local interpolation while leaving its best order uncertain.

A hole is a missing part of a recorded mesh. Its presence does not prove physical loss or damage to the papyrus. Even a fully traced peer surface may reflect the same previous inpainting, segmentation errors or sheet switch. The references are **alternate published geometries**, with no independent human adjudication. Some public segment names include “inp” or “inp_hr”. These comparisons cannot establish the correctness of the resulting traces.

## Results

Each cell in the method columns is the median of the per-gap mean distance to the nearest point on the fixed peer patch. All distances are in micrometers. Lower is better. The last column counts gaps with a lower mean for collar than for the installed Villa converter. Each gap has equal weight.

| Source and correspondence | Gaps | Nodes | Villa | Harmonic | Biharmonic | Triharmonic | Collar | Wins |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **New source, strict** | **10** | **834** | **26.44** | 41.02 | 19.69 | 15.10 | **16.18** | **8/10** |
| New source, relaxed only | 6 | 378 | 31.13 | 18.23 | 16.84 | 16.06 | 16.38 | 6/6 |
| Earlier source, new strict peer | 3 | 234 | 28.46 | 53.69 | 20.90 | 20.87 | 20.78 | 3/3 |
| Earlier source, new relaxed peer | 7 | 364 | 37.01 | 47.94 | 31.27 | 24.32 | 24.32 | 6/7 |

In the main group, the median of the ten paired reductions was **13.87 µm**. The five PHerc0009B holes came from two source meshes. Four favored collar, with medians of 16.90 µm versus Villa's 38.66 µm. The five PHerc0814 holes came from three source meshes. Four favored collar, with medians of 14.82 µm versus Villa's 24.05 µm. These gaps share scans and processing history. Neither the 834 nodes nor the ten holes should be treated as independent replicates for population inference.

The two regressions in the main group were PHerc0009B segment 20250919125302 gap 14 (15.47 µm collar versus 13.64 µm Villa) and PHerc0814 segment 20250928235953 gap 37 (30.03 µm versus 24.05 µm). Reversing target triangulation did not change the direction of any of the 26 comparisons. PHerc1447 yielded only relaxed matches. In a post hoc sensitivity check, each of the five strict source meshes had a positive median paired gain (4.68 to 21.76 µm). Each mesh contributed just one to three gaps.

## Where the cases came from

[Plan before scoring](PLAN.md) · [Source URLs and checksums](sources.json) · [Eligibility by mesh](../results/extended/screen.csv) · [All comparisons](../results/extended/pairs.csv) · [Frozen regions](../results/extended/chosen.json) · [Gap scores](../results/extended/score.csv) · [1,810 node measurements](../results/extended/nodes.csv)

- The pinned catalog supplied all current 20-voxel grids for PHerc0814 volume 20250804134230, PHerc1447 volume 20250521151220 and PHerc0009B volume 20250521125136. Of 41 additional metadata records, one copy and six off-scale grids were excluded. The 34 new meshes passed file hash and uniqueness checks. We also reused 14 existing same-frame meshes for cross-comparison. No old-to-old pair contributed a result.
- The original geometry screen found 218 new source gaps. We retained 87 prior gaps for sensitivity after excluding the two already evaluated cases. All 305 self-controls passed. The sampling is conditional on the collar method passing its own geometry guard.
- Of 4,041 cross-mesh pairings, 3,997 missed the rim threshold. Eight had inconsistent local chart correspondence. Eight lacked complete reference coverage. Of the 28 retained pairs we chose one peer per source gap by rim evidence alone, leaving 26. No closest point hit the target box perimeter. The ten strict cases among **new** sources are the primary group. The other groups are sensitivity checks. A strict peer can be an earlier published mesh.
- We reused [the original tests](../OVERLAP.md) for rim distances, normal agreement and chart continuity, with the same 5-node padded source boxes, XYZ distances and pinned Windows converter. Both orientations of each reference quad were evaluated. Prediction coordinates were rounded to float32. The XYZ distance to a surface discounts tangential motion and differs from the within-mask normal errors reported in the earlier artificial-gap benchmark.

## Reproduction

Run the standard [environment and input preparation](../README.md) through native.py --fetch and survey.py --fetch, retaining the pinned Windows converter. From the repair directory run the following commands. The existing lock removes any need to fetch a catalog. collect.py will fetch missing geometry and verify the pinned SHA-256 values. No whole CT volumes or restricted server inputs are needed.

```text
python extended/collect.py
python extended/evaluate.py
python extended/verify_extended.py
```

The first command needs approximately 43 MB of additional public inputs. Runtime dependencies are NumPy, SciPy, tifffile and Pillow plus the existing Villa binary. Pillow reads four LZW-compressed float32 inputs. For a new method, add the extended directory to the Python path and use evaluate.inputs(record) on an entry in chosen.json. It returns a source crop with missing values set to NaN, the boolean gap mask, the peer reference rectangle, and the voxel size. Keep that rectangle out of fitting. Use overlap.distance_to_patch only after prediction.

Mesh data by Giorgio Angelotti et al., [Vesuvius Challenge – CT Scans of Herculaneum Papyri](https://scrollprize.org/data), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Results are derived geometric measurements. [Additional frame check](SECOND.md).
