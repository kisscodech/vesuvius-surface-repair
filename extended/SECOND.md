# Additional frame check, 31 December 2026

[Plan](SECOND-PLAN.md) · [66 pinned metadata records, URLs and checksums](second-inputs.json) · [Source and exclusion counts](../results/extended/second/screen.csv) · [Full matching log](../results/extended/second/pairs.csv) · [Selected pairs](../results/extended/second/chosen.json)

A further metadata check identified 66 distinct 20-voxel meshes outside the first sample on three other scan frames. We took all 53 qualifying PHerc0172 meshes from volume 20241024131839, all eight PHerc0343P meshes from 20250521134555 and the five remaining PHerc0814 meshes from 20260309142202. The 415,137,156 bytes of public inputs have no repeated segment IDs from the first comparison. PHerc0814 is a different-resolution scan of the same inventory, so the physical papyrus may overlap. Use this check separately.

We used the [same source geometry filter, target matches and outcome](README.md). Known rim vertices determine peer selection before evaluation. The converter uses Villa's original inpainting flag. No outcome decides the scan, source or chosen target.

The original geometry check retained 58 candidate holes, all on PHerc0172. Another 103 components touched the edge or lacked the rim, 248 were close to other holes, nine exceeded size limits and 47 failed shape checks. The surviving gaps on segments 20251115002740 through 20251115002742 are in pieces of a common automatic tracing named auto_grown_20251115002740308. Treat comparisons within that family as a **sensitivity check only**. The corresponding surfaces may represent resampling of the same computed mesh.

An early run stopped at a failed self-control. The revised script logs all such warnings while keeping the rim criteria, peer selection, measured distances and eligibility unchanged. Every self-comparison is included in the pair table. A coincident vertex can have an inconsistent normal on a highly curved or distorted triangle.

## What happened

Of 3,016 cross-pairings, 3,011 failed the rim rule and one had inconsistent target coordinates. Four strict matches remained. Of 58 self-controls, 57 passed. Segment 20251115002741 gap 124 placed all 14 rim vertices on its own traced surface, yet only ten also passed the stricter normal agreement test. That warning involved none of the four matched gaps.

Across 32 missing positions in those four gaps, each method was closer in two gaps. The median of the gap means was **7.72 µm for collar and 5.90 µm for Villa**. Harmonic, biharmonic and triharmonic medians were 16.36, 7.94 and 7.89 µm. The median paired difference favored Villa by 0.14 µm. Flipping the target triangulation preserved each comparison.

| Source and gap | Peer segment | Mean collar distance, µm | Mean Villa distance, µm |
|---|---|---:|---:|
| 20251115002740 #33 | 20251115002741 | 1.41 | 1.63 |
| 20251115002741 #112 | 20251115002740 | 11.97 | 30.04 |
| 20251115002742 #12 | 20251115002743 | 8.51 | 5.36 |
| 20251115002742 #32 | 20251115002741 | 6.93 | 6.43 |

[All method scores](../results/extended/second/score.csv) · [32 per-node distances](../results/extended/second/nodes.csv)

## Reproduction

Run the first [survey](README.md), then execute the following commands from the repair directory. Once all files are available locally, omit the fetch flag to repeat this comparison without any downloads.

```text
python extended/second.py --fetch
python extended/verify_extended.py
```

Credit Giorgio Angelotti et al., [Vesuvius Challenge – CT Scans of Herculaneum Papyri](https://scrollprize.org/data), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). These are measurements derived from public transformed geometry.
