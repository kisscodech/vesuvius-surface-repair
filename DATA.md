# Data and attribution

The [MIT license](LICENSE) covers original software and its documentation. Third-party data and derived scan figures are separate. No CT volume, tifxyz input, annotation archive, executable or private credential is distributed here.

## Vesuvius Challenge CT and meshes

Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri*. Vesuvius Challenge. [Data, credits and applicable terms](https://scrollprize.org/data) · [Public catalog](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/metadata.min.json).

The four cropped comparisons in figures/ were derived from PHerc0009B volume 20250521125136 and PHerc0814 volume 20250804134230. They carry the source [CC BY-NC 4.0 terms](https://creativecommons.org/licenses/by-nc/4.0/). Changes include resampling across a surface, averaging three depth samples, grayscale contrast adjustment, geometry overlays, labels and panel layout. Purple marks missing background tiles. Credit the original dataset and indicate modifications when reusing images. Use source-specific terms for the corresponding data and derived materials, including numerical tables to the extent those rights apply.

- [Pinned primary inputs](extended/sources.json) and [additional frames](extended/second-inputs.json)
- [The original 32-mesh survey](survey-inputs.json) and [six original-spacing meshes](native.py)
- [PHerc0500P2 sources](revisions/cross-inputs.json) and [local CT tile hashes](results/ct-guidance)
- [Qualification and exclusion records](results/extended/screen.csv)

The comparisons concern geometry. Some public segments share processing histories. None of these results is a new reading or a claim of correct winding. See the [Vesuvius FAQ](https://scrollprize.org/faq) before making any disclosure about hidden text.

## Other materials

The fine-grid masked benchmark uses [Qualzz20 / ATLAS-15k](https://huggingface.co/datasets/Qualzz20/ATLAS-15k/tree/fabd0c5496d5584a5f4c5783ee60d471198e182f), listed under MIT by its publisher. The scan data have separate terms. The benchmark selects only geometry flagged as allowed by that release. Other CT examples and meshes here should not be treated as a training set for a prize with held-out regions.

The comparator is [Vesuvius Challenge / Villa](https://github.com/ScrollPrize/villa) (MIT, copyright 2024 Vesuvius Challenge). Use [the converter source](https://github.com/ScrollPrize/villa/blob/583a11aa0c5ccdb2b9bc2a772b2a6bb52c100519/volume-cartographer/apps/src/vc_tifxyz2obj.cpp) to inspect the native path. The optional SciPy solver independently implements a related [geometric objective](https://github.com/ScrollPrize/villa/blob/521da2e0150349d3cbff46c549b5cec9ed479a37/volume-cartographer/core/src/InpaintSurface.cpp). It is not the official comparator.
