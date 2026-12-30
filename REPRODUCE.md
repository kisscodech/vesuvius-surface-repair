# Reproducing the measurements

Use a fresh checkout, Python 3.11 and `python -m pip install -r requirements.txt`. Run from the repository root. The solver uses CPU sparse factorizations and small 3D CT neighborhoods. No learned parameters, cloud accounts or model weights are required. We ran on Windows x64. The pinned binary comparison is Windows-specific. The repair code and demo do not launch the binary.

## Quick checks

```text
python -m pytest -q
python demo.py --fetch
python extended/verify_extended.py
python compare_ct.py
```

The first command checks numerical, shape, export, rollback, partial CT and synthetic curvature cases. A native executable test skips if the pinned converter is unavailable. The second downloads only the PHerc0009B example. The last two check the published tables without downloading scans. The example folder must be new on every run.

## Match public surfaces

For the official comparator, download the [29 December 2026 Windows build of Villa](https://github.com/ScrollPrize/villa/releases/tag/vc3d-archive-latest-501806473), revision 583a11a. Leave companion libraries in place. Set the environment variable `VILLA_TIFXYZ2OBJ` to the absolute path of `vc_tifxyz2obj.exe`. The required executable SHA-256 is `520f64fe7d363de6e428ee25272e357941937f59787b0f3d5fa37d66126c8fd3`. See [the wrapper](villa_cli.py). Keep assessments tied to this revision. A later converter may behave differently.

```text
python native.py --fetch
python survey.py --fetch
python extended/collect.py
python extended/evaluate.py
python extended/verify_extended.py
python ct_test.py --fetch
python compare_ct.py
python plates.py --fetch
python integration.py
```

The original 32-mesh survey and six native meshes provide the earlier comparison set. The extension adds 34 qualifying surfaces. [Selection](extended/PLAN.md) uses only the visible rim to identify a local peer. It rejects ambiguous and discontinuous patches. The [complete search](results/extended/pairs.csv) includes self-controls. The strongest test uses new source gaps with strict matches. Keep the relaxed and prior-source groups separate.

The CT runner starts from geometry-only positions, samples 21³ voxel neighborhoods at edge midpoints, and runs [the fixed CT rule](GUIDANCE.md). It needs fewer than 850 MiB of local CT tiles for the matched cases. Additional illustration margins are fetched separately. The repair itself never sees the peer surface. All scored measurements include proposals that were withheld. Missing CT is marked separately for one relaxed case. The independent unit for descriptive summaries is a gap. There is no confidence interval based on treating individual nodes as independent samples.

The figure script uses four illustrative cases selected after scoring. The upper panels sample CT at −3, 0 and +3 voxels along the local normal of the interpolated surface, with identical contrast settings within a comparison. The lower panels intersect mesh triangles with one XY section around the center of the geometry-only prediction. Distance is measured in 3D on all missing nodes. A single section cannot certify a repair. The output check uses the native command with inpainting off, verifies the float32 coordinates and accounts separately for previously unexported original vertices that become connected.

## Other data and controls

Follow [PHerc0500P2](revisions/README.md) for the 46-mesh study at different grid spacings. See [the additional frames](extended/SECOND.md) for a separate check including a negative result from one automatic trace. These use geometry alone.

For the original masked studies, prepare the six native meshes and the original survey as above. The two geometry-only ATLAS shards total about 939 MB. The native CLI comparison resumes completed rows by key. For a fresh native measurement, run in a separate clean copy with the two bundled `results/cli-*.csv` files moved aside.

```text
python atlas.py --fetch
python benchmark.py dev
python benchmark.py test
python native.py
python cli_check.py --workers 4
python shapes.py
python scorecard.py
python -m audit.replay
python overlap.py
```

[Masked protocol](PROTOCOL.md) · [Natural-shape transfer](SHAPES.md) · [Two original peer comparisons](OVERLAP.md). In the old tables `cli` indicates the real executable. The column prefix `villa` refers to a different optimizer on a related objective. Do not substitute it for the measured converter. The first study measured displacement along a known mesh normal. The later peer study measures shortest distance to a second surface, so the two absolute magnitudes cannot be pooled.

To replay earlier CT screening work, after downloading the native and survey geometry run `python sections.py --fetch`, `python inspection.py`, `python triage.py --fetch`, `python transfer.py --fetch`, `python paired_ct.py --fetch` and `python -m audit.recheck --fetch` in sequence. These produce local comparison data. The [new check](audit/FULLSPAN.md) covers every proposed point. The exploratory original slab-only screen is preserved for comparison. All input and generated scan materials remain subject to [their respective terms](DATA.md).
