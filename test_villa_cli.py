"""Regression controls for the official inpaint comparator."""
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pytest

from villa_cli import EXE, HERE, _decode, native_fill


def plane():
    y, x = np.mgrid[:19, :25]
    # Orthogonal equal-length axes on a rectangular patch with two asymmetrical
    # holes. This catches swapped axes and OBJ v-coordinate reversal.
    ref = np.stack((4096. + 3*x + 4*y, 2048. + 4*x - 3*y, 6000. + 0*x), axis=2)
    hole = ((x > 4) & (x < 8) & (y > 5) & (y < 11)) | ((x > 15) & (x < 19) & (y > 5) & (y < 9))
    hidden = ref.copy()
    hidden[hole] = np.nan
    return ref, hidden, hole


@pytest.mark.skipif(os.name != "nt" or not EXE.exists(), reason="Optional pinned Windows CLI")
def test_native_plane():
    ref, hidden, hole = plane()
    filled, stats = native_fill(hidden, hole)
    np.testing.assert_array_equal(filled[~hole], ref[~hole])
    np.testing.assert_allclose(filled, ref, rtol=0., atol=.003)
    assert np.isnan(hidden[hole]).all()
    assert stats["filled"] == 24 and stats["known_f32_max"] == 0.


def test_invalid_inputs():
    ref, hidden, hole = plane()
    for grid, mask in [(ref, hole), (hidden, np.zeros_like(hole)),
                       (hidden, hole.astype(np.int32)), (hidden, ~hole)]:
        with pytest.raises(ValueError):
            native_fill(grid, mask)


def test_bad_uv():
    # Four vertices, but the last two map to the same grid coordinate.
    with TemporaryDirectory(prefix="bad-uv-", dir=HERE) as directory:
        obj = Path(directory) / "duplicate.obj"
        obj.write_text("".join(f"v 1 2 3\nvt {u} {v}\n"
                               for u, v in [(1, 1), (0, 0), (1, 0), (1, 0)]), encoding="ascii")
        with pytest.raises(ValueError, match="Duplicate"):
            _decode(obj, (2, 2))
