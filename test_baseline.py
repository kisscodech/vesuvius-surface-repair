"""Offline checks of the pinned inpainting objective. No ATLAS rows are read."""
import numpy as np
import pytest

from baseline import _Objective, vc_objective_fill


def sheet(r=3):
    k = r+5
    y, x = np.mgrid[-k:k+1, -k:k+1]
    grid = np.stack((x, y, np.zeros_like(x)), axis=-1).astype(float)
    return grid, x*x + y*y <= r*r


def masked(grid, hole):
    work = grid.copy()
    work[hole] = np.nan
    return work


def reference(points, unit):
    """Literal scalar loss in physical units, independent of the edge matrices."""
    total = 0.
    for lines in [points, points.swapaxes(0, 1)]:
        for row in lines:
            for a, b in zip(row, row[1:]):
                d = np.linalg.norm(b - a)
                residual = (-1. if d == 0 else unit/d-1. if d < unit else d/unit-1.)
                total += residual**2
            for a, b, c in zip(row, row[1:], row[2:]):
                x, y = b - a, c - b
                if min(x @ x, y @ y) > 1.e-24:
                    total += (1. - (x @ y)/(np.linalg.norm(x)*np.linalg.norm(y)))**2
    return .5 * total


def test_reference_loss_and_analytic_gradient():
    # Irregular component, rectangular region and both compressed and stretched edges.
    rng = np.random.default_rng(1043)
    grid, _ = sheet()
    grid = 7.3 * grid[:9, :10] + rng.normal(size=(9, 10, 3)) + 8132.
    hole = np.zeros((9, 10), bool)
    hole[2:6, 2:5] = True
    hole[5:7, 5:8] = True
    obj = _Objective(masked(grid, hole), hole)
    z = ((grid[hole] - obj.origin) / obj.unit).ravel()
    value, grad = obj(z)
    assert value == pytest.approx(reference(grid, obj.unit), rel=1.e-12)
    eps = 1.e-6
    central = np.array([(obj(z + d)[0] - obj(z - d)[0]) / (2*eps)
                        for d in eps*np.eye(z.size)])
    np.testing.assert_allclose(grad, central, rtol=2.e-6, atol=2.e-8)


@pytest.mark.parametrize("r", [3, 6, 10])
def test_plane_and_no_leakage(r):
    grid, hole = sheet(r)
    grid = grid*13.25 + [15178., 3127., 500.]
    work = masked(grid, hole)
    out, stats = vc_objective_fill(work, hole)
    assert stats["converged"] is True and isinstance(stats["iterations"], int)
    assert stats["unit"] == 13.25
    np.testing.assert_allclose(out, grid, atol=1.e-10, rtol=0)
    np.testing.assert_array_equal(out[~hole], grid[~hole])
    np.testing.assert_array_equal(work, masked(grid, hole))
    work[hole] = 987654.
    np.testing.assert_array_equal(vc_objective_fill(work, hole)[0], out)


def test_upper_median_and_roi():
    grid, hole = sheet()
    grid[..., 0] *= 3.
    # In the 11 by 11 ROI exactly half the known edges have length 1,
    # the others length 3. Outside the ROI make all edges much shorter.
    exterior = np.ones_like(hole)
    exterior[3:-3, 3:-3] = False
    grid[exterior] *= .01
    _, stats = vc_objective_fill(masked(grid, hole), hole)
    assert stats["unit"] == 3.


def test_singular_residuals_and_default_unit():
    grid, hole = sheet()
    grid[:] = 17.
    out, stats = vc_objective_fill(masked(grid, hole), hole)
    assert stats["unit"] == 1.
    assert stats["final_cost"] == .5 * (2 * 11 * 10)
    assert stats["gradient_inf"] == 0.
    np.testing.assert_array_equal(grid, out)


def test_harmonic_seed_and_refinement():
    grid, hole = sheet()
    x, y = grid[..., 0], grid[..., 1]
    grid[..., 2] = .04*x*x + .03*y*y + .01*x*y
    work = masked(grid, hole)
    obj = _Objective(work, hole)
    seed = work.copy()
    seed[hole] = obj.origin + obj.unit * obj.seed().reshape(-1, 3)
    i, j = np.nonzero(hole)
    expected = (seed[i-1,j] + seed[i+1,j] + seed[i,j-1] + seed[i,j+1])/4
    np.testing.assert_allclose(seed[hole], expected, atol=1.e-12)
    out, stats = vc_objective_fill(work, hole)
    assert stats["converged"] and 0 < stats["iterations"] <= 2000
    assert stats["final_cost"] < stats["harmonic_cost"]
    assert stats["final_cost"] == pytest.approx(reference(out[3:-3, 3:-3], stats["unit"]), abs=1.e-12)
    np.testing.assert_array_equal(out[~hole], grid[~hole])


def test_invalid_inputs():
    grid, hole = sheet()
    for bad in [hole.astype(int), hole[:-1], np.zeros_like(hole), ~hole]:
        with pytest.raises(ValueError):
            vc_objective_fill(grid, bad)
    hole[2, 2] = True
    with pytest.raises(ValueError):
        vc_objective_fill(masked(grid, hole), hole)
    hole[2, 2] = False
    grid[1, 2, 0] = np.nan
    with pytest.raises(ValueError):
        vc_objective_fill(masked(grid, hole), hole)
