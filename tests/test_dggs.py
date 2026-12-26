"""
This Python 3.11 code tests the ``dggs_rhealpix`` module.
Beware, while these tests cover most functions and scenarios, they don't cover them all.
Keep adding tests!

- Alexander Raichev (AR), 2013-01-26: Initial version based on previous tests.

"""

# *****************************************************************************
#       Copyright (C) 2011 Alexander Raichev <tortoise.said@gmail.com>
#
#  Distributed under the terms of the GNU Lesser General Public License (LGPL)
#                  http://www.gnu.org/licenses/
# *****************************************************************************

import itertools
import unittest
import warnings
from random import Random, randint
from typing import ClassVar

import numpy as np
from numpy import array, pi

# import rhealpixdggs.dggs as dggs
import rhealpixdggs.dggs as dggs_module
from rhealpixdggs.cell import CELLS0, _geod
from rhealpixdggs.dggs import (
    _OGC_RHEALPIX_URI,
    WGS84_003,
    WGS84_003_OGC,
    WGS84_003_OGC_RADIANS,
    WGS84_003_RADIANS,
    RHEALPixDGGS,
)
from rhealpixdggs.ellipsoids import (
    WGS84_A,
    WGS84_B,
    WGS84_ELLIPSOID,
    WGS84_ELLIPSOID_RADIANS,
    WGS84_F,
    WGS84_R_A,
    Ellipsoid,
)

# Level 0 cell names
N = CELLS0[0]
O = CELLS0[1]
P = CELLS0[2]
Q = CELLS0[3]
R = CELLS0[4]
S = CELLS0[5]

# Some DGGSs used below.
WGS84_123 = RHEALPixDGGS(
    ellipsoid=WGS84_ELLIPSOID, north_square=1, south_square=2, N_side=3
)
WGS84_123_RADIANS = RHEALPixDGGS(
    ellipsoid=WGS84_ELLIPSOID_RADIANS, north_square=1, south_square=2, N_side=3
)
WGS84_122 = RHEALPixDGGS(
    ellipsoid=WGS84_ELLIPSOID, north_square=1, south_square=2, N_side=2
)


class SCENZGridRHEALPixDGGSTestCase(unittest.TestCase):
    # Test RHEALPixDGGS methods.
    def test_RHEALPixDGGS_init(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            # Atomic neighbors of integers 0,..., 8 should be consistent.
            # For example, the down neighbor of the up neighbor of k
            # should be k.
            an = rdggs.atomic_neighbors
            n = rdggs.N_side**2
            for k in range(n):
                self.assertEqual(an[an[k]["up"]]["down"], k)
                self.assertEqual(an[an[k]["right"]]["left"], k)

    def test_grid(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            # Should output the correct number of cells.
            resolution = 3
            cells = list(rdggs.grid(resolution))
            n = rdggs.N_side**2
            self.assertEqual(len(cells), 6 * n**resolution)

            # Pick a random cell of index k in cells and check that cells[k+1]
            # is the successor cell.
            k = randint(0, 6 * n**resolution - 2)
            a = cells[k]
            b = cells[k + 1]
            c = a.successor()
            self.assertEqual(str(b), str(c))

    def test_area_error_budget(self):
        import sys

        rdggs = WGS84_003
        budget = rdggs.area_error_budget()
        # One entry per resolution, none missing, none extra.
        self.assertEqual(sorted(budget.keys()), list(range(rdggs.max_resolution + 1)))
        rel_tol = 10 * sys.float_info.epsilon
        previous_area = None
        for r in range(rdggs.max_resolution + 1):
            entry = budget[r]
            # The budgeted area is exactly the ellipsoidal cell area at
            # that resolution.
            self.assertEqual(entry["cell_area_m2"], rdggs.cell_area(r, plane=False))
            # Documented invariants: the relative tolerance is 10 machine
            # epsilons at every resolution, and the absolute tolerance is
            # the area scaled by it.
            self.assertEqual(entry["rel_tolerance"], rel_tol)
            self.assertEqual(entry["abs_tolerance"], entry["cell_area_m2"] * rel_tol)
            # Areas strictly decrease with resolution.
            if previous_area is not None:
                self.assertLess(entry["cell_area_m2"], previous_area)
            previous_area = entry["cell_area_m2"]

    def test_interval(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            # Should produce the correct number of cells
            # and each cell should have level order index one greater
            # than the previous.
            count = 0
            A = rdggs.cell((N, 1))
            B = rdggs.cell((S, 2, 8))
            start_index = rdggs.cell((N, 2, 0)).index(order="level")
            end_index = rdggs.cell((S, 2, 8)).index(order="level")
            correct_count = end_index - start_index + 1
            count = 0
            old_index = start_index - 1
            for X in rdggs.interval(A, B):
                new_index = X.index(order="level")
                self.assertEqual(new_index, old_index + 1)
                old_index = new_index
                count += 1
            self.assertEqual(count, correct_count)

            # Should produce the correct number of cells
            # and each cell should have level order index one greater
            # than the previous.
            count = 0
            A = rdggs.cell((N, 2, 0))
            B = rdggs.cell((S, 2))
            start_index = rdggs.cell((N, 2, 0)).index(order="level")
            end_index = rdggs.cell((S, 2, 8)).index(order="level")
            correct_count = end_index - start_index + 1
            count = 0
            old_index = start_index - 1
            for X in rdggs.interval(A, B):
                new_index = X.index(order="level")
                self.assertEqual(new_index, old_index + 1)
                old_index = new_index
                count += 1
            self.assertEqual(count, correct_count)

    def test_interval_N_side_ge_4(self):
        # Regression test for issue #71: interval() walks cells via
        # cell.successor() and terminates on `cell <= b`, and __le__ used
        # to compare a string rendering of the suid, which breaks for
        # N_side >= 4 (some digits, e.g. 10-15, are multi-character).
        # Confirm interval() still produces the correct, fully-ordered
        # sequence of cells in that case.
        rdggs = RHEALPixDGGS(N_side=4)
        A = rdggs.cell((N, 9))
        B = rdggs.cell((N, 12))
        start_index = A.index(order="level")
        end_index = B.index(order="level")
        correct_count = end_index - start_index + 1
        count = 0
        old_index = start_index - 1
        for X in rdggs.interval(A, B):
            new_index = X.index(order="level")
            self.assertEqual(new_index, old_index + 1)
            old_index = new_index
            count += 1
        self.assertEqual(count, correct_count)
        self.assertEqual(old_index, end_index)

    def test_cell_from_point(self):
        # The nucleus of a cell should yield the cell.
        for plane in [True, False]:
            rdggs = WGS84_123
            for x in rdggs.grid(1):
                c = x.nucleus(plane=plane)
                y = rdggs.cell_from_point(x.resolution, c, plane=plane)
                self.assertEqual(x.suid, y.suid)

        # Test an edge case.
        rdggs = WGS84_123
        R_A = rdggs.ellipsoid.R_A
        p = R_A * array((-0.1, -pi / 4))
        get = rdggs.cell_from_point(1, p)
        expect = rdggs.cell((P, 8))
        self.assertEqual(get, expect)

        # Test with the central meridian rotated: a point on the meridian
        # lon_0 lands where the same latitude on the prime meridian lands
        # in the standard grid. (Only longitude recentring exists; see
        # test_ellipsoid_rejects_nonzero_lat_0.)
        for lon_0, lat, radians in [(0.1, 0.7, True), (-50, 20, False)]:
            E = Ellipsoid(lon_0=lon_0, radians=radians)
            rdggs = RHEALPixDGGS(E)
            standard = RHEALPixDGGS(Ellipsoid(radians=radians))
            get = rdggs.cell_from_point(1, (lon_0, lat), plane=False)
            expect = standard.cell_from_point(1, (0, lat), plane=False)
            self.assertEqual(get.suid, expect.suid)
            # And the rotated grid's planar origin is (lon_0, 0).
            get = rdggs.cell_from_point(1, (lon_0, 0), plane=False)
            expect = rdggs.cell_from_point(1, (0, 0))
            self.assertEqual(get, expect)

        # Test extreme value (point outside the planar DGGS)
        p = (11500249, 56898969)
        E = Ellipsoid(lon_0=0, lat_0=0, radians=False)
        rdggs = RHEALPixDGGS(E)
        get = rdggs.cell_from_point(0, p, plane=True)
        self.assertIsNone(get)

        # Assert inequality of non-coincident points
        p1 = (0, 0)
        p2 = (p1[0] + 45, p1[1] + 360)
        E = Ellipsoid(lon_0=0, lat_0=0, radians=False)
        rdggs = RHEALPixDGGS(E)
        c1 = rdggs.cell_from_point(1, p1, plane=False)
        c2 = rdggs.cell_from_point(1, p2, plane=False)
        self.assertNotEqual(c1, c2)

        # Assert equality of coincident points
        # (Given a comparison point with >90 latitude, >180 longitude; i.e. assert that lat/lon wrap)
        p1 = (0, 0)
        p2 = (p1[0] + 360, p1[1] + 360)
        E = Ellipsoid(lon_0=0, lat_0=0, radians=False)
        rdggs = RHEALPixDGGS(E)
        c1 = rdggs.cell_from_point(1, p1, plane=False)
        c2 = rdggs.cell_from_point(1, p2, plane=False)
        self.assertEqual(c1, c2)

    def test_cells_in_box(self):
        # cells_in_box enumerates candidate cells with array arithmetic; it
        # must contain every cell cells_from_region returns for the same box,
        # in all three regions, across the wrap meridian of a rotated grid,
        # and for boxes touching the poles or longitude 180.
        from random import Random

        rotated = RHEALPixDGGS(
            Ellipsoid(lon_0=129, radians=False), north_square=0, south_square=0
        )
        rng = Random(20260908)
        for rdggs in (WGS84_003, rotated):
            for _ in range(60):
                lon1 = rng.uniform(-180, 170)
                lon2 = min(180, lon1 + rng.uniform(0.5, 60))
                lat1 = rng.uniform(-90, 85)
                lat2 = min(90, lat1 + rng.uniform(0.5, 40))
                res = rng.randint(1, 3)
                rows = rdggs.cells_from_region(
                    res, (lon1, lat2), (lon2, lat1), plane=False
                )
                want = {str(c) for row in rows for c in row}
                have = set(
                    rdggs.cells_in_box(res, (lon1, lat2), (lon2, lat1), plane=False)
                )
                self.assertTrue(
                    want <= have, (lon1, lat2, lon2, lat1, res, want - have)
                )
        # Whole-globe box: every cell.
        self.assertEqual(
            len(WGS84_003.cells_in_box(2, (-180, 90), (180, -90), plane=False)), 6 * 81
        )
        # Planar box inside one face, and one reaching outside the image.
        R = WGS84_003.ellipsoid.R_A
        inside = set(WGS84_003.cells_in_box(1, (0.1 * R, 0.5 * R), (0.6 * R, 0.1 * R)))
        rows = WGS84_003.cells_from_region(1, (0.1 * R, 0.5 * R), (0.6 * R, 0.1 * R))
        self.assertTrue({str(c) for row in rows for c in row} <= inside)
        # Reaching above the band, where cells_from_region finds no corner
        # cell: the cells of the in-image part are still enumerated, with
        # the one-cell margin reaching into face P but not into a polar
        # square.
        beyond = set(WGS84_003.cells_in_box(1, (0.1 * R, 3 * R), (0.6 * R, 0.1 * R)))
        self.assertTrue(inside <= beyond)
        self.assertEqual({index[0] for index in beyond}, {"P", "Q"})

    def test_cells_from_line(self):
        rdggs = WGS84_003

        # Both endpoints in the same cell.
        cells = rdggs.cells_from_line(1, (10, 10), (11, 11), plane=False)
        self.assertEqual([str(c) for c in cells], ["Q3"])

        # An endpoint outside the (planar) grid: no trace.
        R = rdggs.ellipsoid.R_A
        outside = (0.9 * pi * R, 0.6 * pi * R)
        inside = (0.1 * R, 0.1 * R)
        self.assertEqual(rdggs.cells_from_line(1, inside, outside, plane=True), [])

        # A planar segment crossing a void of the cross-shaped image:
        # cells on both sides of the gap, in order, and nothing invented
        # in between. From the N square rightward across the void into
        # the R face's top row.
        n_square_point = (-0.6 * pi * R, 1.5 * R)  # in N (the polar square)
        r_face_point = (0.75 * pi * R, 0.7 * R)  # in R (equatorial band)
        cells = rdggs.cells_from_line(0, n_square_point, r_face_point, plane=True)
        self.assertEqual([str(c) for c in cells], ["N", "R"])

        # Antimeridian: longitude-latitude segments are straight in
        # coordinate space and by default don't wrap, so a segment from
        # longitude 179 to -179 runs the long way around through
        # longitude 0.
        cells = rdggs.cells_from_line(0, (179, 10), (-179, 10), plane=False)
        self.assertEqual([str(c) for c in cells], ["R", "Q", "P", "O"])
        # With wrap_antimeridian=True it takes the short way, across the
        # antimeridian -- and traces exactly the same cells as splitting
        # the segment at the antimeridian (RFC 7946 style) and
        # concatenating the halves' traces.
        wrapped = rdggs.cells_from_line(
            0, (179, 10), (-179, 10), plane=False, wrap_antimeridian=True
        )
        self.assertEqual([str(c) for c in wrapped], ["R", "O"])
        halves = rdggs.cells_from_line(
            0, (179, 10), (180, 10), plane=False
        ) + rdggs.cells_from_line(0, (-180, 10), (-179, 10), plane=False)
        deduped = [c for i, c in enumerate(halves) if i == 0 or c != halves[i - 1]]
        self.assertEqual(wrapped, deduped)

        # Consecutive traced cells always touch (edge- or
        # corner-adjacent), across face and region boundaries; endpoints
        # match cell_from_point. Fixed deterministic segments spanning
        # equatorial, polar, and region-crossing geometry.
        segments = [
            (
                2,
                (-11.399091685979357, 64.59420811683768),
                (-57.31373531501049, 87.0761010527302),
            ),
            (
                3,
                (-11.399091685979357, 64.59420811683768),
                (-57.31373531501049, 87.0761010527302),
            ),
            (
                3,
                (165.50972831262268, 26.027432190353828),
                (-12.994806100831056, 60.11220272134576),
            ),
            (2, (-170, -80), (170, -60)),
            (2, (-45, 88), (135, 88)),
        ]
        for res, a, b in segments:
            cells = rdggs.cells_from_line(res, a, b, plane=False)
            self.assertEqual(cells[0], rdggs.cell_from_point(res, a, plane=False))
            self.assertEqual(cells[-1], rdggs.cell_from_point(res, b, plane=False))
            for c0, c1 in itertools.pairwise(cells):
                self.assertTrue(c0.touches(c1), msg=f"{c0} !~ {c1} on {a}->{b}")
                self.assertNotEqual(c0, c1)

        # Exactness regressions: these segments pass through a cell over
        # only a tiny fraction of a cell width (about 1/50 and 1/500 of a
        # cell, confirmed by ultra-dense point location), which
        # sampling-based tracing misses.
        cells = rdggs.cells_from_line(
            3,
            (-11.399091685979357, 64.59420811683768),
            (-57.31373531501049, 87.0761010527302),
            plane=False,
        )
        self.assertIn("N455", [str(c) for c in cells])
        cells = rdggs.cells_from_line(
            3,
            (165.50972831262268, 26.027432190353828),
            (-12.994806100831056, 60.11220272134576),
            plane=False,
        )
        self.assertIn("N241", [str(c) for c in cells])

        # Pinned traces from the scalar bisection implementation this
        # replaced (issue #121): the lockstep ITP solver must find the same
        # crossings to machine precision and hence the same cells.
        import hashlib

        R = rdggs.ellipsoid.R_A
        pinned = [
            (5, (10, 10), (60, 30), False, 195, "d5791b5939d5"),
            (6, (-170, -80), (170, -60), False, 1330, "4925d794e30f"),
            (
                6,
                (165.50972831262268, 26.027432190353828),
                (-12.994806100831056, 60.11220272134576),
                False,
                1572,
                "d2092a18595b",
            ),
            (6, (-45, 88), (135, 88), False, 65, "4de4729f9639"),
            (5, (166.8, -46.4), (178.0, -38.2), False, 59, "7b7180e067d3"),
            (
                4,
                (-11.399091685979357, 64.59420811683768),
                (-57.31373531501049, 87.0761010527302),
                False,
                37,
                "2b6f1e7cf944",
            ),
            (3, (0.9 * R, 0.6 * R), (-0.4 * R, -0.7 * R), True, 45, "b4d9ce28f687"),
        ]
        for res, a, b, plane, count, digest in pinned:
            cells = rdggs.cells_from_line(res, a, b, plane=plane)
            self.assertEqual(len(cells), count, (res, a, b))
            joined = ",".join(str(c) for c in cells).encode()
            self.assertEqual(hashlib.sha1(joined).hexdigest()[:12], digest, (res, a, b))

        # Projection calls are one per inter-crossing interval (the cell
        # lookup) plus a few dozen array calls: one per piece for the scan
        # and one per solver iteration for all crossings together. The
        # scalar bisection this replaced made about 50 per crossing (some
        # 68,000 for this segment).
        class CountingProjection:
            def __init__(self, inner):
                self.inner = inner
                self.calls = 0

            def __call__(self, *args, **kwargs):
                self.calls += 1
                return self.inner(*args, **kwargs)

        counter = CountingProjection(rdggs.rhealpix)
        rdggs.rhealpix = counter
        try:
            cells = rdggs.cells_from_line(6, (-170, -80), (170, -60), plane=False)
        finally:
            del rdggs.__dict__["rhealpix"]
        self.assertEqual(len(cells), 1330)
        self.assertLess(counter.calls, 2 * len(cells))

        # On a grid rotated about the polar axis (lon_0 != 0) the face
        # edges sit on lon_0 + k*90 and the equatorial/polar seam stays
        # at +/-41.9 degrees; segments crossing each must still trace a
        # chain of touching cells that starts and ends where
        # cell_from_point says.
        rotated = RHEALPixDGGS(Ellipsoid(lon_0=129, radians=False))
        for res, a, b in [
            (2, (172, -35), (172, -47)),  # across the southern seam near NZ
            (2, (120, 10), (140, 10)),  # across the face edge at lon_0
            (1, (-30, -30), (-160, 80)),  # face edge at -51, seam, N cap
        ]:
            cells = rotated.cells_from_line(res, a, b, plane=False)
            self.assertEqual(cells[0], rotated.cell_from_point(res, a, plane=False))
            self.assertEqual(cells[-1], rotated.cell_from_point(res, b, plane=False))
            for c0, c1 in itertools.pairwise(cells):
                self.assertTrue(c0.touches(c1), msg=f"{c0} !~ {c1} on {a}->{b}")
                self.assertNotEqual(c0, c1)

    def test_cell_boundaries(self):
        from numpy import allclose

        rdggs = WGS84_003

        # Agreement with each cell's own boundary() -- same count, order,
        # and coordinates -- across cell shapes, across a region
        # boundary, and across mixed resolutions.
        cell_sets = [
            list(rdggs.cell((P, 0)).subcells()),  # quads
            list(rdggs.cell((N, 4)).subcells()),  # cap + darts + skew quads
            [rdggs.cell((Q, i)) for i in (0, 1, 2)]
            + [rdggs.cell((N, i)) for i in (6, 7, 8)],  # region-crossing
            [rdggs.cell((P, 0))] + list(rdggs.cell((P, 0)).subcells()),
        ]
        for cells in cell_sets:
            for n in (2, 3, 7):
                boundaries = rdggs.cell_boundaries(cells, n=n, plane=False)
                for c in cells:
                    expected = c.boundary(n=n, plane=False)
                    self.assertEqual(len(boundaries[c]), len(expected))
                    for got, want in zip(boundaries[c], expected, strict=True):
                        self.assertTrue(
                            allclose(got, want, rtol=0, atol=1e-9),
                            msg=f"{c} n={n}: {got} != {want}",
                        )

        # The new guarantee: adjacent same-region cells' copies of their
        # shared edge points are identical values, not merely close.
        cells = list(rdggs.cell((P, 0)).subcells())
        n = 5
        boundaries = rdggs.cell_boundaries(cells, n=n, plane=False)
        a = set(map(tuple, boundaries[rdggs.cell((P, 0, 1))]))
        b = set(map(tuple, boundaries[rdggs.cell((P, 0, 2))]))
        self.assertGreaterEqual(len(a & b), n)

        # And the point of it all: strictly fewer projection calls than
        # computing each cell's boundary independently (interior edges
        # projected once, not twice).
        class CountingProjection:
            def __init__(self, inner):
                self.inner = inner
                self.count = 0
                self.calls = 0

            def __call__(self, *args, **kwargs):
                # Count projected points, whether passed singly or as arrays.
                self.count += np.size(args[0])
                self.calls += 1
                return self.inner(*args, **kwargs)

        for face, ratio in ((N, 0.6), (P, 0.15)):
            block = [rdggs.cell((face, i, j)) for i in range(9) for j in range(9)]
            counter = CountingProjection(rdggs.rhealpix)
            rdggs.rhealpix = counter
            try:
                for c in block:
                    c.boundary(n=4, plane=False)
                per_cell_calls = counter.count
                counter.count = 0
                counter.calls = 0
                boundaries = rdggs.cell_boundaries(block, n=4, plane=False)
                batched_calls = counter.count
                batched_invocations = counter.calls
            finally:
                del rdggs.__dict__["rhealpix"]
            self.assertLess(batched_calls, ratio * per_cell_calls, face)
            # One resolution and one region: a single array call. Gathering
            # the planar boundaries projects nothing, since nw_vertex picks a
            # dart's polewards vertex in the plane (issue #122).
            self.assertEqual(batched_invocations, 1, face)

        # In the equatorial region the batch exploits the projection's
        # separability: every point in one lattice column gets one
        # identical longitude and every point in one row one identical
        # latitude, for the whole block, not just where cells touch.
        R = rdggs.ellipsoid.R_A
        pitch = block[0].width(plane=True) / 3
        by_col = {}
        by_row = {}
        for c in block:
            for got, p in zip(boundaries[c], c.boundary(n=4, plane=True), strict=True):
                col = round((p[0] + pi * R) / pitch)
                row = round((p[1] + 3 * pi * R / 4) / pitch)
                by_col.setdefault(col, set()).add(got[0])
                by_row.setdefault(row, set()).add(got[1])
        self.assertEqual(len(by_col), 28)
        self.assertEqual(len(by_row), 28)
        self.assertTrue(all(len(v) == 1 for v in by_col.values()))
        self.assertTrue(all(len(v) == 1 for v in by_row.values()))

        # Planar mode is a plain convenience passthrough.
        cells = list(rdggs.cell((P, 0)).subcells())
        boundaries = rdggs.cell_boundaries(cells, n=3, plane=True)
        for c in cells:
            self.assertEqual(boundaries[c], c.boundary(n=3, plane=True))

    def test_index_arrays_match_cell_methods(self):
        # The parsing and geometry layer behind boundary_array and nuclei
        # reproduces Cell.ul_vertex, width, region, the north-west corner
        # choice and nucleus exactly, for every shape, several resolutions
        # and every DGGS configuration that changes the rules.
        from random import Random

        from numpy.testing import assert_array_equal

        from rhealpixdggs.rhp_wrappers import rhp_is_valid

        rng = Random(20260811)
        code = {"equatorial": 0, "north_polar": 1, "south_polar": -1}
        for rdggs in (WGS84_003, WGS84_003_RADIANS, WGS84_123, WGS84_122):
            cells = [c for res in range(3) for c in rdggs.grid(res)]
            for _ in range(300):
                face = rng.choice(["N", "S", "N", "S", "P", "Q"])
                depth = rng.randint(3, 9)
                digits = [rng.randrange(rdggs.N_side**2) for _ in range(depth)]
                cells.append(rdggs.cell([face] + digits))
            indices = [str(c) for c in cells]
            valid, face, digits, resolution = rdggs._parse_indices(indices)
            self.assertTrue(valid.all())
            assert_array_equal(face, [CELLS0.index(i[0]) for i in indices])
            assert_array_equal(resolution, [len(i) - 1 for i in indices])
            x, y, width, region = rdggs._index_geometry(face, digits, resolution)
            ul = np.array([c.ul_vertex(plane=True) for c in cells])
            assert_array_equal(x, ul[:, 0])
            assert_array_equal(y, ul[:, 1])
            assert_array_equal(width, [c.width() for c in cells])
            assert_array_equal(region, [code[c.region()] for c in cells])
            shift = rdggs._nw_corner(face, digits, resolution, x, y, width)
            want = [
                c.vertices(plane=True).index(c.nw_vertex(plane=True)) for c in cells
            ]
            assert_array_equal(shift, want)
            nuclei = rdggs.nuclei(indices, plane=False)
            want_nuclei = np.array([c.nucleus(plane=False) for c in cells])
            self.assertTrue(np.allclose(nuclei, want_nuclei, rtol=0, atol=1e-12))
            assert_array_equal(
                rdggs.nuclei(indices, plane=True),
                np.array([c.nucleus(plane=True) for c in cells]),
            )
        # Validity follows rhp_is_valid; invalid indices give NaN nuclei.
        odd = [
            "N",
            "S8",
            "P44",
            "X1",
            "",
            "N9",
            "Na",
            "P4 ",
            "P-1",
            "n4",
            "N45x",
            "Q" + "0" * 12,
        ]
        valid = WGS84_003._parse_indices(odd)[0]
        self.assertEqual(list(valid), [rhp_is_valid(i, WGS84_003) for i in odd])
        nuclei = WGS84_003.nuclei(odd)
        self.assertTrue(np.isnan(nuclei[~valid]).all())
        self.assertFalse(np.isnan(nuclei[valid]).any())

    def test_authalic_nuclei_and_positions(self):
        from rhealpixdggs.utils import _auth_lat_array

        for rdggs in (WGS84_003, WGS84_003_OGC, WGS84_003_RADIANS, WGS84_122):
            with self.subTest(rdggs=str(rdggs).splitlines()[0]):
                indices = [str(c) for res in range(3) for c in rdggs.grid(res)]
                nuclei = rdggs.nuclei(indices)
                authalic = rdggs.nuclei(indices, authalic=True)
                # Same longitude; the latitude is the nucleus latitude's
                # authalic latitude.
                np.testing.assert_array_equal(authalic[:, 0], nuclei[:, 0])
                radians = rdggs.ellipsoid.radians
                beta = _auth_lat_array(nuclei[:, 1], rdggs.ellipsoid.e, radians=radians)
                self.assertTrue(np.allclose(authalic[:, 1], beta, rtol=0, atol=1e-10))
                # Positions give the same floats as index strings.
                level, row, col = rdggs.level_row_col_from_indices(indices)
                for kw in ({}, {"authalic": True}, {"plane": True}):
                    np.testing.assert_array_equal(
                        rdggs.nuclei_from_level_row_col(level, row, col, **kw),
                        rdggs.nuclei(indices, **kw),
                    )
        # Grids without index strings have positions, and so nuclei.
        rdggs = RHEALPixDGGS(N_side=5)
        cells = list(rdggs.grid(1))
        positions = np.array([c.level_row_col for c in cells])
        nuclei = rdggs.nuclei_from_level_row_col(*positions.T)
        want = np.array([c.nucleus(plane=False) for c in cells])
        self.assertTrue(np.allclose(nuclei, want, rtol=0, atol=1e-12))
        self.assertEqual(
            WGS84_003.nuclei_from_level_row_col(1, [4, 3], 4).shape, (2, 2)
        )
        with self.assertRaises(ValueError):
            WGS84_003.nuclei_from_level_row_col(0, 0, 1)
        with self.assertRaises(ValueError):
            WGS84_003.nuclei(["N"], plane=True, authalic=True)

    def test_rings_match_cell_ring(self):
        # rings() reads the ring number off the index digits for all cells
        # at once, agreeing with Cell.ring. Invalid indices give -1, and
        # mixed resolutions are rejected because ring numbers only compare
        # within one resolution.
        from numpy.testing import assert_array_equal

        for rdggs in (WGS84_003, WGS84_003_RADIANS, WGS84_123, WGS84_122):
            for resolution in range(3):
                cells = list(rdggs.grid(resolution))
                got = rdggs.rings([str(c) for c in cells])
                self.assertEqual(got.dtype.kind, "i")
                assert_array_equal(got, [c.ring() for c in cells])
        assert_array_equal(WGS84_003.rings(["N4", "bad", "P4"]), [0, -1, 3])
        with self.assertRaises(ValueError):
            WGS84_003.rings(["N4", "P"])

    def test_ring_table_matches_nuclei(self):
        # ring_table describes each isolatitude ring from the closed forms
        # alone, and cells_on_ring lists a ring's cells in longitude order.
        # Together they must reproduce the nuclei: one latitude per ring,
        # uniformly spaced longitudes from first_longitude, every cell of
        # the grid on exactly one ring.
        from numpy.testing import assert_allclose, assert_array_equal

        from rhealpixdggs.ellipsoids import WGS84_ASPHERE
        from rhealpixdggs.utils import auth_lat

        grids = [
            (WGS84_003, 0),
            (WGS84_003, 1),
            (WGS84_003, 2),
            (WGS84_003_RADIANS, 2),
            (WGS84_123, 2),
            (WGS84_122, 3),
            (RHEALPixDGGS(ellipsoid=WGS84_ASPHERE, N_side=3), 2),
        ]
        for rdggs, resolution in grids:
            angle = 1.0 if rdggs.ellipsoid.radians else 180 / pi
            n = rdggs.N_side**resolution
            q = -(-n // 2)
            table = rdggs.ring_table(resolution)
            self.assertEqual(len(table.population), n + 2 * q)
            self.assertEqual(table.population.sum(), 6 * n**2)
            self.assertTrue((np.diff(table.latitude) < 0).all())
            seen = []
            for i in range(n + 2 * q):
                ids = rdggs.cells_on_ring(resolution, i)
                self.assertEqual(len(ids), table.population[i])
                assert_array_equal(rdggs.rings(ids), i)
                lon, lat = rdggs.nuclei(ids).T
                assert_allclose(lat, table.latitude[i], rtol=0, atol=1e-9 * angle)
                if table.population[i] == 1:
                    self.assertTrue(np.isnan(table.first_longitude[i]))
                    self.assertTrue(np.isnan(table.longitude_spacing[i]))
                else:
                    want = (
                        table.first_longitude[i]
                        + np.arange(table.population[i]) * table.longitude_spacing[i]
                    )
                    assert_allclose(lon, want, rtol=0, atol=1e-9 * angle)
                seen.extend(ids)
            self.assertEqual(
                sorted(seen), sorted(str(c) for c in rdggs.grid(resolution))
            )
            if rdggs.ellipsoid.e == 0:
                assert_array_equal(table.authalic_latitude, table.latitude)
            else:
                authalic = [
                    auth_lat(phi, rdggs.ellipsoid.e, radians=rdggs.ellipsoid.radians)
                    for phi in table.latitude
                ]
                assert_allclose(
                    table.authalic_latitude, authalic, rtol=0, atol=1e-9 * angle
                )
        with self.assertRaises(ValueError):
            WGS84_003.cells_on_ring(1, 7)
        with self.assertRaises(ValueError):
            WGS84_003.cells_on_ring(1, -1)
        with self.assertRaises(ValueError):
            WGS84_003.ring_table(-1)

    def test_shapes_match_ellipsoidal_shape(self):
        # shapes() names each cell's ellipsoidal shape for many indices at
        # once, '' for an invalid index.
        from numpy.testing import assert_array_equal

        for rdggs in (WGS84_003, WGS84_122):
            cells = [c for res in range(3) for c in rdggs.grid(res)]
            assert_array_equal(
                rdggs.shapes([str(c) for c in cells]),
                [c.ellipsoidal_shape for c in cells],
            )
        got = WGS84_003.shapes(["P0", "N", "N0", "N1", "bad", ""])
        self.assertEqual(got.tolist(), ["quad", "cap", "dart", "skew_quad", "", ""])
        self.assertEqual(WGS84_003.shapes([]).shape, (0,))

    def test_centroids_match_cell_centroid(self):
        # centroids() evaluates Cell.centroid's quadrature rules for all
        # cells of each shape at once; only the summation differs (array
        # sums instead of fsum), so agreement is to rounding.
        from numpy.testing import assert_allclose, assert_array_equal

        for rdggs in (WGS84_003, WGS84_003_RADIANS, WGS84_123, WGS84_122):
            angle = 1.0 if rdggs.ellipsoid.radians else 180 / pi
            cells = [c for res in range(3) for c in rdggs.grid(res)]
            cells += list(rdggs.cell((N, 0, 3)).subcells())
            cells += list(rdggs.cell((S, 3, 1)).subcells())
            indices = [str(c) for c in cells]
            got = rdggs.centroids(indices, plane=False)
            want = np.array([c.centroid(plane=False) for c in cells])
            assert_allclose(got, want, rtol=0, atol=1e-12 * angle)
            assert_array_equal(
                rdggs.centroids(indices, plane=True),
                np.array([c.centroid(plane=True) for c in cells]),
            )
            shapes = {c.ellipsoidal_shape for c in cells}
            self.assertEqual(shapes, {"quad", "cap", "dart", "skew_quad"})
        c = WGS84_003.centroids(["P44", "", "N4"])
        self.assertTrue(np.isnan(c[1]).all())
        self.assertFalse(np.isnan(c[[0, 2]]).any())

    def test_skew_quad_centroids_across_antimeridian(self):
        # The OGC grid rotates WGS84_003 by 50 degrees. This moves some
        # skew quads across the antimeridian but must rotate their
        # centroids by exactly the same amount (issue #218).
        suids = [(N, 3, 3), (N, 3, 5, 1), (S, 3, 4, 7), (N, 3, 5, 6)]
        expected = np.array([WGS84_003.cell(s).centroid(plane=False) for s in suids])
        expected[:, 0] = (expected[:, 0] + 50 + 180) % 360 - 180
        for grid in (WGS84_003_OGC, WGS84_003_OGC_RADIANS):
            cells = [grid.cell(s) for s in suids]
            want = np.radians(expected) if grid.ellipsoid.radians else expected
            with self.subTest(radians=grid.ellipsoid.radians, batch=False):
                got = [c.centroid(plane=False) for c in cells]
                np.testing.assert_allclose(got, want, rtol=0, atol=1e-12)
            with self.subTest(radians=grid.ellipsoid.radians, batch=True):
                got = grid.centroids([str(c) for c in cells])
                np.testing.assert_allclose(got, want, rtol=0, atol=1e-12)

    def test_cells_from_points_matches_cell_from_point(self):
        # cells_from_points makes cell_from_point's decisions for every
        # point at once: index strings must agree exactly, including at
        # lattice edges (nudged by one ulp either way), outside the image
        # (empty string for None) and for NaN input.
        from numpy.testing import assert_array_equal

        rng = np.random.default_rng(20260811)

        def scalar(rdggs, res, xs, ys, plane):
            cells = [
                rdggs.cell_from_point(res, (float(a), float(b)), plane=plane)
                for a, b in zip(xs, ys, strict=True)
            ]
            return np.array(["" if c is None else str(c) for c in cells])

        for rdggs in (WGS84_003, WGS84_003_RADIANS, WGS84_123, WGS84_122):
            R = rdggs.ellipsoid.R_A
            angle = 1.0 if rdggs.ellipsoid.radians else 180 / pi
            lon = rng.uniform(-pi, pi, 400) * angle
            lat = np.arcsin(rng.uniform(-1, 1, 400)) * angle
            w = rdggs.cell_width(2)
            gx = -pi * R + w * np.arange(0, 4 * rdggs.N_side**2 + 1, 3)
            gy = -3 * pi * R / 4 + w * np.arange(0, 6 * rdggs.N_side**2 + 1, 4)
            ex, ey = (a.ravel() for a in np.meshgrid(gx, gy))
            px = np.concatenate(
                [
                    rng.uniform(-pi * R - 1, pi * R + 1, 400),
                    ex,
                    np.nextafter(ex, np.inf),
                    np.nextafter(ex, -np.inf),
                    [np.nan, 0.0],
                ]
            )
            py = np.concatenate(
                [
                    rng.uniform(-3 * pi * R / 4 - 1, 3 * pi * R / 4 + 1, 400),
                    ey,
                    ey,
                    np.nextafter(ey, -np.inf),
                    [0.0, np.nan],
                ]
            )
            for res in (0, 1, 2, 4, 7):
                assert_array_equal(
                    rdggs.cells_from_points(lon, lat, res, plane=False),
                    scalar(rdggs, res, lon, lat, False),
                )
                assert_array_equal(
                    rdggs.cells_from_points(px, py, res, plane=True),
                    scalar(rdggs, res, px, py, True),
                )
        # Shape is preserved and the result is a string array.
        out = WGS84_003.cells_from_points(
            np.zeros((2, 3)), np.full((2, 3), 10.0), 2, plane=False
        )
        self.assertEqual(out.shape, (2, 3))
        self.assertTrue(out.dtype.kind == "U")
        expected = str(WGS84_003.cell_from_point(2, (0.0, 10.0), plane=False))
        self.assertTrue((out == expected).all())

    def test_boundary_array(self):
        import shapely
        from numpy.testing import assert_allclose, assert_array_equal

        rdggs = WGS84_003
        cell_sets = [
            list(rdggs.cell((P, 0)).subcells()),  # quads
            list(rdggs.cell((N, 4)).subcells()),  # cap + darts + skew quads
            [rdggs.cell((Q, i)) for i in (0, 1, 2)]
            + [rdggs.cell((N, i)) for i in (6, 7, 8)],  # region-crossing
            [rdggs.cell((P, 0))] + list(rdggs.cell((P, 0)).subcells()),  # mixed
            [rdggs.cell((S, 4)), rdggs.cell((S, 4)), rdggs.cell((O, 1))],  # repeats
        ]
        for cells in cell_sets:
            indices = [str(c) for c in cells]
            for n in (2, 3, 7):
                # Shape, dtype, order: row k is cells[k].boundary(n) in order.
                b = rdggs.boundary_array(indices, n=n, plane=False)
                self.assertEqual(b.shape, (len(cells), 4 * n - 4, 2))
                self.assertEqual(b.dtype, np.float64)
                for row, c in zip(b, cells, strict=True):
                    assert_allclose(
                        row, c.boundary(n=n, plane=False), rtol=0, atol=1e-9
                    )
                # Planar mode is the same arithmetic as Cell.boundary(plane=True).
                bp = rdggs.boundary_array(indices, n=n, plane=True)
                for row, c in zip(bp, cells, strict=True):
                    assert_array_equal(row, np.array(c.boundary(n=n, plane=True)))
                # cell_boundaries is this array as a dictionary of point lists.
                d = rdggs.cell_boundaries(cells, n=n, plane=False)
                for row, c in zip(b, cells, strict=True):
                    assert_array_equal(row, np.array(d[c]))
        # n below 2 clamps to 2, like boundary(); empty input gives an empty array.
        first = [str(c) for c in cell_sets[0]]
        # A cell's boundary is a function of the cell alone: the same whether
        # it is computed by itself, with its neighbours, or with cells of
        # another resolution, and a shared edge has one set of coordinates.
        block = [f"Q3{a}{b}" for a in range(9) for b in range(9)] + ["Q30", "N", "S8"]
        for n in (2, 4):
            together = rdggs.boundary_array(block, n=n, plane=False)
            for k, index in enumerate(block):
                alone = rdggs.boundary_array([index], n=n, plane=False)[0]
                assert_array_equal(together[k], alone, index)
        self.assertEqual(rdggs.boundary_array(first, n=1).shape, (9, 4, 2))
        self.assertEqual(rdggs.boundary_array([], n=3).shape, (0, 8, 2))
        # Invalid indices give NaN rows in place, valid ones are unaffected.
        b = rdggs.boundary_array(["P0", "", "X1", "P9", "P0", "N44"], n=2)
        self.assertEqual(b.shape, (6, 4, 2))
        self.assertTrue(np.isnan(b[[1, 2, 3]]).all())
        assert_array_equal(b[0], b[4])
        assert_allclose(
            b[5], rdggs.cell((N, 4, 4)).boundary(plane=False), rtol=0, atol=1e-9
        )
        # The rings build valid polygons in one shapely call, except where a
        # ring straddles the antimeridian (or is the cap, which spans every
        # longitude); splitting those is the caller's concern.
        for face in (P, N):
            block = [rdggs.cell((face, i, j)) for i in range(9) for j in range(9)]
            b = rdggs.boundary_array([str(c) for c in block], n=4)
            polygons = shapely.polygons(b)
            self.assertEqual(len(polygons), 81)
            lon_span = b[:, :, 0].max(axis=1) - b[:, :, 0].min(axis=1)
            unwrapped = lon_span < 180
            self.assertTrue(shapely.is_valid(polygons[unwrapped]).all())
            self.assertTrue((shapely.area(polygons[unwrapped]) > 0).all())
            if face == P:
                self.assertTrue(unwrapped.all())
            else:
                self.assertIn(
                    rdggs.cell((N, 4, 4)),
                    [c for c, u in zip(block, unwrapped, strict=True) if not u],
                )

    def test_cell_from_region(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            # For any planar cell X with nucleus c and width w,
            # a square centered at c with width w/2 should yield X.
            X = rdggs.cell((S, 4, 7))
            c = X.nucleus()
            w = X.width()
            ul = (c[0] - w / 4, c[1] + w / 4)
            dr = (c[0] + w / 4, c[1] - w / 4)
            Y = rdggs.cell_from_region(ul, dr)
            self.assertEqual(X.suid, Y.suid)

            # The nuclei of two cells at the same resolution that have
            # the same parent cell should yield the parent cell.
            A = rdggs.cell((O, 3, 0, 1))
            B = rdggs.cell((O, 3, 0, 5))
            expect = rdggs.cell((O, 3, 0))
            Ac = A.nucleus()
            Bc = B.nucleus()
            get = rdggs.cell_from_region(Ac, Bc)
            self.assertEqual(get, expect)

            # Should work on defunct cases.
            # Rectangle with only two vertices.
            A = rdggs.cell((O, 3, 0, 1))
            B = rdggs.cell((O, 3, 0, 2))
            expect = rdggs.cell((O, 3, 0))
            Ac = A.nucleus()
            Bc = B.nucleus()
            get = rdggs.cell_from_region(Ac, Bc)
            self.assertEqual(get, expect)
            # Rectangle with only one vertex.
            A = rdggs.cell((O, 3, 0, 1))
            B = rdggs.cell((O, 3, 0, 1))
            expect = [O, 3, 0, 1] + [4 for i in range(rdggs.max_resolution - 3)]
            expect = rdggs.cell(expect)
            Ac = A.nucleus()
            Bc = B.nucleus()
            get = rdggs.cell_from_region(Ac, Bc)
            self.assertEqual(get, expect)

            # Test ellipsoidal regions.
            # An ellipsoidal cap contained in S4 but not in S44.
            PI = rdggs.ellipsoid.pi()
            X = rdggs.cell((S, 4))
            vertices = X.vertices(plane=False)
            phi = vertices[0][1] - PI / 100
            ul = (-PI, phi)
            dr = (-PI, -PI / 2)
            get = rdggs.cell_from_region(ul, dr, plane=False)
            expect = rdggs.cell((S, 4))
            self.assertEqual(get, expect)

            # An ellipsoidal quadrangle sharing two vertices with an
            # ellipsoidal cell.
            X = rdggs.cell((N, 7))  # A skew quad cell
            vertices = X.vertices(plane=False)
            fuzz = 1e-3  # To avoid rounding errors
            ul = vertices[3][0] + fuzz, vertices[0][1] - fuzz
            dr = vertices[2][0] - fuzz, vertices[2][1] + fuzz
            get = rdggs.cell_from_region(ul, dr, plane=False)
            expect = X
            self.assertEqual(get, expect)

    def test_cell_latitudes(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            # Test nuclei latitudes.
            R_A = rdggs.ellipsoid.R_A
            resolution = 1
            get = rdggs.cell_latitudes(
                resolution, -R_A * pi / 2, R_A * pi / 2, True, plane=True
            )
            expect = R_A * array(
                [
                    -pi / 3,
                    -pi / 6,
                    0,
                    pi / 6,
                    pi / 3,
                ]
            )
            for i in range(len(expect)):
                self.assertAlmostEqual(get[i], expect[i])

            get = rdggs.cell_latitudes(
                resolution, -R_A * pi / 3, R_A * pi / 3, True, plane=True
            )
            expect = R_A * array([-pi / 6, 0, pi / 6])
            for i in range(len(expect)):
                self.assertAlmostEqual(get[i], expect[i])

            # Test boundary latitudes:
            resolution = 1
            get = rdggs.cell_latitudes(
                resolution, -R_A * pi / 2, R_A * pi / 2, False, plane=True
            )
            expect = R_A * array(
                [-5 * pi / 12, -pi / 4, -pi / 12, pi / 12, pi / 4, 5 * pi / 12]
            )
            for i in range(len(get)):
                self.assertAlmostEqual(get[i], expect[i])

            get = rdggs.cell_latitudes(
                resolution, -R_A * pi / 4, R_A * 5 * pi / 12, False, plane=True
            )
            expect = R_A * array([-pi / 4, -pi / 12, pi / 12, pi / 4])
            for i in range(len(expect)):
                self.assertAlmostEqual(get[i], expect[i])

    def test_cells_from_meridian(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            PI = rdggs.ellipsoid.pi()
            lam = -PI / 2 + 0.2
            phi_min = -PI / 2 + 0.1
            phi_max = PI / 2 - 0.1
            get = rdggs.cells_from_meridian(1, lam, phi_min, phi_max)
            expect = [
                rdggs.cell([N, 4]),
                rdggs.cell([N, 8]),
                rdggs.cell([N, 5]),
                rdggs.cell([P, 0]),
                rdggs.cell([P, 3]),
                rdggs.cell([P, 6]),
                rdggs.cell([S, 2]),
                rdggs.cell([S, 5]),
                rdggs.cell([S, 4]),
            ]
            self.assertEqual(get, expect)

    def test_cells_from_parallel(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            PI = rdggs.ellipsoid.pi()
            phi = PI / 3
            lam_min = -PI
            lam_max = PI
            get = rdggs.cells_from_parallel(1, phi, lam_min, lam_max)
            expect = [
                rdggs.cell([N, 6]),
                rdggs.cell([N, 7]),
                rdggs.cell([N, 8]),
                rdggs.cell([N, 5]),
                rdggs.cell([N, 2]),
                rdggs.cell([N, 1]),
                rdggs.cell([N, 0]),
                rdggs.cell([N, 3]),
            ]
            self.assertEqual(get, expect)

            phi = PI / 3
            lam_min = -PI
            lam_max = -PI + 0.1
            get = rdggs.cells_from_parallel(1, phi, lam_min, lam_max)
            expect = [rdggs.cell([N, 6])]
            self.assertEqual(get, expect)

            phi = PI / 3
            lam_min = -PI
            lam_max = 0
            get = rdggs.cells_from_parallel(1, phi, lam_min, lam_max)
            expect = [
                rdggs.cell([N, 6]),
                rdggs.cell([N, 7]),
                rdggs.cell([N, 8]),
                rdggs.cell([N, 5]),
                rdggs.cell([N, 2]),
            ]
            self.assertEqual(get, expect)

    def test_cells_from_region(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            PI = rdggs.ellipsoid.pi()
            # Rectangle.
            R_A = rdggs.ellipsoid.R_A
            ul = R_A * array((-0.1, pi / 4))
            dr = R_A * array((0.1, -pi / 4))
            get = rdggs.cells_from_region(1, ul, dr, plane=True)
            expect = [
                [rdggs.cell((P, 2)), rdggs.cell((Q, 0))],
                [rdggs.cell((P, 5)), rdggs.cell((Q, 3))],
                [rdggs.cell((P, 8)), rdggs.cell((Q, 6))],
            ]
            self.assertEqual(get, expect)

            # Quad.
            ul = (0, PI / 3)
            dr = (PI / 2, PI / 6)
            get = rdggs.cells_from_region(1, ul, dr, plane=False)
            expect = [
                [rdggs.cell((N, 2)), rdggs.cell((N, 1)), rdggs.cell((N, 0))],
                [
                    rdggs.cell((Q, 0)),
                    rdggs.cell((Q, 1)),
                    rdggs.cell((Q, 2)),
                    rdggs.cell((R, 0)),
                ],
            ]

            # Defunct quad.
            ul = (0, -PI / 6)
            dr = (PI / 2, -PI / 2)
            get = rdggs.cells_from_region(1, ul, dr, plane=False)
            expect = [
                [
                    rdggs.cell((Q, 6)),
                    rdggs.cell((Q, 7)),
                    rdggs.cell((Q, 8)),
                    rdggs.cell((R, 6)),
                ],
                [rdggs.cell((S, 8)), rdggs.cell((S, 7)), rdggs.cell((S, 6))],
                [rdggs.cell((S, 4))],
            ]

            # Cap.
            ul = (-PI, PI / 2)
            dr = (-PI, PI / 7)
            get = rdggs.cells_from_region(1, ul, dr, plane=False)
            expect = [
                [rdggs.cell((N, 4))],
                [
                    rdggs.cell((N, 6)),
                    rdggs.cell((N, 7)),
                    rdggs.cell((N, 8)),
                    rdggs.cell((N, 5)),
                    rdggs.cell((N, 2)),
                    rdggs.cell((N, 1)),
                    rdggs.cell((N, 0)),
                    rdggs.cell((N, 3)),
                ],
                [
                    rdggs.cell((O, 0)),
                    rdggs.cell((O, 1)),
                    rdggs.cell((O, 2)),
                    rdggs.cell((P, 0)),
                    rdggs.cell((P, 1)),
                    rdggs.cell((P, 2)),
                    rdggs.cell((Q, 0)),
                    rdggs.cell((Q, 1)),
                    rdggs.cell((Q, 2)),
                    rdggs.cell((R, 0)),
                    rdggs.cell((R, 1)),
                    rdggs.cell((R, 2)),
                ],
            ]
            self.assertEqual(get, expect)

            # Cap.
            ul = (-PI, -PI / 3)
            dr = (-PI, -PI / 2)
            get = rdggs.cells_from_region(1, ul, dr, plane=False)
            expect = [
                [
                    rdggs.cell((S, 0)),
                    rdggs.cell((S, 1)),
                    rdggs.cell((S, 2)),
                    rdggs.cell((S, 5)),
                    rdggs.cell((S, 8)),
                    rdggs.cell((S, 7)),
                    rdggs.cell((S, 6)),
                    rdggs.cell((S, 3)),
                ],
                [rdggs.cell((S, 4))],
            ]
            self.assertEqual(get, expect)

    def test_random_cell(self):
        """
        `random_cell` has no other test: its doctest is +SKIP because the
        output is random. Assert the invariants instead of an exact value.
        """
        rdggs = WGS84_003
        for resolution in range(4):
            for _ in range(25):
                cell = rdggs.random_cell(resolution)
                self.assertEqual(cell.resolution, resolution)
                self.assertIs(cell.rdggs, rdggs)
                self.assertIn(cell.suid[0], CELLS0)
                # A round trip through the index string must give it back.
                self.assertEqual(
                    str(rdggs.cell(rdggs.parse_index(str(cell)))), str(cell)
                )

        # resolution=None draws the resolution uniformly as well.
        seen = set()
        for _ in range(200):
            cell = rdggs.random_cell()
            self.assertIsNotNone(cell.resolution)
            self.assertGreaterEqual(cell.resolution, 0)
            self.assertLessEqual(cell.resolution, rdggs.max_resolution)
            seen.add(cell.resolution)
        self.assertGreater(len(seen), 1, "resolution looks fixed, not random")


# ------------------------------------------------------------------------------
if __name__ == "__main__":
    unittest.main()


class GeodesicLineTestCase(unittest.TestCase):
    """
    `cells_from_line(..., line="geodesic")` traces the shortest path on the
    ellipsoid. The reference it is checked against is the thing the
    docstring used to tell callers to build for themselves: the same
    geodesic densified into many short plate carree segments.
    """

    def setUp(self):
        self.rdggs = WGS84_003

    def densified(self, resolution, start, end, n):
        """The geodesic traced as a chain of `n` short plate carree steps."""
        points = self.rdggs.geodesic_points(start, end, n + 1)
        cells = []
        for a, b in itertools.pairwise(points):
            # Each step is short, so the short way across the antimeridian
            # is the one that approximates the geodesic; the plate carree
            # default would send a straddling step the long way round.
            for cell in self.rdggs.cells_from_line(
                resolution, a, b, plane=False, wrap_antimeridian=True
            ):
                if not cells or cells[-1] != cell:
                    cells.append(cell)
        return [str(c) for c in cells]

    def test_matches_a_densified_trace(self):
        cases = [
            ("equatorial", (-20.0, 5.0), (40.0, -3.0)),
            ("mid-latitude", (-20.0, 35.0), (60.0, 52.0)),
            ("over a polar face", (10.0, 70.0), (-170.0, 72.0)),
            ("across the antimeridian", (150.0, -20.0), (-150.0, -30.0)),
        ]
        for name, start, end in cases:
            with self.subTest(case=name):
                exact = [
                    str(c)
                    for c in self.rdggs.cells_from_line(3, start, end, line="geodesic")
                ]
                self.assertEqual(exact, self.densified(3, start, end, 2000))

    def test_densification_converges_on_the_exact_trace(self):
        # The approximation the exact sweep replaces: as the step shrinks,
        # the densified trace must stop changing and equal the exact one.
        start, end = (-20.0, 35.0), (60.0, 52.0)
        exact = [
            str(c) for c in self.rdggs.cells_from_line(4, start, end, line="geodesic")
        ]
        previous_wrong = None
        for n in (4, 32, 512, 4000):
            got = self.densified(4, start, end, n)
            if n == 4000:
                self.assertEqual(got, exact, "did not converge at the finest step")
            elif got != exact:
                previous_wrong = n
        self.assertIsNotNone(
            previous_wrong, "a coarse densification should differ from the exact trace"
        )

    def test_meridian_and_equator_agree_under_both_semantics(self):
        # A meridian and the equator are geodesics and plate carree lines at
        # once, so the two semantics must give the very same cells.
        for name, start, end in (
            ("meridian", (25.0, -40.0), (25.0, 78.0)),
            ("equator", (-30.0, 0.0), (55.0, 0.0)),
        ):
            with self.subTest(case=name):
                geodesic = self.rdggs.cells_from_line(4, start, end, line="geodesic")
                flat = self.rdggs.cells_from_line(4, start, end, line="plate_carree")
                self.assertEqual(geodesic, flat)

    def test_consecutive_cells_touch(self):
        # The contract the other semantics keep: the sequence is a path.
        cells = self.rdggs.cells_from_line(
            4, (-60.0, -25.0), (100.0, 65.0), line="geodesic"
        )
        self.assertGreater(len(cells), 10)
        for a, b in itertools.pairwise(cells):
            self.assertTrue(
                a.touches(b) or a.overlaps(b), f"{a} and {b} are not adjacent"
            )

    def test_antipodal_raises(self):
        for start, end in (((10.0, 20.0), (-170.0, -20.0)), ((0.0, 0.0), (180.0, 0.0))):
            with self.subTest(pair=(start, end)):
                with self.assertRaises(ValueError):
                    self.rdggs.cells_from_line(3, start, end, line="geodesic")
                with self.assertRaises(ValueError):
                    self.rdggs.geodesic_points(start, end, 5)

    def test_unknown_semantics_raises(self):
        with self.assertRaises(ValueError):
            self.rdggs.cells_from_line(3, (0.0, 0.0), (1.0, 1.0), line="great_circle")

    def test_plane_flag_still_selects_the_old_semantics(self):
        start, end = (-20.0, 35.0), (60.0, 52.0)
        self.assertEqual(
            self.rdggs.cells_from_line(3, start, end, plane=False),
            self.rdggs.cells_from_line(3, start, end, line="plate_carree"),
        )

    def test_geodesic_points(self):
        start, end = (-20.0, 35.0), (150.0, 62.0)
        points = self.rdggs.geodesic_points(start, end, 9)
        self.assertEqual(len(points), 9)
        self.assertEqual(points[0], start)
        self.assertEqual(points[-1], end)
        # Evenly spaced by arc length, so consecutive gaps agree.
        geod = _geod(self.rdggs.ellipsoid.a, self.rdggs.ellipsoid.f)
        gaps = [
            geod.inv(a[0], a[1], b[0], b[1])[2] for a, b in itertools.pairwise(points)
        ]
        for gap in gaps:
            self.assertAlmostEqual(gap, gaps[0], delta=gaps[0] * 1e-9)
        with self.assertRaises(ValueError):
            self.rdggs.geodesic_points(start, end, 1)


class LineCrossingsTestCase(unittest.TestCase):
    """
    `line_crossings` reports how much of a line's length on the ellipsoid
    falls in each cell. The reference is a brute-force walk: step along the
    line, ask which cell each step is in, and accumulate.
    """

    def setUp(self):
        self.rdggs = WGS84_003
        self.geod = _geod(self.rdggs.ellipsoid.a, self.rdggs.ellipsoid.f)

    def brute_force(self, resolution, start, end, steps=100000):
        total = self.geod.inv(start[0], start[1], end[0], end[1])[2]
        points = self.rdggs.geodesic_points(start, end, steps + 1)
        order, shares, previous = [], {}, None
        for a, b in itertools.pairwise(points):
            middle = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
            cell = str(self.rdggs.cell_from_point(resolution, middle, plane=False))
            if cell != previous:
                order.append(cell)
                previous = cell
            shares[len(order) - 1] = shares.get(len(order) - 1, 0.0) + total / steps
        return [(order[i], shares[i] / total) for i in range(len(order))]

    def test_matches_a_brute_force_walk(self):
        for name, start, end in (
            ("mid-latitude", (-20.0, 35.0), (60.0, 52.0)),
            ("polar", (10.0, 70.0), (-170.0, 72.0)),
            ("equatorial", (-33.0, 4.0), (41.0, -7.0)),
        ):
            with self.subTest(case=name):
                got = [
                    (str(cell), fraction)
                    for cell, fraction in self.rdggs.line_crossings(
                        3, start, end, line="geodesic"
                    )
                    if fraction > 0
                ]
                want = self.brute_force(3, start, end)
                self.assertEqual([c for c, _ in got], [c for c, _ in want])
                for (_, a), (_, b) in zip(got, want, strict=True):
                    # The reference is only as good as its step, 1e-5 of
                    # the line.
                    self.assertAlmostEqual(a, b, delta=2e-5)

    def test_fractions_sum_to_one(self):
        for line in ("geodesic", "plate_carree"):
            with self.subTest(line=line):
                crossings = self.rdggs.line_crossings(
                    4, (-60.0, -25.0), (100.0, 65.0), line=line
                )
                self.assertAlmostEqual(sum(f for _, f in crossings), 1.0, places=12)

    def test_planar_line_off_the_grid_still_sums_to_one(self):
        # The grid's planar image is a cross, so this line leaves it in the
        # middle. That stretch has no counterpart on the ellipsoid, so it
        # is not length that goes missing -- it is no length at all.
        R = self.rdggs.ellipsoid.R_A
        start, end = (-2.2 * R, -1.1 * R), (2.2 * R, 0.4 * R)
        off_grid = [
            i
            for i in range(1, 200)
            if self.rdggs.cell_from_point(
                1,
                (
                    start[0] + (end[0] - start[0]) * i / 200,
                    start[1] + (end[1] - start[1]) * i / 200,
                ),
                plane=True,
            )
            is None
        ]
        self.assertTrue(off_grid, "this line was supposed to leave the grid")
        crossings = self.rdggs.line_crossings(1, start, end, plane=True)
        self.assertAlmostEqual(sum(f for _, f in crossings), 1.0, places=12)

    def test_entries_line_up_with_cells_from_line(self):
        start, end = (-20.0, 35.0), (60.0, 52.0)
        for line in ("geodesic", "plate_carree"):
            with self.subTest(line=line):
                cells = self.rdggs.cells_from_line(3, start, end, line=line)
                crossings = self.rdggs.line_crossings(3, start, end, line=line)
                self.assertEqual([c for c, _ in crossings], cells)

    def test_a_revisited_cell_gets_an_entry_per_visit(self):
        # Polar paths can leave a cell and come back; each visit is its own
        # entry, which a dict keyed by cell could not express.
        start, end = (-109.18578116, 61.94869435), (44.66390308, 85.61048349)
        crossings = self.rdggs.line_crossings(3, start, end, line="geodesic")
        names = [str(c) for c, _ in crossings]
        repeated = {n for n in names if names.count(n) > 1}
        self.assertTrue(repeated, "expected this line to revisit a cell")
        for name in repeated:
            shares = [f for c, f in crossings if str(c) == name]
            self.assertEqual(len(shares), names.count(name))
            for share in shares:
                self.assertGreater(share, 0.0)

    def test_planar_lines_never_raise_on_the_grid_boundary(self):
        # A run's ends lie exactly on cell edges, and an edge that is
        # also the boundary of the grid's planar image lies outside the
        # inverse projection's domain.
        import random

        R = self.rdggs.ellipsoid.R_A
        random.seed(99)
        checked = 0
        for _ in range(1500):
            start = (
                random.uniform(-3.4 * R, 3.4 * R),
                random.uniform(-2.5 * R, 2.5 * R),
            )
            end = (random.uniform(-3.4 * R, 3.4 * R), random.uniform(-2.5 * R, 2.5 * R))
            if (
                self.rdggs.cell_from_point(1, start, plane=True) is None
                or self.rdggs.cell_from_point(1, end, plane=True) is None
            ):
                continue
            checked += 1
            crossings = self.rdggs.line_crossings(1, start, end, plane=True)
            self.assertAlmostEqual(sum(f for _, f in crossings), 1.0, places=9)
        self.assertGreater(checked, 100, "not enough planar lines were exercised")

    def test_a_line_of_no_length(self):
        # Both endpoints in the same place: one cell, and no length to
        # share out.
        point = (174.0, -41.0)
        for line in ("geodesic", "plate_carree"):
            with self.subTest(line=line):
                cells = self.rdggs.cells_from_line(5, point, point, line=line)
                self.assertEqual(len(cells), 1)
                crossings = self.rdggs.line_crossings(5, point, point, line=line)
                self.assertEqual([c for c, _ in crossings], cells)
                self.assertEqual([f for _, f in crossings], [0.0])

    def test_off_grid_endpoints_give_nothing(self):
        R = self.rdggs.ellipsoid.R_A
        self.assertEqual(
            self.rdggs.line_crossings(
                1, (0.0, 1.2 * R), (0.1 * R, 1.3 * R), plane=True
            ),
            [],
        )


class DiscontinuousPlanarLineTestCase(unittest.TestCase):
    """
    The grid's planar image is a cross, so a straight planar line can leave
    it. `cells_from_line` still returns the cells on both sides, which is
    the honest answer to the question asked, but the result is not a
    connected path and the caller is told so.
    """

    def setUp(self):
        self.rdggs = WGS84_003
        # Sao Paulo to Berlin: a fifth of the planar line is off the grid.
        self.start = self.rdggs.rhealpix(-46.63, -23.55)
        self.end = self.rdggs.rhealpix(13.40, 52.52)

    def test_warns_and_the_path_is_broken(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            cells = self.rdggs.cells_from_line(2, self.start, self.end, plane=True)
        self.assertEqual(len(caught), 1)
        self.assertIn("not a connected path", str(caught[0].message))
        self.assertEqual(caught[0].filename, __file__, "should blame the caller")
        # The warning is earned: some consecutive pair really does not touch.
        broken = [
            (a, b)
            for a, b in itertools.pairwise(cells)
            if not (a.touches(b) or a.overlaps(b))
        ]
        self.assertTrue(broken, "expected a break in the returned path")

    def test_line_crossings_warns_too(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            crossings = self.rdggs.line_crossings(2, self.start, self.end, plane=True)
        self.assertEqual(len(caught), 1)
        # The fractions still sum to 1: the stretch off the grid has no
        # counterpart on the ellipsoid, so it is no length at all.
        self.assertAlmostEqual(sum(f for _, f in crossings), 1.0, places=9)

    def test_no_warning_when_the_line_stays_on_the_grid(self):
        for line, start, end in (
            ("geodesic", (-46.63, -23.55), (13.40, 52.52)),
            ("plate_carree", (-46.63, -23.55), (13.40, 52.52)),
        ):
            with self.subTest(line=line):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    self.rdggs.cells_from_line(2, start, end, line=line)
                self.assertEqual(caught, [])


class GeodesicSweepEdgeCaseTestCase(unittest.TestCase):
    """
    The branches the sweep takes only for exact or degenerate input, which
    ordinary traces never reach.
    """

    def setUp(self):
        self.rdggs = WGS84_003

    def test_a_geodesic_along_a_face_meridian(self):
        # Due north along longitude 90, a face boundary: every point is
        # exactly on it, so the sweep takes its exact-crossing branch.
        trace = self.rdggs._trace_line(
            3, (90.0, -30.0), (90.0, 60.0), False, False, "geodesic"
        )
        self.assertTrue(
            all(trace.point_at(t / 8)[0] == 90.0 for t in range(9)),
            "this test needs the longitudes to be exactly on the boundary",
        )
        cells = self.rdggs.cells_from_line(
            3, (90.0, -30.0), (90.0, 60.0), line="geodesic"
        )
        self.assertGreater(len(cells), 10)
        for a, b in itertools.pairwise(cells):
            self.assertTrue(a.touches(b) or a.overlaps(b))
        # A meridian is a geodesic and a plate carree line at once.
        self.assertEqual(
            cells,
            self.rdggs.cells_from_line(
                3, (90.0, -30.0), (90.0, 60.0), line="plate_carree"
            ),
        )

    def test_arc_length_gives_up_gracefully(self):
        # A run whose samples cannot be nudged inside the projection's
        # domain contributes no length rather than raising.
        def nowhere(_t):
            raise ValueError("outside the projection's domain")

        cell = self.rdggs.cell(["N", 0])
        trace = dggs_module._LineTrace(
            start=cell,
            end=cell,
            runs=[(cell, 0.0, 1.0)],
            point_at=lambda t: (0.0, 0.0),
            lonlat_at=nowhere,
            geodesic_length=None,
        )
        self.assertEqual(self.rdggs._arc_length(trace, 0.0, 1.0), 0.0)


class OGCPresetTestCase(unittest.TestCase):
    # Identifiers from Ecere's DGGAL 0.0.7, which implements the registered DGGRS.
    DGGAL = (
        ((-138.503878, 1.354785), 6, "R553110"),
        ((-52.236093, -8.820946), 10, "O5753828785"),
        ((-156.539501, 83.82695), 6, "N438261"),
        ((-24.240294, 84.476058), 14, "N45633856162200"),
        ((-11.031765, -88.971972), 6, "S444513"),
        ((6.665386, -84.032342), 10, "S4533800712"),
        ((33.324094, 41.9), 6, "P210222"),
        ((153.942207, 10.712561), 1, "R3"),
    )

    def test_matches_dggal(self):
        for point, resolution, expected in self.DGGAL:
            with self.subTest(point=point):
                cell = WGS84_003_OGC.cell_from_point(resolution, point, plane=False)
                self.assertEqual(str(cell), expected)

    def test_radians_matches_degrees(self):
        for point, resolution, _ in self.DGGAL:
            with self.subTest(point=point):
                degrees = WGS84_003_OGC.cell_from_point(resolution, point, plane=False)
                radians = WGS84_003_OGC_RADIANS.cell_from_point(
                    resolution, tuple(np.deg2rad(point)), plane=False
                )
                self.assertEqual(str(radians), str(degrees))

    def test_differs_from_wgs84_003(self):
        point = (174, -37)
        self.assertEqual(
            str(WGS84_003_OGC.cell_from_point(1, point, plane=False)), "R7"
        )
        self.assertNotEqual(str(WGS84_003.cell_from_point(1, point, plane=False)), "R7")

    def test_uri(self):
        def grid(lon_0=50, N_side=3, north_square=0, radians=False, **ellipsoid):
            ellipsoid.setdefault("a", WGS84_A)
            if "R" not in ellipsoid and "b" not in ellipsoid:
                ellipsoid.setdefault("f", WGS84_F)
            return RHEALPixDGGS(
                Ellipsoid(lon_0=lon_0, radians=radians, **ellipsoid),
                N_side=N_side,
                north_square=north_square,
            )

        registered = {
            "degrees preset": WGS84_003_OGC,
            "radians preset": WGS84_003_OGC_RADIANS,
            "built by hand": grid(),
            "wrapped lon_0": grid(lon_0=410),
            "WGS84 from b": grid(b=WGS84_B),
            "coarser max_areal_resolution": RHEALPixDGGS(
                WGS84_003_OGC.ellipsoid, max_areal_resolution=1e6
            ),
        }
        for name, rdggs in registered.items():
            with self.subTest(name):
                self.assertEqual(rdggs.uri, _OGC_RHEALPIX_URI)

        unregistered = {
            "WGS84_003": WGS84_003,
            "WGS84_003_RADIANS": WGS84_003_RADIANS,
            "WGS84_002": dggs_module.WGS84_002,
            "UNIT_003": dggs_module.UNIT_003,
            "lon_0 0": grid(lon_0=0),
            "50 radians": grid(lon_0=50, radians=True),
            "N_side 2": grid(N_side=2),
            "north_square 1": grid(north_square=1),
            "sphere": grid(R=WGS84_R_A),
            "GRS80": grid(f=1 / 298.257222101),
        }
        for name, rdggs in unregistered.items():
            with self.subTest(name):
                self.assertIsNone(rdggs.uri)

    def test_from_uri(self):
        for radians in (False, True):
            with self.subTest(radians=radians):
                rdggs = RHEALPixDGGS.from_uri(_OGC_RHEALPIX_URI, radians=radians)
                self.assertEqual(rdggs.uri, _OGC_RHEALPIX_URI)
                self.assertEqual(rdggs.ellipsoid.radians, radians)
                self.assertAlmostEqual(
                    (
                        np.rad2deg(rdggs.ellipsoid.lon_0)
                        if radians
                        else rdggs.ellipsoid.lon_0
                    ),
                    50,
                )
                for point, resolution, expected in self.DGGAL:
                    p = tuple(np.deg2rad(point)) if radians else point
                    cell = rdggs.cell_from_point(resolution, p, plane=False)
                    self.assertEqual(str(cell), expected)

    def test_from_uri_http_and_max_areal_resolution(self):
        http = _OGC_RHEALPIX_URI.replace("https://", "http://")
        rdggs = RHEALPixDGGS.from_uri(http, max_areal_resolution=1e6)
        self.assertEqual(rdggs.uri, _OGC_RHEALPIX_URI)
        self.assertEqual(rdggs.max_areal_resolution, 1e6)

    def test_from_uri_unknown(self):
        for uri in (
            "https://www.opengis.net/def/dggrs/OGC/1.0/HEALPix",
            "rHEALPix",
            _OGC_RHEALPIX_URI + "/",
        ):
            with self.subTest(uri=uri), self.assertRaises(ValueError):
                RHEALPixDGGS.from_uri(uri)

    def test_sub_zone_order(self):
        cases = {
            "WGS84_003_OGC": (WGS84_003_OGC, "scanline"),
            "WGS84_003_OGC_RADIANS": (WGS84_003_OGC_RADIANS, "scanline"),
            "built by hand": (RHEALPixDGGS(Ellipsoid(lon_0=50)), "scanline"),
            "WGS84_003": (WGS84_003, "mortonCurve"),
            "WGS84_002": (dggs_module.WGS84_002, "mortonCurve"),
            "UNIT_003": (dggs_module.UNIT_003, "mortonCurve"),
        }
        for name, (rdggs, expected) in cases.items():
            with self.subTest(name):
                self.assertEqual(rdggs.sub_zone_order, expected)
                # Every grid supports its own order.
                cell = rdggs.cell(["N"])
                self.assertEqual(
                    len(list(cell.subcells(1, order=rdggs.sub_zone_order))),
                    rdggs.N_side**2,
                )


class GridEqualityTestCase(unittest.TestCase):
    # Grids differing only in lon_0 or angular unit used to compare equal.
    def setUp(self):
        self.standard = WGS84_003
        self.rotated = RHEALPixDGGS(Ellipsoid(lon_0=50))

    def test_grids(self):
        self.assertEqual(WGS84_003, RHEALPixDGGS(Ellipsoid()))
        self.assertEqual(self.rotated, RHEALPixDGGS(Ellipsoid(lon_0=410)))
        self.assertNotEqual(self.standard, self.rotated)
        self.assertNotEqual(WGS84_003, WGS84_003_RADIANS)
        self.assertNotEqual(WGS84_003, WGS84_003_OGC)
        self.assertNotEqual(WGS84_003_OGC, WGS84_003_OGC_RADIANS)

    def test_cells(self):
        self.assertNotEqual(self.standard.cell(["N"]), self.rotated.cell(["N"]))
        self.assertNotEqual(WGS84_003.cell(["N"]), WGS84_003_RADIANS.cell(["N"]))
        self.assertEqual(
            self.rotated.cell(["N"]), RHEALPixDGGS(Ellipsoid(lon_0=50)).cell(["N"])
        )

    def test_mixing_grids_raises(self):
        from rhealpixdggs.zoneset import ZoneSet

        with self.assertRaises(ValueError):
            ZoneSet(self.standard, [self.rotated.cell(["N"])])
        with self.assertRaises(ValueError):
            ZoneSet(self.standard, ["N"]).union(ZoneSet(self.rotated, ["N"]))
        with self.assertRaises(ValueError):
            self.standard.cell(["N"]).intersects(self.rotated.cell(["N"]))


class CubeFoldTestCase(unittest.TestCase):
    # xyz_cube folds the planar image onto a cube centred at the origin.
    # Which cube face each polar square lands on, and how it is turned,
    # depends on north_square and south_square.
    FACE_AXIS: ClassVar[dict[str, tuple[int, int]]] = {
        "N": (1, 1),
        "S": (1, -1),
        "O": (2, 1),
        "P": (0, 1),
        "Q": (2, -1),
        "R": (0, -1),
    }

    @staticmethod
    def grids():
        for ns, ss in itertools.product(range(4), repeat=2):
            yield RHEALPixDGGS(
                ellipsoid=WGS84_ELLIPSOID, north_square=ns, south_square=ss
            )

    def test_each_face_folds_isometrically_onto_its_cube_face(self):
        for rdggs in self.grids():
            w = rdggs.cell_width(0)
            for face, (axis, sign) in self.FACE_AXIS.items():
                points = rdggs.cell([face]).interior(n=3, plane=True, flatten=True)
                images = [np.array(rdggs.xyz_cube(*p)) for p in points]
                for q in images:
                    self.assertAlmostEqual(q[axis], sign * w / 2, delta=1e-6)
                    self.assertLessEqual(np.abs(q).max(), w / 2 + 1e-6)
                pairs = itertools.combinations(zip(points, images, strict=True), 2)
                for (p1, q1), (p2, q2) in pairs:
                    planar = np.hypot(p1[0] - p2[0], p1[1] - p2[1])
                    self.assertAlmostEqual(planar, np.linalg.norm(q1 - q2), delta=1e-6)

    def test_polar_squares_meet_the_equatorial_faces_along_every_edge(self):
        # Points just inside each edge of a polar square fold to within a
        # whisker of points just inside the top (or bottom) edges of the
        # equatorial faces, so the cube closes without a gap, whichever
        # positions the polar squares take.
        n = 200
        for rdggs in self.grids():
            w = rdggs.cell_width(0)
            eps = 1e-3 * w
            t = np.linspace(eps, w - eps, n)
            flat = np.zeros(n)

            def fold(points, rdggs=rdggs):
                return np.array([rdggs.xyz_cube(x, y) for x, y in points])

            def corner(face, rdggs=rdggs, w=w):
                x0, y1 = rdggs.cell([face]).ul_vertex(plane=True)
                return x0, y1 - w

            for polar, top in (("N", True), ("S", False)):
                x0, y0 = corner(polar)
                rim = fold(
                    [
                        *zip(x0 + eps + flat, y0 + t, strict=True),
                        *zip(x0 + w - eps + flat, y0 + t, strict=True),
                        *zip(x0 + t, y0 + eps + flat, strict=True),
                        *zip(x0 + t, y0 + w - eps + flat, strict=True),
                    ]
                )
                edges = []
                for face in "OPQR":
                    fx, fy = corner(face)
                    edge_y = fy + w - eps if top else fy + eps
                    edges.extend(zip(fx + t, edge_y + flat, strict=True))
                equatorial = fold(edges)
                gaps = np.linalg.norm(
                    rim[:, None, :] - equatorial[None, :, :], axis=2
                ).min(axis=1)
                self.assertLess(gaps.max(), 5 * eps)

    def test_longitude_latitude_input_is_projected_first(self):
        rdggs = WGS84_003
        for lon, lat in [(10, 20), (-100, -50), (170, 80), (0, -89)]:
            u, v = rdggs.rhealpix(lon, lat)
            np.testing.assert_allclose(
                rdggs.xyz_cube(lon, lat, lonlat=True),
                rdggs.xyz_cube(u, v),
                rtol=1e-9,
                atol=1e-6,
            )
            np.testing.assert_allclose(
                rdggs.xyz(u, v), rdggs.xyz(lon, lat, lonlat=True), rtol=1e-9, atol=1e-6
            )


class RandomSamplingTestCase(unittest.TestCase):
    def test_random_point_is_seedable_and_lands_in_the_grid(self):
        for plane in (True, False):
            unseeded = WGS84_003.random_point(plane=plane)
            self.assertIsNotNone(WGS84_003.cell_from_point(3, unseeded, plane=plane))
            p = WGS84_003.random_point(plane=plane, rng=Random(7))
            self.assertEqual(p, WGS84_003.random_point(plane=plane, rng=Random(7)))
            self.assertNotEqual(p, WGS84_003.random_point(plane=plane, rng=Random(8)))
            self.assertEqual((type(p[0]), type(p[1])), (float, float))
            self.assertIsNotNone(WGS84_003.cell_from_point(3, p, plane=plane))

    def test_random_cell_is_seedable(self):
        rng = Random(7)
        cells = [WGS84_003.random_cell(rng=rng) for _ in range(30)]
        rng = Random(7)
        self.assertEqual(cells, [WGS84_003.random_cell(rng=rng) for _ in range(30)])
        self.assertGreater(len({c.resolution for c in cells}), 1)
        self.assertEqual(WGS84_003.random_cell(3, rng=Random(1)).resolution, 3)


class RegionEdgeCasesTestCase(unittest.TestCase):
    def test_comparison_with_other_types(self):
        self.assertNotEqual(WGS84_003, 3)
        self.assertFalse(WGS84_003 == 3)
        self.assertIs(WGS84_003.__eq__(3), NotImplemented)

    def test_rings_of_only_invalid_indices(self):
        self.assertEqual(WGS84_003.rings(["bad", "x"]).tolist(), [-1, -1])

    def test_reversed_bounds_give_nothing(self):
        g = WGS84_003
        self.assertEqual(g.cell_latitudes(1, 10, -10), [])
        self.assertEqual(g.cells_from_meridian(1, 0, 10, -10), [])
        self.assertEqual(g.cells_from_parallel(1, 0, 10, -10), [])
        self.assertEqual(g.cells_from_region(1, (10, 10), (0, 20)), [])
        self.assertIsNone(g.cell_width(1, plane=False))

    def test_regions_outside_the_planar_image(self):
        g = WGS84_003
        ul, dr = (1e9, 2e9), (2e9, 1e9)
        self.assertEqual(len(g.cells_in_box(1, ul, dr, plane=True)), 0)
        self.assertEqual(g.cells_from_region(1, ul, dr, plane=True), [])
        self.assertIsNone(g.cell_from_region(ul, dr, plane=True))

    def test_cell_from_region_caps_and_a_region_no_cell_contains(self):
        g = WGS84_003
        north = g.cell_from_region((-180, 90), (-180, 60), plane=False)
        south = g.cell_from_region((-180, -60), (-180, -90), plane=False)
        self.assertEqual((str(north), str(south)), ("N", "S"))
        self.assertIsNone(g.cell_from_region((-100, 10), (100, -10), plane=False))

    def test_cells_from_region_within_one_cell(self):
        g = WGS84_003
        R = g.ellipsoid.R_A
        ul, dr = (0.1 * R, 0.2 * R), (0.11 * R, 0.19 * R)
        self.assertEqual(
            g.cells_from_region(1, ul, dr, plane=True),
            [[g.cell_from_point(1, ul, plane=True)]],
        )

    def test_cells_from_meridian_short_segments(self):
        g = WGS84_003
        self.assertEqual([str(c) for c in g.cells_from_meridian(1, 0, 1, 2)], ["Q3"])
        self.assertEqual(
            [str(c) for c in g.cells_from_meridian(1, 0, -76, -74)], ["S8", "S4"]
        )

    def test_cells_from_meridian_matches_dense_sampling(self):
        # Every cell holding a sampled point of the meridian is returned, and
        # every returned cell meets the meridian.
        g = WGS84_003
        phis = np.linspace(-89.99, 89.99, 3000)
        for resolution, lam in [(1, 0.1), (2, 10), (2, -50), (2, 170), (3, 44.9)]:
            cells = g.cells_from_meridian(resolution, lam, -90, 90)
            for cell in cells:
                self.assertTrue(cell.intersects_meridian(lam))
            sampled = {
                str(g.cell_from_point(resolution, (lam, phi), plane=False))
                for phi in phis
            }
            self.assertLessEqual(sampled, {str(c) for c in cells})

    def test_cell_latitudes_counts_for_odd_and_even_n_side(self):
        # The docstring's counts: 2 N**r - 1 nuclei and 2 N**r boundaries
        # between the poles for odd N_side, the other way round for even,
        # except at resolution 0 where even N_side has the equator as its
        # one nucleus latitude and the polar rims as its two boundaries.
        for N_side in (2, 3):
            g = RHEALPixDGGS(N_side=N_side)
            R = g.ellipsoid.R_A
            y_pole = R * pi / 2
            for resolution in (0, 1, 2):
                count = 2 * N_side**resolution
                nuclei = g.cell_latitudes(resolution, -y_pole, y_pole, True)
                edges = g.cell_latitudes(resolution, -y_pole, y_pole, False)
                if N_side % 2:
                    self.assertEqual((len(nuclei), len(edges)), (count - 1, count))
                elif resolution == 0:
                    self.assertEqual((len(nuclei), len(edges)), (1, 2))
                else:
                    self.assertEqual((len(nuclei), len(edges)), (count, count - 1))
                w = g.cell_width(resolution)
                np.testing.assert_allclose(np.diff(nuclei), w)
                np.testing.assert_allclose(np.diff(edges), w)
                self.assertIn(0, [round(y, 6) for y in nuclei + edges])
                lats = g.cell_latitudes(resolution, -90, 90, True, plane=False)
                self.assertEqual(len(lats), len(nuclei))
                self.assertEqual(lats, sorted(lats))
                self.assertLess(max(abs(lat) for lat in lats), 90)


class RegionNucleiTestCase(unittest.TestCase):
    def test_nuclei_of_the_cells_covering_a_quadrangle(self):
        # Nuclei of the resolution 1 cells meeting the quadrangle from
        # (0, 45) to (90, 0) on the (1, 2) grid, to the last digit.
        rows = WGS84_123.cells_from_region(1, (0, 45), (90, 0), plane=False)
        self.assertEqual(
            [[str(cell) for cell in row] for row in rows],
            [["N8", "N5", "N2"], ["Q0", "Q1", "Q2", "R0"], ["Q3", "Q4", "Q5", "R3"]],
        )
        expected = [
            [
                (1.90833280887811e-14, 58.52801748206219),
                (45.00000000000002, 58.52801748206219),
                (89.99999999999997, 58.52801748206219),
            ],
            [
                (14.999999999999998, 26.490118751439734),
                (45.0, 26.490118751439734),
                (74.99999999999999, 26.490118751439734),
                (105.00000000000001, 26.490118751439734),
            ],
            [
                (14.999999999999998, 0),
                (45.0, 0),
                (74.99999999999999, 0),
                (105.00000000000001, 0),
            ],
        ]
        for row, nuclei in zip(rows, expected, strict=True):
            for cell, nucleus in zip(row, nuclei, strict=True):
                np.testing.assert_allclose(
                    cell.nucleus(plane=False), nucleus, rtol=1e-15, atol=0
                )
