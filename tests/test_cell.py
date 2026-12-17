import unittest
from itertools import pairwise, product
from math import pi
from random import Random

import numpy as np
from scipy.spatial.distance import euclidean, norm

from rhealpixdggs.cell import CELLS0, Cell, _ring_step_neighbors
from rhealpixdggs.dggs import (
    WGS84_003,
    WGS84_003_OGC,
    WGS84_003_RADIANS,
    RHEALPixDGGS,
)
from rhealpixdggs.ellipsoids import (
    WGS84_ASPHERE_RADIANS,
    WGS84_ELLIPSOID,
    WGS84_ELLIPSOID_RADIANS,
    Ellipsoid,
)
from rhealpixdggs.utils import _normalise_antimeridian_rings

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


# Relative error function.
def rel_err(get, expect):
    a = euclidean(get, expect)
    b = norm(expect)
    if b == 0:
        return a
    else:
        return a / b


class SCENZGridCELLTestCase(unittest.TestCase):
    def test_suid_from_index(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            # Test order='level'.
            # The suid with index 0 should be N.
            suid = (N,)
            get = Cell.suid_from_index(rdggs, 0, order="level")
            self.assertEqual(get, suid)

            # Should be correct on cell P1.
            suid = (P, 1)
            i = 25
            get = Cell.suid_from_index(rdggs, i, order="level")
            self.assertEqual(get, suid)

            # Test order='post'.
            # The suid with index 0 should be N00...0.
            suid = [N] + [0 for i in range(rdggs.max_resolution)]
            suid = tuple(suid)
            get = Cell.suid_from_index(rdggs, 0, order="post")
            self.assertEqual(get, suid)

            # Should be correct on cell P1.
            suid = (P, 1)

            def num(k):
                return WGS84_123.num_cells(res_1=k, subcells=True)

            i = 2 * num(0) + 1 * num(1) + num(1) - 1
            get = Cell.suid_from_index(rdggs, i, order="post")
            self.assertEqual(get, suid)

    def test_Cell_init(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            # Should set the rdggs, suid, and resolution attributes correctly.
            suid = (S, 0, 1, 2, 6, 3, 1)
            resolution = 6
            C = Cell(rdggs, suid)
            self.assertEqual(C.rdggs, rdggs)
            self.assertEqual(C.suid, suid)
            self.assertEqual(C.resolution, resolution)

            # Should not create invalid cells.
            suid = (P, rdggs.N_side**2)
            self.assertRaises(ValueError, Cell, rdggs, suid)

            # Should create cell P1.
            expect = (P, 1)
            i = 25
            get = Cell(rdggs, level_order_index=i).suid
            self.assertEqual(get, expect)

            expect = (P, 1)

            def num(k):
                # rdggs is stable across this loop iteration, and num() is
                # only called within it.
                return rdggs.num_cells(res_1=k, subcells=True)  # noqa: B023

            i = 2 * num(0) + 1 * num(1) + num(1) - 1
            get = Cell(rdggs, post_order_index=i).suid
            self.assertEqual(get, expect)

    def test_Cell_init_invalid_suid_raises(self):
        # Regression test for issue #54: these were all bare `assert`s,
        # which python -O silently compiles out, and which raised
        # AssertionError regardless of what actually went wrong. Each
        # should now raise a specific, conventional exception.
        rdggs = WGS84_123
        # Wrong type entirely.
        with self.assertRaises(TypeError):
            Cell(rdggs, suid="N0")
        with self.assertRaises(TypeError):
            Cell(rdggs, suid={"N", 0})
        # Right type (tuple/list), wrong length.
        with self.assertRaises(ValueError):
            Cell(rdggs, suid=())
        with self.assertRaises(ValueError):
            Cell(rdggs, suid=(N,) * (rdggs.max_resolution + 2))
        # suid[0] not a valid level-0 cell name.
        with self.assertRaises(ValueError):
            Cell(rdggs, suid=("X", 0))
        # A later digit out of range for this DGGS's N_side.
        with self.assertRaises(ValueError):
            Cell(rdggs, suid=(P, rdggs.N_side**2))

    def test_ring_groups_cells_by_nucleus_latitude(self):
        # ring() numbers the isolatitude rings 0 from the north pole. Cells
        # on a ring share their nucleus latitude, latitudes fall with the
        # ring number, and populations follow the cap/belt pattern for odd
        # and even n.
        grids = [
            (WGS84_003, 0),
            (WGS84_003_RADIANS, 1),
            (WGS84_003, 2),
            (WGS84_123, 2),
            (WGS84_122, 3),
        ]
        for rdggs, resolution in grids:
            n = rdggs.N_side**resolution
            q = -(-n // 2)
            latitudes: dict[int, set[float]] = {}
            counts: dict[int, int] = {}
            for cell in rdggs.grid(resolution):
                ring = cell.ring()
                lat = round(cell.nucleus(plane=False)[1], 9)
                latitudes.setdefault(ring, set()).add(lat)
                counts[ring] = counts.get(ring, 0) + 1
            self.assertEqual(sorted(latitudes), list(range(n + 2 * q)))
            self.assertTrue(all(len(s) == 1 for s in latitudes.values()))
            ordered = [latitudes[i].pop() for i in range(n + 2 * q)]
            self.assertEqual(ordered, sorted(ordered, reverse=True))
            if n % 2:
                cap = [1] + [8 * m for m in range(1, q)]
            else:
                cap = [8 * m + 4 for m in range(q)]
            self.assertEqual(
                [counts[i] for i in range(n + 2 * q)], cap + [4 * n] * n + cap[::-1]
            )

    def test_suid_rowcol(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            # Should work for resolution 0 cells.
            for suid in CELLS0:
                self.assertEqual(suid, Cell(rdggs, (suid,)).suid_rowcol()[0][0])
                self.assertEqual(suid, Cell(rdggs, (suid,)).suid_rowcol()[1][0])

            # Should work on an arbitrary cell.
            n = rdggs.N_side
            c = Cell(rdggs, (N, 1, 3, n**2 - 1, 2 * n))
            row, col = c.suid_rowcol()
            for i in range(1, c.resolution + 1):
                self.assertEqual(c.suid[i], n * row[i] + col[i])

    def test_eq(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            A = Cell(rdggs, (O, 1, 2, 3))
            AA = Cell(rdggs, (O, 1, 2, 3))
            B = Cell(rdggs, (N, 2, 8, 7, 5))
            self.assertTrue(A == AA)
            self.assertFalse(A == B)

    def test_ne(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            A = Cell(rdggs, (O, 1, 2, 3))
            AA = Cell(rdggs, (O, 1, 2, 3))
            B = Cell(rdggs, (N, 2, 8, 7, 5))
            self.assertFalse(A != AA)
            self.assertTrue(A != B)

    def test_lt(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            a = Cell(rdggs, (N, 7, 6, 8, 1))
            b = Cell(rdggs, (O, 1, 2, 3))
            c = Cell(rdggs, (O, 1, 2))
            self.assertTrue(a < b)
            self.assertTrue(a < c)
            self.assertFalse(a < a)  # noqa: PLR0124 -- tests < irreflexivity
            self.assertFalse(b < a)
            self.assertFalse(c < a)

    def test_le(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            a = Cell(rdggs, (N, 7, 6, 8, 1))
            b = Cell(rdggs, (O, 1, 2, 3))
            bb = Cell(rdggs, (O, 1, 2, 3))
            c = Cell(rdggs, (O, 1, 2))
            self.assertTrue(b <= bb)
            self.assertTrue(bb <= b)
            self.assertTrue(a <= b)
            self.assertTrue(a <= c)
            self.assertFalse(b <= a)
            self.assertFalse(c <= a)

    def test_le_N_side_ge_4(self):
        # Regression test for issue #71: __le__ used to lexicographically
        # compare a string rendering of the suid (comma-joined), which
        # breaks for N_side >= 4 once some digits become multi-character
        # (e.g. 10-15 for N_side=4): "9" > "1" as strings, so same-
        # resolution siblings (N, 9) and (N, 10) came out mis-ordered
        # despite 9 < 10 numerically. Compare the suid tuple itself
        # instead.
        rdggs = RHEALPixDGGS(N_side=4)
        c9 = Cell(rdggs, (N, 9))
        c10 = Cell(rdggs, (N, 10))
        self.assertTrue(c9 <= c10)
        self.assertFalse(c10 <= c9)
        self.assertTrue(c9 < c10)
        self.assertFalse(c10 < c9)

    def test_gt(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            a = Cell(rdggs, (N, 7, 6, 8, 1))
            b = Cell(rdggs, (O, 1, 2, 3))
            c = Cell(rdggs, (O, 1, 2))
            self.assertFalse(a > b)
            self.assertFalse(a > c)
            self.assertFalse(a > a)  # noqa: PLR0124 -- tests > irreflexivity
            self.assertTrue(b > a)
            self.assertTrue(c > a)

    def test_ge(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            a = Cell(rdggs, (N, 7, 6, 8, 1))
            b = Cell(rdggs, (O, 1, 2, 3))
            bb = Cell(rdggs, (O, 1, 2, 3))
            c = Cell(rdggs, (O, 1, 2))
            self.assertTrue(b >= bb)
            self.assertTrue(bb >= a)
            self.assertFalse(a >= b)
            self.assertFalse(a >= c)
            self.assertTrue(b >= a)
            self.assertTrue(c >= a)

    def test_index(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            # Empty cell should have index None
            empty = rdggs.cell()
            self.assertEqual(empty.index(order="level"), None)
            self.assertEqual(empty.index(order="post"), None)

            # Test order='level'.
            # A cell should have index one greater than its predecessor
            # at the same resolution.
            c = rdggs.cell((N, 2, 7, 4, 8))
            b = c.predecessor()
            self.assertEqual(c.index(order="level"), b.index(order="level") + 1)

            # It should invert suid_from_index().
            # A fixed index; originally drawn as
            # randint(0, rdggs.num_cells(0, rdggs.max_resolution) - 1).
            k = 3616048
            get = Cell(rdggs, Cell.suid_from_index(rdggs, k, order="level")).index(
                order="level"
            )
            self.assertEqual(get, k)

            # Test order='post'.
            # The cell N00...0 should have index 0.
            suid = [N] + [0] * rdggs.max_resolution
            a = Cell(rdggs, suid)
            self.assertEqual(a.index(order="post"), 0)

            # A cell should have index one greater than its last child.
            cc = list(c.subcells())[8]
            self.assertEqual(c.index(order="post"), cc.index(order="post") + 1)

            # It should invert suid_from_index().
            k = 3616048  # randint(0, M - 1)
            get = Cell(rdggs, Cell.suid_from_index(rdggs, k, order="post")).index(
                order="post"
            )
            self.assertEqual(get, k)

    def test_contains(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            # A cell should contain its nucleus, but not my test point p.
            # Assume that nucleus() and vertices() work.
            for suid in [[N, 3, 1], [P, 5, 7, 5, 1, 3], [S, 0]]:
                c = Cell(rdggs, suid)
                for plane in [True, False]:
                    nucleus = c.nucleus(plane=plane)
                    vertices = c.vertices(plane=plane)
                    p = (max([v[0] for v in vertices]) + 1, vertices[3][1])
                    self.assertTrue(c.contains(nucleus, plane=plane))
                    self.assertFalse(c.contains(p, plane=plane))

    def test_intersects_meridian(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            PI = rdggs.ellipsoid.pi()
            c = rdggs.cell([S, 4])
            self.assertTrue(c.intersects_meridian(-PI))
            self.assertTrue(c.intersects_meridian(-PI / 2))
            self.assertTrue(c.intersects_meridian(0))
            self.assertTrue(c.intersects_meridian(PI / 2))

            c = rdggs.cell([N, 6])
            self.assertTrue(c.intersects_meridian(-PI))
            self.assertTrue(c.intersects_meridian(-PI + 0.1))
            self.assertTrue(c.intersects_meridian(PI - 0.1))
            self.assertFalse(c.intersects_meridian(-PI / 2))
            self.assertFalse(c.intersects_meridian(0))
            self.assertFalse(c.intersects_meridian(PI / 2))

            c = rdggs.cell([P])
            self.assertFalse(c.intersects_meridian(-PI))
            self.assertTrue(c.intersects_meridian(-PI / 2))
            self.assertTrue(c.intersects_meridian(-PI / 2 + 0.1))
            self.assertTrue(c.intersects_meridian(0))
            self.assertFalse(c.intersects_meridian(0.1))
            self.assertFalse(c.intersects_meridian(PI / 2))

    def test_intersects_parallel(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            PI = rdggs.ellipsoid.pi()
            c = rdggs.cell([N])
            self.assertFalse(c.intersects_parallel(0.1))
            self.assertTrue(c.intersects_parallel(PI / 3))
            self.assertTrue(c.intersects_parallel(PI / 2))

            c = rdggs.cell([S])
            self.assertFalse(c.intersects_parallel(0.1))
            self.assertTrue(c.intersects_parallel(-PI / 3))
            self.assertTrue(c.intersects_parallel(-PI / 2))

            c = rdggs.cell([P])
            self.assertTrue(c.intersects_parallel(0))
            self.assertTrue(c.intersects_parallel(PI / 5))
            self.assertTrue(c.intersects_parallel(-PI / 5))
            self.assertFalse(c.intersects_parallel(PI / 3))
            self.assertFalse(c.intersects_parallel(-PI / 3))

    def test_successor(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            A = Cell(rdggs, (N, 8, 1))
            As0 = Cell(rdggs, (O,))
            As1 = Cell(rdggs, (O, 0))
            As2 = Cell(rdggs, (N, 8, 2))
            As3 = Cell(rdggs, (N, 8, 2, 0))
            self.assertTrue(A.successor(0) == As0)
            self.assertTrue(A.successor(1) == As1)
            self.assertTrue(A.successor(2) == As2)
            self.assertTrue(A.successor(3) == As3)
            A = Cell(rdggs, (S, 8, 8))
            self.assertTrue(A.successor(1) is None)

    def test_predecessor(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            A = Cell(rdggs, (O, 0, 1))
            Ap0 = Cell(rdggs, (N,))
            Ap1 = Cell(rdggs, (N, 8))
            Ap2 = Cell(rdggs, (O, 0, 0))
            Ap3 = Cell(rdggs, (O, 0, 1, 8))
            self.assertTrue(A.predecessor(0) == Ap0)
            self.assertTrue(A.predecessor(1) == Ap1)
            self.assertTrue(A.predecessor(2) == Ap2)
            self.assertTrue(A.predecessor(3) == Ap3)
            A = Cell(rdggs, (N, 0, 0))
            self.assertTrue(A.predecessor(1) is None)

    def test_subcell(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            C = Cell(rdggs, (S, 1, 2, 0))
            D = Cell(rdggs, (S, 1, 2, 0, 5))
            self.assertTrue(D.subcell(C))
            self.assertFalse(C.subcell(D))

    def test_subcell_N_side_ge_4(self):
        # Regression test for issue #71: subcell() used to compare a
        # string rendering of the suid (comma-joined) with startswith(),
        # which breaks for N_side >= 4 once some digits become
        # multi-character (e.g. 10-15 for N_side=4): "N,15" starts with
        # "N,1" as a string, incorrectly making (N, 15) look like a
        # subcell of (N, 1) even though they're same-resolution siblings,
        # not ancestor and descendant.
        rdggs = RHEALPixDGGS(N_side=4)
        a = Cell(rdggs, (N, 15))
        b = Cell(rdggs, (N, 1))
        self.assertFalse(a.subcell(b))
        self.assertFalse(b.subcell(a))
        # A genuine ancestor/descendant pair should still work.
        parent = Cell(rdggs, (N, 1))
        child = Cell(rdggs, (N, 1, 15))
        self.assertTrue(child.subcell(parent))
        self.assertFalse(parent.subcell(child))

    def test_subcells(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            l = 6
            C = Cell(rdggs, (S, 1, 0, 5, 7, 7, 3))
            s = list(C.subcells(l + 1))
            t = [Cell(rdggs, list(C.suid) + [i]) for i in range(9)]
            for i in range(9):
                self.assertTrue(s[i] == t[i])

    def test_subcells_beyond_max_resolution(self):
        rdggs = WGS84_123
        deepest = Cell(rdggs, [N] + [0] * rdggs.max_resolution)
        with self.assertRaisesRegex(ValueError, "max_resolution"):
            deepest.subcells()
        with self.assertRaisesRegex(ValueError, "max_resolution"):
            Cell(rdggs, (N,)).subcells(rdggs.max_resolution + 1)

    def test_num_edges(self):
        rdggs = WGS84_123
        expected = {"quad": 4, "skew_quad": 4, "dart": 3, "cap": 1}
        for resolution in range(3):
            for cell in rdggs.grid(resolution):
                self.assertEqual(cell.num_edges(), 4)
                self.assertEqual(
                    cell.num_edges(plane=False), expected[cell.ellipsoidal_shape]
                )

    def test_perimeter_plane(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            cell = Cell(rdggs, (S, 2, 3))
            self.assertEqual(cell.perimeter(), 4 * cell.width())

    def test_perimeter_ellipsoid(self):
        from rhealpixdggs.cell import _geod

        def parallel(E, lat, turn):
            # Length of the arc of the parallel at `lat` through `turn` radians.
            e2 = E.f * (2 - E.f)
            return E.a * np.cos(lat) / np.sqrt(1 - e2 * np.sin(lat) ** 2) * turn

        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            E = rdggs.ellipsoid
            rad = (lambda v: v) if E.radians else np.radians
            # A quad is two arcs of parallels and two equal arcs of meridians.
            for suid in [(P, 4), (Q, 0), (O, 3, 7), (R, 8, 0, 5)]:
                cell = Cell(rdggs, suid)
                nw, ne, se, _ = cell.vertices(plane=False)
                turn = abs(rad(ne[0]) - rad(nw[0]))
                meridian = _geod(E.a, E.f).inv(*ne, *se, radians=E.radians)[2]
                expected = (
                    parallel(E, rad(nw[1]), turn)
                    + parallel(E, rad(se[1]), turn)
                    + 2 * meridian
                )
                self.assertAlmostEqual(
                    cell.perimeter(plane=False) / expected, 1, delta=1e-13
                )
            # A cap is one whole parallel.
            for suid in [(N,), (S, 4), (N, 4, 4)]:
                cell = Cell(rdggs, suid)
                lat = rad(cell.vertices(plane=False)[0][1])
                self.assertAlmostEqual(
                    cell.perimeter(plane=False) / parallel(E, lat, 2 * pi),
                    1,
                    delta=1e-13,
                )
            # Darts and skew quads have no closed form: check convergence.
            for suid in [(N, 0), (N, 1), (S, 8), (S, 5, 2)]:
                cell = Cell(rdggs, suid)
                self.assertAlmostEqual(
                    cell.perimeter(plane=False) / cell.perimeter(plane=False, n=256),
                    1,
                    delta=1e-7,
                )
        with self.assertRaises(ValueError):
            Cell(WGS84_123, (P, 4)).perimeter(plane=False, n=7)

    def test_ul_vertex(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            # Should work for resolution 0 cells.
            for X in rdggs.grid(0):
                get = X.ul_vertex()
                expect = rdggs.ul_vertex[X.suid[0]]
                self.assertEqual(get, expect)

            for X in rdggs.grid(0):
                get = X.ul_vertex(plane=False)
                p = rdggs.ul_vertex[X.suid[0]]
                expect = rdggs.rhealpix(*p, inverse=True)
                self.assertEqual(get, expect)

            # Should work on children cells.
            a = Cell(rdggs, (S, 2, 3))
            l = a.resolution
            x, y = a.ul_vertex()
            w = rdggs.cell_width(l + 1)
            error = 1e-10  # Error tolerance.
            for i, j in product(list(range(3)), repeat=2):
                b = Cell(rdggs, list(a.suid) + [i + 3 * j])
                xx, yy = b.ul_vertex()
                xp, yp = (x + i * w, y - j * w)
                self.assertTrue(rel_err([xx, yy], [xp, yp]) < error)

            a = Cell(rdggs, (S, 2, 3))
            l = a.resolution
            x, y = a.ul_vertex()
            w = rdggs.cell_width(l + 1)
            error = rdggs.ellipsoid.R_A * 1e-15  # Error tolerance.
            for i, j in product(list(range(3)), repeat=2):
                b = Cell(rdggs, list(a.suid) + [i + 3 * j])
                xx, yy = b.ul_vertex(plane=False)
                xp, yp = rdggs.rhealpix(x + i * w, y - j * w, inverse=True)
                self.assertTrue(rel_err([xx, yy], [xp, yp]) < error)

    def test_boundary(self):
        # Regression test for the `n < 2` guard (was `n == 2`, a
        # comparison instead of an assignment, so it never actually
        # clamped n). Before the fix, boundary(n=1, plane=True) crashed
        # with ZeroDivisionError and boundary(n=0, plane=True) silently
        # returned an empty list instead of being clamped to n=2. See
        # issue #48.
        rdggs = RHEALPixDGGS()
        a = Cell(rdggs, [N, 2])
        self.assertEqual(a.ellipsoidal_shape, "dart")
        expect = a.boundary(n=2, plane=True)
        for n in (0, 1):
            self.assertEqual(a.boundary(n=n, plane=True), expect)

    def test_boundary_quad_cap_n_contract(self):
        # Regression test for the boundary(plane=False) short-circuit that
        # silently returned only 4 points for quad/cap cells regardless of
        # n, instead of the documented 4*n - 4. See issue #49.
        from numpy import allclose

        rdggs = RHEALPixDGGS()
        quad = Cell(rdggs, [P, 2])
        cap = Cell(rdggs, [N])
        for c in (quad, cap):
            for n in (2, 3, 5):
                b = c.boundary(n=n, plane=False)
                self.assertEqual(len(b), max(4 * n - 4, 4))
            # n=2 (the short-circuited case) must still agree with vertices().
            self.assertEqual(c.boundary(n=2, plane=False), c.vertices(plane=False))
            # ... unless the points are pushed into the interior.
            pushed = c.boundary(n=2, plane=False, interior=True)
            self.assertEqual(len(pushed), 4)
            planar = c.boundary(n=2, plane=True, interior=True)
            v = c.vertices(plane=True)
            i = v.index(c.nw_vertex(plane=True))
            planar = planar[i:] + planar[:i]
            for got, p in zip(pushed, planar, strict=True):
                want = rdggs.rhealpix(*p, inverse=True, region=c.region())
                self.assertTrue(allclose(got, want, rtol=0, atol=1e-12), (got, want))
            self.assertNotEqual(pushed, c.vertices(plane=False))

    def test_boundary_quad_direct(self):
        # Quad cells compute boundary(plane=False, n > 2) from the corners
        # and the west and north edges alone (issue #91). Reference: project
        # every planar boundary point, as the general algorithm does.
        from numpy import allclose

        shifted = RHEALPixDGGS(
            ellipsoid=Ellipsoid(
                a=6378137.0,
                b=6356752.314140356,
                e=0.0578063088401,
                f=0.003352810681182,
                lon_0=-131.25,
            )
        )
        for rdggs in (WGS84_003, WGS84_003_RADIANS, WGS84_123, shifted):
            for suid in [(P, 1), (O, 0, 8), (R, 5), (Q,), (P, 4, 4, 4)]:
                c = rdggs.cell(suid)
                self.assertEqual(c.ellipsoidal_shape, "quad")
                for n in (3, 4, 10):
                    for interior in (False, True):
                        got = c.boundary(n=n, plane=False, interior=interior)
                        planar = c.boundary(n=n, plane=True, interior=interior)
                        v = c.vertices(plane=True)
                        i = (n - 1) * v.index(c.nw_vertex(plane=True))
                        planar = planar[i:] + planar[:i]
                        expect = [
                            rdggs.rhealpix(*p, inverse=True, region=c.region())
                            for p in planar
                        ]
                        # boundary() applies the antimeridian edge-sign rule
                        # on top of the raw projection; so must the recipe
                        expect_lons = _normalise_antimeridian_rings(
                            np.array([e[0] for e in expect]),
                            radians=rdggs.ellipsoid.radians,
                        )
                        expect = list(
                            zip(expect_lons, (e[1] for e in expect), strict=True)
                        )
                        self.assertEqual(len(got), 4 * n - 4)
                        for g, e in zip(got, expect, strict=True):
                            self.assertTrue(
                                allclose(g, e, rtol=0, atol=1e-12),
                                msg=f"{c} n={n} interior={interior}: {g} != {e}",
                            )

        # With a shifted lon_0 a quad edge can straddle the antimeridian.
        c = shifted.cell((P, 1))
        corner_lons = [p[0] for p in c.vertices(plane=False)]
        self.assertGreater(max(corner_lons) - min(corner_lons), 180)
        n = 6
        north_edge = c.boundary(n=n, plane=False)[:n]
        steps = [(b[0] - a[0]) % 360 for a, b in pairwise(north_edge)]
        self.assertTrue(all(0 < step < 90 for step in steps), steps)
        self.assertTrue(all(-180 <= p[0] < 180 for p in north_edge))

        # Only the north and west edges are projected (2n - 1 points in one
        # call), and every returned coordinate is one of the projection's
        # outputs.
        outputs = []
        rdggs = WGS84_003
        inner = rdggs.rhealpix

        def recording(*a, **k):
            outputs.append(inner(*a, **k))
            return outputs[-1]

        rdggs.rhealpix = recording
        try:
            b = rdggs.cell((P, 4)).boundary(n=10, plane=False)
        finally:
            del rdggs.__dict__["rhealpix"]
        self.assertEqual(len(outputs), 1)
        lons = set(np.atleast_1d(outputs[0][0]).tolist())
        lats = set(np.atleast_1d(outputs[0][1]).tolist())
        self.assertEqual(len(lons) + len(lats), 2 * 10 - 1 + 1)  # x_west repeats
        self.assertEqual(np.size(outputs[0][0]), 2 * 10 - 1)
        self.assertTrue(all(p[0] in lons and p[1] in lats for p in b))
        self.assertTrue(all(isinstance(v, np.float64) for p in b for v in p))

    def test_boundary_quad_neighbors_share_points(self):
        # Adjacent quad cells' copies of their shared edge points are
        # identical floats, across a face boundary and vertically too. A
        # quad and its differently-shaped polar neighbour agree to
        # floating point.
        rdggs = WGS84_003
        n = 6
        for a, b in [
            ((P, 4), (P, 5)),
            ((P, 5), (Q, 3)),
            ((R, 2), (O, 0)),
            ((P, 1), (P, 4)),
            ((P, 3, 8), (P, 4, 6)),
        ]:
            ca, cb = rdggs.cell(a), rdggs.cell(b)
            self.assertIn(cb, ca.neighbors(plane=True).values())
            if a == (R, 2):
                # Across the antimeridian the shared edge is +180 in the
                # western ring and -180 in the eastern: compare latitudes.
                east = {lat for lon, lat in ca.boundary(n=n, plane=False) if lon == 180}
                west = {
                    lat for lon, lat in cb.boundary(n=n, plane=False) if lon == -180
                }
                self.assertEqual(len(east), n)
                self.assertEqual(east, west)
                continue
            shared = set(map(tuple, ca.boundary(n=n, plane=False))) & set(
                map(tuple, cb.boundary(n=n, plane=False))
            )
            self.assertEqual(len(shared), n, (a, b))
        quad, skew = rdggs.cell((P, 1)), rdggs.cell((N, 5))
        self.assertEqual(skew.ellipsoidal_shape, "skew_quad")
        bq = quad.boundary(n=n, plane=False)
        bs = skew.boundary(n=n, plane=False)
        close = [
            p
            for p in bq
            if any(abs(p[0] - q[0]) < 1e-9 and abs(p[1] - q[1]) < 1e-9 for q in bs)
        ]
        self.assertEqual(len(close), n)

    def test_nucleus(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            # Nuclei of children should be in correct position
            # relative to parent cell in rHEALPix projection.
            a = Cell(rdggs, (S, 7, 4, 1, 2, 1))  # Arbitrary cell.
            w = a.width()
            x, y = a.ul_vertex()
            error = 1e-10
            for row, col in product(list(range(3)), repeat=2):
                # Child cell in (row, column) position relative to a:
                b = Cell(rdggs, list(a.suid) + [3 * row + col])
                get = b.nucleus()
                expect = (x + w / 6 + (w / 3) * col, y - w / 6 - (w / 3) * row)
                self.assertTrue(rel_err(get, expect) < error)

    def test_rotate_entry(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            X = Cell(rdggs, (N,))
            # Should return correct values.
            s = []  # Function values.
            t = []  # Correct values.
            for q in range(4):
                s.append([X.rotate_entry(x, q) for x in range(9)])
            t.append([0, 1, 2, 3, 4, 5, 6, 7, 8])
            t.append([2, 5, 8, 1, 4, 7, 0, 3, 6])
            t.append([8, 7, 6, 5, 4, 3, 2, 1, 0])
            t.append([6, 3, 0, 7, 4, 1, 8, 5, 2])
            for q in range(4):
                self.assertEqual(s[q], t[q])

    def test_neighbor(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            # Plane test.
            c = Cell(rdggs, (N, 0))
            get = c.neighbor("left")
            expect = Cell(rdggs, (O, 0))
            self.assertEqual(get, expect)

            # Ellipsoid test.
            c = Cell(rdggs, (O, 0))
            get = c.neighbor("east", plane=False)
            expect = Cell(rdggs, (O, 1))
            self.assertEqual(get, expect)

            c = Cell(rdggs, (N, 6, 4))
            get = c.neighbor("south_west", plane=False)
            expect = Cell(rdggs, (N, 6, 3))
            self.assertEqual(get, expect)

            c = Cell(rdggs, (P, 2, 2))
            get = c.neighbor("north", plane=False)
            expect = Cell(rdggs, (N, 8, 8))
            self.assertEqual(get, expect)

    def test_neighbors(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            # Plane test.
            # Should work on resolution 1 cells with suids of the form s0
            get = []
            for s in CELLS0:
                nb = Cell(rdggs, [s] + [0]).neighbors()
                for d in ["up", "left", "down", "right"]:
                    get.append(nb[d])
            expect = [
                (Q, 2),
                (R, 0),
                (N, 3),
                (N, 1),
                (N, 6),
                (R, 2),
                (O, 3),
                (O, 1),
                (N, 8),
                (O, 2),
                (P, 3),
                (P, 1),
                (N, 2),
                (P, 2),
                (Q, 3),
                (Q, 1),
                (N, 0),
                (Q, 2),
                (R, 3),
                (R, 1),
                (O, 6),
                (R, 8),
                (S, 3),
                (S, 1),
            ]
            expect = [Cell(rdggs, s) for s in expect]
            for i in range(len(expect)):
                self.assertEqual(get[i], expect[i])

            # Ellipsoid test.
            # Quad.
            c = Cell(rdggs, (O, 0))
            get = c.neighbors(plane=False)
            expect = {}
            expect["north"] = Cell(rdggs, (N, 6))
            expect["south"] = Cell(rdggs, (O, 3))
            expect["west"] = Cell(rdggs, (R, 2))
            expect["east"] = Cell(rdggs, (O, 1))
            for k in list(get.keys()):
                self.assertEqual(get[k], expect[k])
            # Cap.
            c = Cell(rdggs, (S, 4))
            get = c.neighbors(plane=False)
            expect = {}
            expect["north_0"] = Cell(rdggs, (S, 1))
            expect["north_1"] = Cell(rdggs, (S, 5))
            expect["north_2"] = Cell(rdggs, (S, 7))
            expect["north_3"] = Cell(rdggs, (S, 3))
            for k in list(get.keys()):
                self.assertEqual(get[k], expect[k])
            # Dart.
            c = Cell(rdggs, (N, 6))
            get = c.neighbors(plane=False)
            expect = {}
            expect["west"] = Cell(rdggs, (N, 3))
            expect["east"] = Cell(rdggs, (N, 7))
            expect["south_west"] = Cell(rdggs, (R, 2))
            expect["south_east"] = Cell(rdggs, (O, 0))
            for k in list(get.keys()):
                self.assertEqual(get[k], expect[k])
            # Skew quad.
            c = Cell(rdggs, (N, 3))
            get = c.neighbors(plane=False)
            expect = {}
            expect["north"] = Cell(rdggs, (N, 4))
            expect["south"] = Cell(rdggs, (R, 1))
            expect["west"] = Cell(rdggs, (N, 0))
            expect["east"] = Cell(rdggs, (N, 6))
            for k in list(get.keys()):
                self.assertEqual(get[k], expect[k])

    def test_neighbors_does_not_mutate_ellipsoid(self):
        # Regression test for issue #53: neighbors() used to temporarily
        # reassign self.rdggs.ellipsoid.lon_0 (a singleton shared by every
        # Cell built from this rdggs) and restore it afterwards. Confirm
        # it's never touched at all, for both the dart and skew_quad
        # branches where the mutation used to happen.
        ellipsoid = Ellipsoid(a=WGS84_ELLIPSOID.a, f=WGS84_ELLIPSOID.f, lon_0=-131.25)
        rdggs = RHEALPixDGGS(ellipsoid=ellipsoid, N_side=3)
        before = ellipsoid.lon_0
        for suid in [(N, 6), (N, 3)]:  # dart, skew_quad
            c = Cell(rdggs, suid)
            self.assertIn(c.ellipsoidal_shape, ("dart", "skew_quad"))
            c.neighbors(plane=False)
            self.assertEqual(ellipsoid.lon_0, before)

    def test_neighbors_independent_of_lon_0(self):
        # Regression test for issue #53. neighbors() labels ("east",
        # "west", "north", "south", "south_east", etc.) are documented as
        # compass directions, which are physically meaningful and must
        # not depend on where the ellipsoid's prime meridian (lon_0) is
        # drawn. The previous try/finally-free mutation-based
        # implementation got this wrong specifically when lon_0 was near
        # +-180 degrees (confirmed by testing before this fix): the same
        # physical cell's "east" and "west" neighbors could come out
        # swapped depending on lon_0 alone, with the SUID grid and all
        # other inputs unchanged.
        dart_suid = (N, 6)
        skew_quad_suid = (N, 3)
        for suid in [dart_suid, skew_quad_suid]:
            results = []
            for lon_0 in (0, 47.9, -131.25, 179.5, -179.5, 180, -180):
                ellipsoid = Ellipsoid(
                    a=WGS84_ELLIPSOID.a, f=WGS84_ELLIPSOID.f, lon_0=lon_0
                )
                rdggs = RHEALPixDGGS(ellipsoid=ellipsoid, N_side=3)
                c = Cell(rdggs, suid)
                result = {k: v.suid for k, v in c.neighbors(plane=False).items()}
                results.append(result)
            for result in results[1:]:
                self.assertEqual(result, results[0])

    def test_neighbors_thread_safety(self):
        # neighbors() no longer mutates any shared state, so concurrent
        # calls against cells sharing the same rdggs/ellipsoid should be
        # safe and should all agree with the single-threaded result.
        # (Python's GIL means this isn't a guaranteed way to catch a
        # reintroduced race, but it's a real exercise of concurrent
        # access, and combined with test_neighbors_does_not_mutate_
        # ellipsoid -- which shows there's no shared state to race on in
        # the first place -- it's a reasonable belt-and-braces check.)
        import concurrent.futures

        rdggs = WGS84_003
        suids = [(N, 6), (N, 3), (O, 0), (S, 4), (Q, 2, 5)]
        cells = [Cell(rdggs, suid) for suid in suids]
        expected = [c.neighbors(plane=False) for c in cells]

        def compute(i):
            return cells[i].neighbors(plane=False)

        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
            futures = [pool.submit(compute, i % len(cells)) for i in range(200)]
            for i, future in enumerate(futures):
                result = future.result()
                self.assertEqual(result, expected[i % len(cells)])

    def test_diagonal_neighbor(self):
        rdggs = WGS84_003
        # Interior case: no face crossing.
        c = rdggs.cell((N, 4, 0))
        self.assertEqual(c.diagonal_neighbor("up_left"), rdggs.cell((N, 0, 8)))

        # Genuine cube corner: exactly 3 faces meet there (self plus its
        # up- and left-neighbors), so there's no distinct 4th diagonal
        # cell. Confirmed against real vertex geometry: N, Q, and R all
        # share this exact corner point, with no other cell reaching it.
        self.assertIsNone(rdggs.cell((N,)).diagonal_neighbor("up_left"))

        # Face-crossing case needing a rotation correction. This is the
        # case that plain composition of neighbor() calls gets wrong in
        # about a third of tested cases (self.neighbor('up').neighbor(
        # 'left') disagrees with self.neighbor('left').neighbor('up')
        # here): confirmed against real vertex geometry that ('N', 1, 0),
        # its up-neighbor, its left-neighbor, and this diagonal candidate
        # all meet at a single shared point.
        c = rdggs.cell((N, 1, 0))
        self.assertEqual(c.diagonal_neighbor("up_left"), rdggs.cell((Q, 2, 0)))

        # Invalid direction.
        with self.assertRaises(KeyError):
            c.diagonal_neighbor("north")

    def test_overlaps(self):
        # DE-9IM overlaps (interiors intersect, neither contains the other)
        # never holds between two cells of one hierarchy: they nest, touch
        # or are disjoint. The pre-0.9.0 meaning, containment either way,
        # is tested under contains_cell/within.
        rdggs = WGS84_003
        a = rdggs.cell((P, 0))
        descendant = rdggs.cell((P, 0, 3))
        self.assertFalse(a.overlaps(a))
        self.assertFalse(a.overlaps(descendant))
        self.assertFalse(descendant.overlaps(a))
        self.assertFalse(a.overlaps(rdggs.cell((P, 1))))  # edge neighbours
        self.assertFalse(a.overlaps(rdggs.cell((P, 4))))  # corner neighbours
        self.assertFalse(a.overlaps(rdggs.cell((P, 8))))  # disjoint
        # Regression test for issue #54: this was a bare `assert`, which
        # python -O silently compiles out, and which raised
        # AssertionError rather than a conventional exception.
        empty = rdggs.cell()
        with self.assertRaises(ValueError):
            empty.overlaps(a)
        with self.assertRaises(ValueError):
            a.overlaps(empty)
        other_rdggs = RHEALPixDGGS(N_side=4)
        with self.assertRaises(ValueError):
            a.overlaps(Cell(other_rdggs, (P, 0)))

    def test_equals(self):
        rdggs = WGS84_003
        a = rdggs.cell((P, 0))
        self.assertTrue(a.equals(rdggs.cell((P, 0))))
        self.assertFalse(a.equals(rdggs.cell((P, 1))))
        # Like every other predicate, equals() raises for cells of
        # different grids and for the empty cell; == keeps answering
        # False across grids, since __eq__ also compares rdggs.
        other_rdggs = RHEALPixDGGS(N_side=4)  # A genuinely different RHEALPixDGGS.
        foreign = Cell(other_rdggs, (P, 0))
        with self.assertRaises(ValueError):
            a.equals(foreign)
        self.assertFalse(a == foreign)
        with self.assertRaises(ValueError):
            rdggs.cell().equals(a)

    def test_contains_cell_and_within(self):
        rdggs = WGS84_003
        parent = rdggs.cell((P, 0))
        child = rdggs.cell((P, 0, 3))
        sibling = rdggs.cell((P, 1))

        self.assertTrue(parent.contains_cell(child))
        self.assertTrue(parent.contains_cell(parent))  # A cell contains itself.
        self.assertFalse(child.contains_cell(parent))
        self.assertFalse(parent.contains_cell(sibling))

        self.assertTrue(child.within(parent))
        self.assertTrue(parent.within(parent))
        self.assertFalse(parent.within(child))
        self.assertFalse(sibling.within(parent))

        # covers()/covered_by() are the same relations for cells; see
        # contains_cell()'s docstring for why.
        self.assertTrue(parent.covers(child))
        self.assertTrue(child.covered_by(parent))

        # The pre-0.9.0 meaning of overlaps(), containment either way, is
        # this composition (the migration given in CHANGES.rst).
        for a, b, nested in (
            (parent, child, True),
            (child, parent, True),
            (parent, parent, True),
            (parent, sibling, False),
        ):
            self.assertEqual(a.contains_cell(b) or a.within(b), nested)

        empty = rdggs.cell()
        with self.assertRaises(ValueError):
            empty.contains_cell(parent)
        other_rdggs = RHEALPixDGGS(N_side=4)  # A genuinely different RHEALPixDGGS.
        with self.assertRaises(ValueError):
            parent.contains_cell(Cell(other_rdggs, (P, 0)))

    def test_touches(self):
        rdggs = WGS84_003

        # Same-resolution edge-adjacent siblings.
        self.assertTrue(rdggs.cell((P, 0)).touches(rdggs.cell((P, 1))))
        # Same-resolution corner-adjacent (diagonal-only) siblings.
        self.assertTrue(rdggs.cell((P, 0)).touches(rdggs.cell((P, 4))))
        # Same-resolution siblings that are neither: too far apart.
        self.assertFalse(rdggs.cell((P, 0)).touches(rdggs.cell((P, 8))))
        # Ancestor/descendant: touching is impossible (interiors overlap).
        self.assertFalse(rdggs.cell((P,)).touches(rdggs.cell((P, 0))))
        # The same cell: not touches (that's equals).
        self.assertFalse(rdggs.cell((P, 0)).touches(rdggs.cell((P, 0))))

        # Cross-resolution "cousins": O (a whole resolution 0 face) sits
        # immediately left of P, so O's entire shared edge touches any
        # P-descendant that never strays from P's own left-hand column.
        self.assertTrue(rdggs.cell((O,)).touches(rdggs.cell((P, 3))))
        self.assertTrue(rdggs.cell((O,)).touches(rdggs.cell((P, 6))))
        # P0 isn't in that left-hand column, so no touch.
        self.assertFalse(rdggs.cell((O,)).touches(rdggs.cell((P, 1))))
        # Symmetric regardless of argument order.
        self.assertTrue(rdggs.cell((P, 3)).touches(rdggs.cell((O,))))

        # Cross-resolution cousin that starts on the shared edge (O2 is
        # in O's right-hand column, bordering P) but then strays from it
        # one level deeper (O2's own child 0 is back in its left column):
        # no longer touches.
        self.assertTrue(rdggs.cell((O, 2)).touches(rdggs.cell((P,))))
        self.assertFalse(rdggs.cell((O, 2, 0)).touches(rdggs.cell((P,))))

        empty = rdggs.cell()
        with self.assertRaises(ValueError):
            empty.touches(rdggs.cell((P, 0)))
        other_rdggs = RHEALPixDGGS(N_side=4)  # A genuinely different RHEALPixDGGS.
        with self.assertRaises(ValueError):
            rdggs.cell((P, 0)).touches(Cell(other_rdggs, (P, 1)))

    def test_disjoint(self):
        rdggs = WGS84_003
        # Opposite poles: nowhere near each other.
        self.assertTrue(rdggs.cell((N, 0)).disjoint(rdggs.cell((S, 0))))
        # Edge-adjacent siblings: touching, so not disjoint.
        self.assertFalse(rdggs.cell((P, 0)).disjoint(rdggs.cell((P, 1))))
        # Ancestor/descendant: sharing interior, so not disjoint.
        self.assertFalse(rdggs.cell((P,)).disjoint(rdggs.cell((P, 0))))
        # Same-face siblings far enough apart to neither touch nor nest.
        self.assertTrue(rdggs.cell((P, 0)).disjoint(rdggs.cell((P, 8))))

    def test_intersects(self):
        rdggs = WGS84_003
        # Edge neighbours, corner neighbours, nested, cross-resolution
        # cousins: all share at least a point.
        self.assertTrue(rdggs.cell((P, 0)).intersects(rdggs.cell((P, 1))))
        self.assertTrue(rdggs.cell((P, 0)).intersects(rdggs.cell((P, 4))))
        self.assertTrue(rdggs.cell((P,)).intersects(rdggs.cell((P, 0))))
        self.assertTrue(rdggs.cell((O,)).intersects(rdggs.cell((P, 3))))
        self.assertFalse(rdggs.cell((P, 0)).intersects(rdggs.cell((P, 8))))
        self.assertFalse(rdggs.cell((N, 0)).intersects(rdggs.cell((S, 0))))
        self.assertFalse(rdggs.cell((P,)).intersects(rdggs.cell((R,))))
        # The negation of disjoint, over every pair of two faces' children.
        cells = [rdggs.cell((f, d)) for f in (P, Q) for d in range(9)]
        for a in cells:
            for b in cells:
                self.assertEqual(a.intersects(b), not a.disjoint(b))
        with self.assertRaises(ValueError):
            rdggs.cell().intersects(rdggs.cell((P, 0)))
        with self.assertRaises(ValueError):
            rdggs.cell((P, 0)).intersects(Cell(RHEALPixDGGS(N_side=4), (P, 0)))

    def test_crosses(self):
        rdggs = WGS84_003
        for a, b in (((P,), (P, 0)), ((P, 0), (P, 1)), ((P, 0), (P, 8))):
            self.assertFalse(rdggs.cell(a).crosses(rdggs.cell(b)))
        with self.assertRaises(ValueError):
            rdggs.cell().crosses(rdggs.cell((P, 0)))
        with self.assertRaises(ValueError):
            rdggs.cell((P, 0)).crosses(Cell(RHEALPixDGGS(N_side=4), (P, 0)))

    def test_distance_plane(self):
        import shapely

        rdggs = WGS84_003
        p0, p1, p2, p4, p8 = (rdggs.cell((P, d)) for d in (0, 1, 2, 4, 8))
        w = p0.width()
        self.assertEqual(p0.distance(p2), w)
        self.assertAlmostEqual(p0.distance(p8), w * 2**0.5, delta=1e-6)
        # Touching (edge, corner) and nested cells are at distance 0.
        self.assertEqual(p0.distance(p1), 0.0)
        self.assertEqual(p0.distance(p4), 0.0)
        self.assertEqual(rdggs.cell((P,)).distance(p0), 0.0)
        self.assertEqual(p0.distance(p0), 0.0)
        # Against shapely on the planar squares, including other faces.
        for a, b in (
            ((P, 0), (P, 2)),
            ((P, 0), (P, 8)),
            ((P, 0), (Q, 5)),
            ((N, 0), (O, 8)),
            ((P, 0, 4), (P, 8)),
        ):
            ca, cb = rdggs.cell(a), rdggs.cell(b)
            boxes = [
                shapely.box(x0, y0, x1, y1)
                for (x0, x1), (y0, y1) in (ca.xy_range(), cb.xy_range())
            ]
            self.assertAlmostEqual(
                ca.distance(cb), boxes[0].distance(boxes[1]), delta=1e-6
            )
            self.assertEqual(ca.distance(cb), cb.distance(ca))
        self.assertIsInstance(p0.distance(p2), float)
        with self.assertRaises(ValueError):
            rdggs.cell().distance(p0)
        with self.assertRaises(ValueError):
            p0.distance(Cell(RHEALPixDGGS(N_side=4), (P, 0)))

    def test_distance_ellipsoid(self):
        import pyproj

        rdggs = WGS84_003
        E = rdggs.ellipsoid
        geod = pyproj.Geod(a=E.a, f=E.f)
        p0, p2, p6 = (rdggs.cell((P, d)) for d in (0, 2, 6))
        # P0 and P2 are closest at their north-east and north-west corners,
        # which sit on the same parallel: an independent Geod computation.
        ne = p0.vertices(plane=False)[1]
        nw = p2.vertices(plane=False)[0]
        expect = geod.inv(ne[0], ne[1], nw[0], nw[1])[2]
        got = p0.distance(p2, plane=False)
        self.assertAlmostEqual(got, expect, delta=1e-6 * expect)
        # P0 and P6 are separated by P3: the gap is a meridian arc between
        # P0's south edge and P6's north edge, the same along any meridian.
        south = p0.vertices(plane=False)[2]
        north = p6.vertices(plane=False)[1]
        expect = geod.inv(south[0], south[1], south[0], north[1])[2]
        got = p0.distance(p6, plane=False)
        self.assertAlmostEqual(got, expect, delta=1e-6 * expect)
        # Symmetric, and the sampling count only affects the coarse stage.
        self.assertAlmostEqual(
            p0.distance(p2, plane=False), p2.distance(p0, plane=False), delta=1e-6
        )
        self.assertAlmostEqual(
            p0.distance(p2, plane=False, n=4),
            p0.distance(p2, plane=False, n=12),
            delta=1e-6 * got,
        )
        # Nested and touching pairs, including across faces and at a cube
        # corner, are at distance 0 exactly.
        for a, b in (((O,), (P, 3)), ((N,), (N, 4)), ((N, 0), (Q, 2)), ((P,), (P, 0))):
            self.assertEqual(rdggs.cell(a).distance(rdggs.cell(b), plane=False), 0.0)
        # Cells near each other across the antimeridian seam: O3 and R4 are
        # one cell apart on the ellipsoid but at opposite ends of the plane.
        # (O3 and R5 touch across the seam, so both forms give 0.)
        o3, r4, r5 = rdggs.cell((O, 3)), rdggs.cell((R, 4)), rdggs.cell((R, 5))
        self.assertEqual(o3.distance(r5, plane=False), 0.0)
        self.assertEqual(o3.distance(r5), 0.0)
        self.assertLess(o3.distance(r4, plane=False), 4e6)
        self.assertGreater(o3.distance(r4), 1e7)
        # A pair of darts in opposite caps: the nearest points are the
        # corners on the cap boundaries facing each other, N0's at
        # longitude 120 and S0's at 150 (dart vertices are not in planar
        # corner order, so pick them by longitude).
        n0, s0 = rdggs.cell((N, 0)), rdggs.cell((S, 0))
        se = max(n0.vertices(plane=False, trim_dart=True), key=lambda v: v[0])
        nw = max(s0.vertices(plane=False, trim_dart=True), key=lambda v: v[0])
        self.assertEqual((round(se[0]), round(nw[0])), (120, 150))
        expect = geod.inv(se[0], se[1], nw[0], nw[1])[2]
        got = n0.distance(s0, plane=False)
        self.assertAlmostEqual(got, expect, delta=1e-6 * expect)

    def test_distance_sphere_and_radians(self):
        from math import asin

        from rhealpixdggs.dggs import UNIT_003

        # On the unit sphere the caps N and S are separated by the belt:
        # the gap is the arc between latitudes +-arcsin(2/3).
        d = UNIT_003.cell((N,)).distance(UNIT_003.cell((S,)), plane=False)
        self.assertAlmostEqual(d, 2 * asin(2 / 3), delta=1e-9)
        # A radians grid gives the same metres as its degrees twin.
        a = WGS84_003.cell((P, 0)).distance(WGS84_003.cell((P, 2)), plane=False)
        b = WGS84_003_RADIANS.cell((P, 0)).distance(
            WGS84_003_RADIANS.cell((P, 2)), plane=False
        )
        self.assertAlmostEqual(a, b, delta=1e-6 * a)

    def test_within_distance(self):
        rdggs = WGS84_003
        p0, p2 = rdggs.cell((P, 0)), rdggs.cell((P, 2))
        w = p0.width()
        # Strict inequality, as the standard defines it.
        self.assertFalse(p0.within_distance(p2, w))
        self.assertTrue(p0.within_distance(p2, w * 1.001))
        self.assertTrue(p0.within_distance(rdggs.cell((P, 1)), 1e-9))
        geodesic = p0.distance(p2, plane=False)
        self.assertTrue(p0.within_distance(p2, geodesic * 1.001, plane=False))
        self.assertFalse(p0.within_distance(p2, geodesic * 0.999, plane=False))

    def test_relative_position(self):
        from rhealpixdggs.cell import RelativePosition as RP

        rdggs = WGS84_003
        p = rdggs.cell((P,))
        p0, p1, p2, p3, p4 = (rdggs.cell((P, d)) for d in (0, 1, 2, 3, 4))
        # Along planar x (west to east in the equatorial belt).
        self.assertEqual(p0.relative_position(p2), RP.BEFORE)
        self.assertEqual(p2.relative_position(p0), RP.AFTER)
        self.assertEqual(p0.relative_position(p1), RP.MEETS)
        self.assertEqual(p1.relative_position(p0), RP.MET_BY)
        self.assertEqual(p0.relative_position(p), RP.STARTS)
        self.assertEqual(p.relative_position(p0), RP.STARTED_BY)
        self.assertEqual(p1.relative_position(p), RP.DURING)
        self.assertEqual(p.relative_position(p1), RP.CONTAINS)
        self.assertEqual(p2.relative_position(p), RP.FINISHES)
        self.assertEqual(p.relative_position(p2), RP.FINISHED_BY)
        self.assertEqual(p0.relative_position(p3), RP.EQUALS)
        self.assertEqual(p0.relative_position(p0), RP.EQUALS)
        self.assertEqual(rdggs.cell((O,)).relative_position(p), RP.MEETS)
        # Along planar y (south to north in the belt): P3 sits below P0.
        self.assertEqual(p3.relative_position(p0, direction=(0, 1)), RP.MEETS)
        self.assertEqual(p0.relative_position(p3, direction=(0, 1)), RP.MET_BY)
        self.assertEqual(p0.relative_position(p1, direction=(0, 1)), RP.EQUALS)
        # Along a diagonal, partial overlap becomes possible.
        self.assertEqual(p0.relative_position(p1, direction=(1, 1)), RP.OVERLAPS)
        self.assertEqual(p1.relative_position(p0, direction=(1, 1)), RP.OVERLAPPED_BY)
        self.assertEqual(p0.relative_position(p4, direction=(1, 1)), RP.EQUALS)
        self.assertEqual(p0.relative_position(p4, direction=(1, -1)), RP.MEETS)
        # Every relation has its inverse when the arguments are swapped.
        inverse = {
            RP.BEFORE: RP.AFTER,
            RP.MEETS: RP.MET_BY,
            RP.OVERLAPS: RP.OVERLAPPED_BY,
            RP.STARTS: RP.STARTED_BY,
            RP.DURING: RP.CONTAINS,
            RP.FINISHES: RP.FINISHED_BY,
            RP.EQUALS: RP.EQUALS,
        }
        inverse.update({v: k for k, v in list(inverse.items())})
        children = [p] + [rdggs.cell((P, d)) for d in range(9)]
        for direction in ((1, 0), (0, 1), (1, 1), (2, -1)):
            for a in children:
                for b in children:
                    ab = a.relative_position(b, direction=direction)
                    ba = b.relative_position(a, direction=direction)
                    self.assertEqual(inverse[ab], ba)
                    self.assertNotIn(ab, (RP.IN, RP.DISJOINT))
        # The two groupings.
        self.assertEqual(
            {m for m in RP if m.is_in}, {RP.STARTS, RP.DURING, RP.FINISHES}
        )
        self.assertEqual({m for m in RP if m.is_disjoint}, {RP.BEFORE, RP.AFTER})
        self.assertEqual(len(RP), 15)
        self.assertEqual(RP.MET_BY.value, "MetBy")
        with self.assertRaises(ValueError):
            p0.relative_position(p1, direction=(0, 0))
        with self.assertRaises(ValueError):
            p0.relative_position(Cell(RHEALPixDGGS(N_side=4), (P, 0)))

    def test_relate_position(self):
        from rhealpixdggs.cell import RelativePosition as RP

        rdggs = WGS84_003
        p = rdggs.cell((P,))
        p0, p1, p2 = (rdggs.cell((P, d)) for d in (0, 1, 2))
        self.assertTrue(p0.relate_position(p2, RP.BEFORE))
        self.assertFalse(p0.relate_position(p2, RP.AFTER))
        self.assertTrue(p0.relate_position(p2, RP.DISJOINT))
        self.assertFalse(p0.relate_position(p1, RP.DISJOINT))
        self.assertTrue(p1.relate_position(p, RP.IN))
        self.assertTrue(p0.relate_position(p, RP.IN))
        self.assertFalse(p.relate_position(p1, RP.IN))
        p3 = rdggs.cell((P, 3))
        self.assertTrue(p0.relate_position(p3, RP.EQUALS))
        self.assertTrue(p3.relate_position(p0, RP.MEETS, direction=(0, 1)))

    def test_relate(self):
        import shapely

        rdggs = WGS84_003
        p = rdggs.cell((P,))
        p0, p1, p4, p8 = (rdggs.cell((P, d)) for d in (0, 1, 4, 8))
        pairs = {
            "equal": (p0, p0),
            "contains, child on the boundary": (p, p0),
            "contains, interior child": (p, p4),
            "within, on the boundary": (p0, p),
            "within, interior": (p4, p),
            "touch along an edge": (p0, p1),
            "touch at a corner": (p0, p4),
            "disjoint": (p0, p8),
        }
        for label, (a, b) in pairs.items():
            boxes = [
                shapely.box(x0, y0, x1, y1)
                for (x0, x1), (y0, y1) in (a.xy_range(), b.xy_range())
            ]
            expect = shapely.relate(boxes[0], boxes[1])
            self.assertTrue(a.relate(b, expect), label)
            self.assertEqual(a._de9im(b), expect, label)
        # Mask semantics: T is any dimension, F is empty, * is anything,
        # a digit is that dimension exactly.
        self.assertTrue(p0.relate(p1, "FF*F1****"))
        self.assertFalse(p0.relate(p4, "FF*F1****"))
        self.assertTrue(p0.relate(p4, "FF*F0****"))
        self.assertTrue(p.relate(p0, "T*****FF*"))
        self.assertFalse(p0.relate(p8, "T********"))
        # Equivalences with the named predicates over two faces' children
        # and their parents.
        cells = [rdggs.cell((f,)) for f in (P, Q)]
        cells += [rdggs.cell((f, d)) for f in (P, Q) for d in range(9)]
        for a in cells:
            for b in cells:
                intersects = any(
                    a.relate(b, m)
                    for m in ("T********", "*T*******", "***T*****", "****T****")
                )
                self.assertEqual(intersects, a.intersects(b))
                self.assertEqual(a.relate(b, "FF*FF****"), a.disjoint(b))
                touches = any(
                    a.relate(b, m) for m in ("FT*******", "F**T*****", "F***T****")
                )
                self.assertEqual(touches, a.touches(b))
                self.assertEqual(a.relate(b, "T*F**F***"), a.within(b))
                self.assertEqual(a.relate(b, "T*****FF*"), a.contains_cell(b))
                self.assertEqual(a.relate(b, "T*F**FFF*"), a.equals(b))
        for bad in ("", "T" * 8, "T" * 10, "TFX******"):
            with self.assertRaises(ValueError):
                p0.relate(p1, bad)
        with self.assertRaises(ValueError):
            p0.relate(Cell(RHEALPixDGGS(N_side=4), (P, 0)), "T********")

    def test_centroid_is_the_direct_position_inside_its_cell(self):
        # OGC Topic 21 A.27: the direct position of an equal-area cell is
        # its centroid, and the test requires it to lie on the cell. Every
        # ellipsoidal shape at two resolutions, on two grids, and the
        # wrapper reports the same point.
        from rhealpixdggs.rhp_wrappers import rhp_to_geo

        for rdggs in (WGS84_003, WGS84_122):
            # One cell of each shape at each resolution where it occurs: a
            # grid with even N_side has no cell centred on the pole, hence
            # no caps, and no skew quads at resolution 1.
            samples = {}
            for resolution in (1, 2):
                for cell in rdggs.grid(resolution):
                    samples.setdefault((resolution, cell.ellipsoidal_shape), cell)
            shapes = {"quad", "dart", "skew_quad"}
            if rdggs.N_side % 2:
                shapes.add("cap")
            self.assertEqual({shape for _, shape in samples}, shapes)
            for cell in samples.values():
                centroid = cell.centroid(plane=False)
                self.assertTrue(cell.contains(centroid, plane=False), str(cell))
                self.assertEqual(
                    rhp_to_geo(str(cell), geo_json=True, plane=False, dggs=rdggs),
                    (float(centroid[0]), float(centroid[1])),
                )

    def test_area(self):
        rdggs = WGS84_003
        for resolution in (0, 1, 3):
            c = rdggs.cell((P,) + (0,) * resolution)
            # Planar cells are squares of side width().
            self.assertEqual(c.area(plane=True), c.width() ** 2)
            # Must agree with the DGGS-level formula it delegates to.
            self.assertEqual(
                c.area(plane=False), rdggs.cell_area(resolution, plane=False)
            )
            # Independent check: the grid is an equal-area partition of the
            # ellipsoid, so the 6 * N_side**(2r) ellipsoidal cells at any
            # resolution must sum to the surface area of the ellipsoid's
            # authalic sphere, 4*pi*R_A**2.
            total = 6 * rdggs.N_side ** (2 * resolution) * c.area(plane=False)
            sphere = 4 * pi * rdggs.ellipsoid.R_A**2
            self.assertAlmostEqual(total / sphere, 1, places=12)

    def test_region_overlaps(self):
        # DE-9IM overlaps between a cell and the union of a set of cells:
        # the set shares interior with the cell, does not cover it, and is
        # not covered by it. Only a set that partially tiles the cell and
        # also extends outside it qualifies.
        rdggs = WGS84_003
        a = rdggs.cell((P, 0))
        descendant = rdggs.cell((P, 0, 3))
        sibling = rdggs.cell((P, 1))
        far = rdggs.cell((S, 8))
        children = list(a.subcells())
        self.assertEqual(len(children), 9)

        self.assertTrue(a.region_overlaps([far, descendant]))
        self.assertTrue(a.region_overlaps([descendant, sibling]))
        self.assertTrue(a.region_overlaps(children[:8] + [far]))
        # Nested duplicates inside the cell still do not tile it.
        self.assertTrue(a.region_overlaps([descendant, rdggs.cell((P, 0, 3, 1)), far]))

        # The set covers the cell: within/equals, not overlaps.
        self.assertFalse(a.region_overlaps([a]))
        self.assertFalse(a.region_overlaps([a, far]))
        self.assertFalse(a.region_overlaps([rdggs.cell((P,)), far]))
        self.assertFalse(a.region_overlaps(children + [far]))
        grandchildren = [g for c in children for g in c.subcells()]
        self.assertEqual(len(grandchildren), 81)
        self.assertFalse(a.region_overlaps(grandchildren + [far]))
        # Mixed depths that tile: one child expanded into its children.
        mixed = children[1:] + list(children[0].subcells()) + [far]
        self.assertFalse(a.region_overlaps(mixed))
        # Duplicates and nested duplicates of a tiling still tile.
        self.assertFalse(a.region_overlaps(children + [descendant, far, far]))

        # The cell covers the set: contains, not overlaps.
        self.assertFalse(a.region_overlaps([descendant]))
        self.assertFalse(a.region_overlaps(children[:8]))
        # No shared interior: disjoint or touching.
        self.assertFalse(a.region_overlaps([sibling, far]))
        self.assertFalse(a.region_overlaps([]))

        empty = rdggs.cell()
        with self.assertRaises(ValueError):
            empty.region_overlaps([a])
        with self.assertRaises(ValueError):
            a.region_overlaps([far, empty])
        other_rdggs = RHEALPixDGGS(N_side=4)
        with self.assertRaises(ValueError):
            a.region_overlaps([Cell(other_rdggs, (P, 0))])

    def test_region(self):
        for rdggs in [WGS84_003, WGS84_003_RADIANS]:
            c = rdggs.cell((P, 0))
            self.assertEqual(c.region(), "equatorial")
            c = rdggs.cell((S, 7, 8))
            self.assertEqual(c.region(), "south_polar")
            c = rdggs.cell((N, 7, 8))
            self.assertEqual(c.region(), "north_polar")

    def test_ellipsoidal_shape(self):
        for rdggs in [WGS84_123, WGS84_123_RADIANS]:
            for s in CELLS0[1:5]:
                X = rdggs.cell([s])
                self.assertEqual(X.ellipsoidal_shape, "quad")
            for s in [CELLS0[0], CELLS0[5]]:
                for t in [[], [4], [4, 4]]:
                    u = [s] + t
                    X = rdggs.cell(u)
                    self.assertEqual(X.ellipsoidal_shape, "cap")
                for t in [[4, 0, 8], [0], [4, 4, 4, 4, 6], [2, 4]]:
                    u = [s] + t
                    X = rdggs.cell(u)
                    self.assertEqual(X.ellipsoidal_shape, "dart")
                for t in [[4, 1, 8], [1], [4, 6, 5], [2, 3]]:
                    u = [s] + t
                    X = rdggs.cell(u)
                    self.assertEqual(X.ellipsoidal_shape, "skew_quad")
        rdggs = WGS84_122
        cell_n = rdggs.cell((CELLS0[0],))
        cell_s = rdggs.cell((CELLS0[5],))
        self.assertEqual(cell_n.ellipsoidal_shape, "cap")
        self.assertEqual(cell_s.ellipsoidal_shape, "cap")

    @staticmethod
    def monte_carlo_mean_lon_lat(cell, n=4000, seed=20260811):
        """
        Estimate the mean longitude-latitude of ellipsoidal cell `cell` --
        i.e. its centroid, by the definition centroid() implements -- by
        sampling `n` points uniformly at random from the planar cell and
        projecting them onto the ellipsoid. The projection is equal-area,
        so planar-uniform samples are uniform on the ellipsoidal cell, and
        their sample mean estimates the centroid with standard error
        (sample standard deviation)/sqrt(n), independently of the
        integration centroid() itself performs. The seed is fixed so the
        estimate (and hence the test outcome) is deterministic.

        Longitudes are handled relative to the cell's nucleus meridian and
        wrapped, so a cell straddling the +-180 degree antimeridian
        doesn't produce a meaningless raw average. Returns
        (mean_lon, mean_lat, standard_error_lon, standard_error_lat).
        """
        from random import Random
        from statistics import fmean, stdev

        from rhealpixdggs.utils import wrap_longitude

        rng = Random(seed)
        rdggs = cell.rdggs
        nucleus_lon = cell.nucleus(plane=False)[0]
        ul = cell.ul_vertex()
        w = cell.width()
        lons, lats = [], []
        for _ in range(n):
            x = rng.uniform(ul[0], ul[0] + w)
            y = rng.uniform(ul[1] - w, ul[1])
            lon, lat = rdggs.rhealpix(x, y, inverse=True)
            lons.append(wrap_longitude(lon - nucleus_lon, radians=False))
            lats.append(lat)
        mean_lon = wrap_longitude(fmean(lons) + nucleus_lon, radians=False)
        return (
            mean_lon,
            fmean(lats),
            stdev(lons) / n**0.5,
            stdev(lats) / n**0.5,
        )

    def test_centroid(self):
        rdggs = WGS84_003
        # The centroid of a planar cell is its nucleus, whatever the
        # cell's ellipsoidal shape.
        for suid in [(Q, 7), (S, 2, 2), (N,), (N, 6), (N, 7)]:
            X = rdggs.cell(suid)
            self.assertEqual(X.centroid(plane=True), X.nucleus(plane=True))

        # The centroid of an ellipsoidal cap cell is its nucleus (the
        # pole), by symmetry.
        for suid in [(N, 4), (S,)]:
            X = rdggs.cell(suid)
            self.assertEqual(X.centroid(plane=False), X.nucleus(plane=False))

        # For the ellipsoidal shapes whose centroid is computed by
        # numerical integration -- dart and skew_quad -- check both
        # coordinates against an independent fixed-seed Monte Carlo
        # estimate, within 6 standard errors (a bound the estimate has
        # essentially no chance of missing unless the integration itself
        # is wrong). The dart cell at longitude -180 also exercises the
        # antimeridian-straddling case.
        from rhealpixdggs.utils import wrap_longitude

        for suid in [(N, 6), (S, 2, 4), (N, 7), (N, 7, 3)]:
            X = rdggs.cell(suid)
            self.assertIn(X.ellipsoidal_shape, ("dart", "skew_quad"))
            lon, lat = X.centroid(plane=False)
            mc_lon, mc_lat, se_lon, se_lat = self.monte_carlo_mean_lon_lat(X)
            lon_gap = abs(wrap_longitude(lon - mc_lon, radians=False))
            self.assertLess(lon_gap, 6 * se_lon, msg=str(suid))
            self.assertLess(abs(lat - mc_lat), 6 * se_lat, msg=str(suid))

    def test_centroid_quad(self):
        # Regression test for issue #75: the centroid latitude of an
        # ellipsoidal quad cell is the area-weighted mean latitude over
        # the cell, NOT the midpoint of its two edge latitudes -- latitude
        # is a nonlinear function of planar y, so the two differ, by up to
        # ~0.63 degrees for resolution 1 quads (the midpoint is what
        # centroid() used to return, following an erratum in the founding
        # paper's summary table that contradicts the paper's own integral
        # definition of the centroid).
        from scipy import integrate

        from rhealpixdggs.utils import wrap_longitude

        rdggs = WGS84_003
        for suid in [(Q, 7), (O, 0), (P, 3, 1), (Q, 4)]:
            X = rdggs.cell(suid)
            self.assertEqual(X.ellipsoidal_shape, "quad")
            lon, lat = X.centroid(plane=False)

            # The centroid longitude is the nucleus longitude (meridians
            # are equally spaced in planar x, so mean == midpoint there).
            self.assertEqual(lon, X.nucleus(plane=False)[0])

            # Deterministic ground truth for the latitude: adaptive
            # quadrature of the mean-latitude integral, evaluated along
            # the cell's left edge x (latitude is independent of x on a
            # quad, and adaptive quadrature at a different abscissa is an
            # implementation-independent path from centroid()'s own
            # fixed-order rule at the nucleus meridian).
            pv = X.vertices(plane=True)
            x1 = min(v[0] for v in pv)
            y1 = min(v[1] for v in pv)
            y2 = max(v[1] for v in pv)

            def phi(y):
                # rdggs and x1 are stable across this loop iteration, and
                # phi() is only integrated within it.
                return rdggs.rhealpix(x1, y, inverse=True)[1]  # noqa: B023

            expected_lat = (
                integrate.quad(phi, y1, y2, epsabs=1e-5, epsrel=1e-10)[0]
            ) / (y2 - y1)
            self.assertAlmostEqual(lat, expected_lat, places=9, msg=str(suid))

            # And explicitly: NOT the edge-latitude midpoint, except for
            # cells symmetric about the equator, where the two coincide.
            midpoint = (phi(y1) + phi(y2)) / 2
            if abs(midpoint) > 1e-12:
                self.assertNotAlmostEqual(lat, midpoint, places=3, msg=str(suid))

        # Fully independent statistical check for the deepest-affected
        # case: a fixed-seed Monte Carlo mean with enough samples that its
        # 6-standard-error bound (~0.35 degrees) is tighter than the
        # ~0.63 degree error this test guards against.
        X = rdggs.cell((Q, 7))
        lon, lat = X.centroid(plane=False)
        mc_lon, mc_lat, se_lon, se_lat = self.monte_carlo_mean_lon_lat(X, n=20000)
        self.assertLess(abs(wrap_longitude(lon - mc_lon, radians=False)), 6 * se_lon)
        self.assertLess(abs(lat - mc_lat), 6 * se_lat)

    def test_centroid_polar_against_adaptive_quadrature(self):
        # centroid() integrates dart and skew quad cells with a fixed
        # Gauss-Legendre product rule. Deterministic ground truth: adaptive
        # quadrature of the same integrals over the same planar square,
        # which is smooth within one polar triangle. A skew quad lies in
        # one triangle, so its square integrates directly; a dart straddles
        # a diagonal of its polar square, where the projection has a kink,
        # so its square is integrated as the two triangles on either side
        # (a different split from centroid()'s Duffy map).
        rdggs = WGS84_003
        for suid in [(N, 7), (N, 1, 5), (S, 3, 3, 3), (N, 6), (N, 0, 0), (S, 2, 4)]:
            self._check_polar_centroid(rdggs.cell(suid))

    def _check_polar_centroid(self, X):
        from unittest.mock import patch

        from scipy import integrate

        import rhealpixdggs.cell as cell_module
        from rhealpixdggs.cell import _CENTROID_QUADRATURE_ORDER

        rdggs = X.rdggs
        shape = X.ellipsoidal_shape
        self.assertIn(shape, ("dart", "skew_quad"), str(X))
        pv = X.vertices(plane=True)
        x1, x2 = min(v[0] for v in pv), max(v[0] for v in pv)
        y1, y2 = min(v[1] for v in pv), max(v[1] for v in pv)
        area = (x2 - x1) * (y2 - y1)

        def bottom(x):
            return y1

        def top(x):
            return y2

        if shape == "skew_quad":
            pieces = [(bottom, top)]
        else:
            cx, cy = rdggs.cell([X.suid[0]]).nucleus(plane=True)
            nx, ny = X.nucleus(plane=True)
            rising = (nx - cx) * (ny - cy) > 0

            def diagonal(x):
                return y1 + (x - x1) if rising else y1 + (x2 - x)

            pieces = [(bottom, diagonal), (diagonal, top)]

        def mean_of(i):
            def f(y, x):
                return rdggs.rhealpix(x, y, inverse=True)[i]

            total = 0.0
            for lower, upper in pieces:
                total += integrate.dblquad(
                    f, x1, x2, lower, upper, epsabs=1e-11, epsrel=1e-11
                )[0]
            return total / area

        lon, lat = X.centroid(plane=False)
        self.assertAlmostEqual(lat, mean_of(1), places=9, msg=str(X))
        if shape == "skew_quad":
            self.assertAlmostEqual(lon, mean_of(0), places=9, msg=str(X))
        else:
            self.assertEqual(lon, X.nucleus(plane=False)[0], str(X))

        # The rule's own convergence: doubling the order moves the result
        # by no more than the projection's floating-point floor.
        xs, _, weights = X._centroid_quadrature(x1, x2, y1, y2)
        self.assertAlmostEqual(float(weights.sum()), 1.0, places=14)
        with patch.object(
            cell_module, "_CENTROID_QUADRATURE_ORDER", 2 * _CENTROID_QUADRATURE_ORDER
        ):
            xs2, ys2, weights2 = X._centroid_quadrature(x1, x2, y1, y2)
        self.assertEqual(len(xs2), 4 * len(xs))
        lons2, lats2 = rdggs.rhealpix(xs2, ys2, inverse=True)
        self.assertAlmostEqual(float(weights2 @ lats2), lat, places=12, msg=str(X))
        if shape == "skew_quad":
            self.assertAlmostEqual(float(weights2 @ lons2), lon, places=12, msg=str(X))

    def test_nw_vertex_dart_matches_projected_choice(self):
        # nw_vertex() picks a dart's polewards vertex in the plane, as the
        # vertex with the smallest Chebyshev distance to the polar square's
        # centre (issue #122). Gate it against the definition: project the
        # four planar vertices and take the one of greatest absolute
        # latitude (then, in the south, one step clockwise), for every
        # dart to resolution 4 in all sixteen polar-square placements and
        # to resolution 5 in the default one, and for N_side = 2, whose
        # darts are not centred on their base. The polewards vertex must
        # also be strictly nearest: no tie for the planar test to break.
        import itertools

        def projected_choice(cell):
            v = cell.vertices(plane=True)
            ev = [cell.rdggs.rhealpix(*vv, inverse=True) for vv in v]
            i = max((abs(ev[j][1]), j) for j in range(4))[1]
            return v[i] if cell.region() == "north_polar" else v[(i + 1) % 4]

        def check(cell):
            self.assertEqual(cell.ellipsoidal_shape, "dart", str(cell))
            v = cell.vertices(plane=True)
            cx, cy = cell.rdggs.cell([cell.suid[0]]).nucleus(plane=True)
            d = sorted(max(abs(x - cx), abs(y - cy)) for x, y in v)
            self.assertLess(d[0], d[1], str(cell))
            self.assertEqual(
                cell.nw_vertex(plane=True), projected_choice(cell), str(cell)
            )

        # N_side = 3: a dart's digits are all in {0, 4, 8} or all in
        # {2, 4, 6} (it lies on a diagonal of the polar square), excluding
        # the all-4s cap.
        for ns, ss in itertools.product(range(4), repeat=2):
            rdggs = RHEALPixDGGS(WGS84_ELLIPSOID, north_square=ns, south_square=ss)
            top = 5 if (ns, ss) == (0, 0) else 4
            for face, digits, res in itertools.product(
                (N, S), ("048", "246"), range(1, top + 1)
            ):
                for tail in itertools.product(digits, repeat=res):
                    if set(tail) != {"4"}:
                        check(rdggs.cell([face] + [int(t) for t in tail]))

        # N_side = 2: every polar cell to resolution 3, filtered by shape.
        rdggs = WGS84_122
        for face, res in itertools.product((N, S), range(1, 4)):
            for tail in itertools.product(range(4), repeat=res):
                cell = rdggs.cell([face] + list(tail))
                if cell.ellipsoidal_shape == "dart":
                    check(cell)

    def test_random_point(self):
        # Output should lie in the cell at least.
        for E in [WGS84_ASPHERE_RADIANS, WGS84_ELLIPSOID]:
            rdggs = RHEALPixDGGS(E)
            for plane in [True, False]:
                c = Cell(rdggs, [N, 8, 7])
                p = c.random_point(plane=plane)
                self.assertTrue(
                    c.contains(p, plane=plane)
                )  # ------------------------------------------------------------------------------


class CellZoneOperationsTestCase(unittest.TestCase):
    """
    Cell's eight Table 53 operations are conveniences that wrap the cell in a
    ZoneSet and delegate. None of them had a test, so this pins the property
    that makes them conveniences: each must agree with the ZoneSet operation
    it stands for.
    """

    def setUp(self):
        from rhealpixdggs.zoneset import ZoneSet

        self.ZoneSet = ZoneSet
        self.rdggs = WGS84_003
        self.a = self.rdggs.cell(["N", 0])
        self.b = self.rdggs.cell(["N", 1])

    def as_zoneset(self, cell):
        return self.ZoneSet(self.rdggs, [cell])

    def test_binary_operations_match_zoneset(self):
        for name in ("union", "intersection", "difference", "sym_difference"):
            with self.subTest(op=name):
                viaCell = getattr(self.a, name)(self.b)
                viaSet = getattr(self.as_zoneset(self.a), name)(self.b)
                self.assertEqual(set(viaCell.cells), set(viaSet.cells))
                self.assertIsInstance(viaCell, self.ZoneSet)

    def test_hierarchy_and_buffer_match_zoneset(self):
        for name, arg in (("parent", 1), ("child", 1), ("sibling", 1), ("buffer", 1)):
            with self.subTest(op=name):
                viaCell = getattr(self.a, name)(arg)
                viaSet = getattr(self.as_zoneset(self.a), name)(arg)
                self.assertEqual(set(viaCell.cells), set(viaSet.cells))
                self.assertIsInstance(viaCell, self.ZoneSet)

    def test_union_is_not_empty_and_contains_both(self):
        # A sanity anchor, so the comparison above cannot pass by both sides
        # being equally wrong.
        result = set(self.a.union(self.b).cells)
        self.assertEqual(result, {str(self.a), str(self.b)})


class SubZoneOrderTestCase(unittest.TestCase):
    # DGGAL 0.0.7's rHEALPix getSubZones at depth 2, the digits after the
    # face letter, which DGGAL gives identically on all six faces.
    DGGAL_SCANLINE_DEPTH_2 = (
        "00 01 02 10 11 12 20 21 22 03 04 05 13 14 15 23 24 25 06 07 08 16 17 18 26 27 28 "
        "30 31 32 40 41 42 50 51 52 33 34 35 43 44 45 53 54 55 36 37 38 46 47 48 56 57 58 "
        "60 61 62 70 71 72 80 81 82 63 64 65 73 74 75 83 84 85 66 67 68 76 77 78 86 87 88"
    )

    def test_scanline_matches_dggal(self):
        for face in CELLS0:
            with self.subTest(face=face):
                cells = WGS84_003.cell([face]).subcells(2, order="scanline")
                self.assertEqual(
                    [str(c) for c in cells],
                    [face + d for d in self.DGGAL_SCANLINE_DEPTH_2.split()],
                )
        # DGGAL's S7 at depth 3, first 27.
        cells = WGS84_003.cell(["S", 7]).subcells(4, order="scanline")
        self.assertEqual(
            [str(c)[2:] for c in cells][:27],
            [f"{a}{b}{c}" for a in "012" for b in "012" for c in "012"],
        )

    def test_morton_is_default_and_digit_order(self):
        cell = WGS84_003.cell(["P", 4])
        morton = [c.suid for c in cell.subcells(3)]
        self.assertEqual(morton, [c.suid for c in cell.subcells(3, "mortonCurve")])
        self.assertEqual(morton, sorted(morton))

    def test_default_is_the_grids_declared_order(self):
        # Scanline for the registered grid, Morton for the rest.
        for rdggs, order in ((WGS84_003_OGC, "scanline"), (WGS84_003, "mortonCurve")):
            with self.subTest(order=order):
                face = rdggs.cell(["N"])
                default = list(face.subcells(2))
                self.assertEqual(default, list(face.subcells(2, order=order)))
                for i, cell in enumerate(default):
                    self.assertEqual(cell.sub_zone_index(face), i)
                    self.assertEqual(face.sub_zone_at(i, 2), cell)
        self.assertEqual(
            [str(c) for c in WGS84_003_OGC.cell(["N"]).subcells(2)][:4],
            ["N00", "N01", "N02", "N10"],
        )

    def test_orders_are_permutations(self):
        cases = [
            (WGS84_003, ("mortonCurve", "scanline", "spiralFromCenter")),
            (WGS84_122, ("mortonCurve", "scanline", "hilbertCurve")),
        ]
        for rdggs, orders in cases:
            cell = rdggs.cell(["Q", 1])
            expected = {c.suid for c in cell.subcells(3)}
            for order in orders:
                with self.subTest(N_side=rdggs.N_side, order=order):
                    got = [c.suid for c in cell.subcells(3, order=order)]
                    self.assertEqual(len(got), len(expected))
                    self.assertEqual(set(got), expected)

    def test_curves_step_to_an_edge_neighbour(self):
        for rdggs, order in (
            (WGS84_122, "hilbertCurve"),
            (WGS84_003, "spiralFromCenter"),
        ):
            cell = rdggs.cell(["O", 1])
            cells = list(cell.subcells(3, order=order))
            width = cells[0].width()
            for a, b in pairwise(cells):
                with self.subTest(order=order, a=str(a), b=str(b)):
                    self.assertAlmostEqual(
                        euclidean(a.nucleus(), b.nucleus()), width, delta=width * 1e-9
                    )

    def test_curve_ends(self):
        n = WGS84_003.cell(["N"])
        spiral = [str(c) for c in n.subcells(2, order="spiralFromCenter")]
        self.assertEqual((spiral[0], spiral[-1]), ("N44", "N22"))
        hilbert = [
            str(c) for c in WGS84_122.cell(["N"]).subcells(2, order="hilbertCurve")
        ]
        self.assertEqual((hilbert[0], hilbert[-1]), ("N00", "N11"))

    def test_depth_zero_and_coarser(self):
        cell = WGS84_003.cell(["R", 2])
        for order in ("mortonCurve", "scanline", "spiralFromCenter"):
            with self.subTest(order=order):
                self.assertEqual(list(cell.subcells(1, order=order)), [cell])
                self.assertEqual(list(cell.subcells(0, order=order)), [])

    def test_rejects_undefined_orders(self):
        # Raised when called, before any cell is drawn.
        cases = [
            (WGS84_003, "hilbertCurve"),
            (WGS84_122, "spiralFromCenter"),
            (WGS84_003, "zigzag"),
        ]
        for rdggs, order in cases:
            with (
                self.subTest(N_side=rdggs.N_side, order=order),
                self.assertRaises(ValueError),
            ):
                rdggs.cell(["N"]).subcells(order=order)

    def test_index_and_at_agree_with_subcells(self):
        cases = [
            (WGS84_003, ("mortonCurve", "scanline", "spiralFromCenter")),
            (WGS84_122, ("mortonCurve", "scanline", "hilbertCurve")),
        ]
        for rdggs, orders in cases:
            parent = rdggs.cell(["S", 2])
            for order, depth in product(orders, (0, 1, 2)):
                with self.subTest(N_side=rdggs.N_side, order=order, depth=depth):
                    cells = list(parent.subcells(parent.resolution + depth, order))
                    for i, cell in enumerate(cells):
                        self.assertEqual(cell.sub_zone_index(parent, order), i)
                        self.assertEqual(parent.sub_zone_at(i, depth, order), cell)

    def test_index_from_a_further_ancestor(self):
        cell = WGS84_003.cell(["N", 1, 0])
        face = WGS84_003.cell(["N"])
        self.assertEqual(cell.sub_zone_index(face), 9)
        self.assertEqual(cell.sub_zone_index(face, "scanline"), 3)
        self.assertEqual(cell.sub_zone_index(cell, "scanline"), 0)

    def test_index_and_at_reject_bad_input(self):
        cell = WGS84_003.cell(["N", 1, 0])
        for ancestor in (
            WGS84_003.cell(["N", 2]),  # not an ancestor
            WGS84_003.cell(["N", 1, 0, 4]),  # a descendant
            WGS84_122.cell(["N"]),  # another grid
        ):
            with self.subTest(ancestor=str(ancestor)), self.assertRaises(ValueError):
                cell.sub_zone_index(ancestor)
        face = WGS84_003.cell(["N"])
        for index, depth in ((81, 2), (-1, 2), (0, -1)):
            with (
                self.subTest(index=index, depth=depth),
                self.assertRaises(ValueError),
            ):
                face.sub_zone_at(index, depth)
        with self.assertRaises(ValueError):
            face.sub_zone_at(0, 1, order="hilbertCurve")


class GridDistanceTestCase(unittest.TestCase):
    # Grids with the polar squares in every kind of position; the deepest
    # resolution of each is checked from a sample of its cells.
    GRIDS = (
        (WGS84_003, 2),
        (RHEALPixDGGS(N_side=3, north_square=1, south_square=2), 1),
        (RHEALPixDGGS(N_side=3, north_square=2, south_square=3), 1),
        (RHEALPixDGGS(N_side=2, north_square=3, south_square=1), 3),
        (RHEALPixDGGS(N_side=2), 2),
    )

    @staticmethod
    def hops_by_search(cells, sources, diagonals):
        # Breadth-first search over the grid's own neighbour relation.
        index = {cell: i for i, cell in enumerate(cells)}
        adjacent = [
            [
                index[n]
                for n in (
                    _ring_step_neighbors(cell)
                    if diagonals
                    else cell.neighbors().values()
                )
            ]
            for cell in cells
        ]
        hops = {}
        for start in sources:
            found = {start: 0}
            frontier = [start]
            while frontier:
                reached = []
                for i in frontier:
                    for n in adjacent[i]:
                        if n not in found:
                            found[n] = found[i] + 1
                            reached.append(n)
                frontier = reached
            hops[start] = found
        return hops

    def test_matches_breadth_first_search(self):
        for rdggs, deepest in self.GRIDS:
            for resolution in range(1, deepest + 1):
                cells = list(rdggs.grid(resolution))
                step = 1 if resolution < deepest else 7
                sources = range(0, len(cells), step)
                for diagonals in (True, False):
                    with self.subTest(
                        N_side=rdggs.N_side,
                        squares=(rdggs.north_square, rdggs.south_square),
                        resolution=resolution,
                        diagonals=diagonals,
                    ):
                        hops = self.hops_by_search(cells, sources, diagonals)
                        for i in sources:
                            for j, b in enumerate(cells):
                                self.assertEqual(
                                    cells[i].grid_distance(b, diagonals),
                                    hops[i][j],
                                    (cells[i], b),
                                )

    def test_is_the_smallest_ring_holding_the_other(self):
        from rhealpixdggs.rhp_wrappers import k_ring

        a = "N012"
        for b in ("N012", "N020", "O888", "S444", "R002"):
            with self.subTest(b=b):
                k = WGS84_003.cell(WGS84_003.parse_index(a)).grid_distance(
                    WGS84_003.cell(WGS84_003.parse_index(b))
                )
                self.assertIn(b, k_ring(a, k))
                if k > 0:
                    self.assertNotIn(b, k_ring(a, k - 1))

    def test_mixed_resolutions_compare_at_the_coarser(self):
        a = Cell(WGS84_003, ["N", 0])
        b = Cell(WGS84_003, ["S", 4])
        for child in b.subcells(2):
            self.assertEqual(a.grid_distance(child), a.grid_distance(b))
            self.assertEqual(child.grid_distance(a), a.grid_distance(b))
        self.assertEqual(b.grid_distance(next(b.subcells(1))), 0)
        self.assertEqual(a.grid_distance(a), 0)

    def test_rejects_incomparable_cells(self):
        a = Cell(WGS84_003, ["N", 0])
        with self.assertRaises(ValueError):
            a.grid_distance(Cell(WGS84_003_OGC, ["N", 0]))
        with self.assertRaises(ValueError):
            a.grid_distance(Cell(WGS84_003, []))


class CellEdgeCasesTestCase(unittest.TestCase):
    def test_comparison_with_other_types(self):
        cell = WGS84_123.cell(["N"])
        self.assertNotEqual(cell, "N")
        self.assertFalse(cell == "N")

    def test_level_order_index_round_trips(self):
        # Every cell of the first resolutions, on grids where the face
        # needs one or two digits of the suid's base N_side**2 number.
        for rdggs in (WGS84_123, WGS84_122):
            index = 0
            for resolution in range(3):
                for cell in rdggs.grid(resolution):
                    self.assertEqual(Cell(rdggs, level_order_index=index), cell)
                    self.assertEqual(cell.index("resolution"), index)
                    index += 1

    def test_level_order_index_at_a_resolution_boundary(self):
        # Floating-point log can put the last index of a resolution one
        # resolution too high; the constructor steps back.
        index = 562949953421309
        cell = Cell(WGS84_122, level_order_index=index)
        self.assertEqual(str(cell), "S" + "3" * 23)
        self.assertEqual(cell.index("resolution"), index)

    def test_neighbor_in_an_unknown_direction_is_none(self):
        cell = WGS84_123.cell(["N", 4])
        self.assertIsNone(cell.neighbor("nowhere"))
        self.assertIsNone(cell.neighbor("nowhere", plane=False))

    def test_north_cap_neighbors_are_ordered_by_longitude(self):
        for rdggs in (WGS84_123, RHEALPixDGGS(N_side=3)):
            got = rdggs.cell(["N"]).neighbors(plane=False)
            keys = ["south_0", "south_1", "south_2", "south_3"]
            self.assertEqual(sorted(got), keys)
            self.assertEqual({str(v) for v in got.values()}, set("OPQR"))
            lons = [got[k].nucleus(plane=False)[0] for k in keys]
            self.assertEqual(lons, sorted(lons))

    def test_nw_vertex_on_the_ellipsoid_is_the_projected_planar_one(self):
        for suid in (["N", 0], ["N", 4, 7], ["S", 2], ["P", 1]):
            cell = WGS84_123.cell(suid)
            expected = WGS84_123.rhealpix(*cell.nw_vertex(plane=True), inverse=True)
            np.testing.assert_allclose(cell.nw_vertex(plane=False), expected)

    def test_single_interior_point_is_nucleus(self):
        cell = WGS84_003.cell(["P", 4])
        for plane in (True, False):
            point = cell.nucleus(plane=plane)
            self.assertEqual(cell.interior(n=1, plane=plane), [[point]])
            self.assertEqual(cell.interior(n=1, plane=plane, flatten=True), [point])

    def test_interior_matrix_and_flat_forms_agree(self):
        cell = WGS84_123.cell(["P", 3])
        for plane in (True, False):
            matrix = cell.interior(n=3, plane=plane, flatten=False)
            flat = cell.interior(n=3, plane=plane, flatten=True)
            self.assertEqual([len(row) for row in matrix], [3, 3, 3])
            self.assertEqual(flat, [matrix[i][j] for j in range(3) for i in range(3)])
            for p in flat:
                self.assertTrue(cell.contains(p, plane=plane))

    def test_random_point_is_seedable_and_lies_in_the_cell(self):
        # Caps at two resolutions, a dart and a quad: the cap branch widens
        # the longitude range and one latitude bound to the pole.
        for suid in (["N"], ["S"], ["N", 4], ["S", 4], ["N", 0], ["P", 3]):
            cell = WGS84_123.cell(suid)
            for plane in (True, False):
                p = cell.random_point(plane=plane, rng=Random(3))
                self.assertEqual(p, cell.random_point(plane=plane, rng=Random(3)))
                self.assertTrue(cell.contains(p, plane=plane))
                self.assertEqual((type(p[0]), type(p[1])), (float, float))
