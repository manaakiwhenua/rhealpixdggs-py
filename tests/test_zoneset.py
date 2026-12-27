"""
Tests for rhealpixdggs.zoneset and the hierarchy predicates on Cell: the
remaining operations of OGC Topic 21 v2.0 Table 53.
"""

import random
import unittest

import numpy as np
import shapely

from rhealpixdggs.cell import CELLS0, Cell
from rhealpixdggs.dggs import WGS84_003, RHEALPixDGGS
from rhealpixdggs.ellipsoids import WGS84_ELLIPSOID
from rhealpixdggs.rhp_wrappers import k_ring
from rhealpixdggs.zoneset import BoundaryType, ZoneSet

N, O, P, Q, R, S = CELLS0
WGS84_122 = RHEALPixDGGS(
    ellipsoid=WGS84_ELLIPSOID, north_square=1, south_square=2, N_side=2
)


def cell(index, rdggs=WGS84_003):
    return rdggs.cell([index[0]] + [int(d) for d in index[1:]])


def planar_geometry(zones):
    boxes = []
    for c in zones:
        (x0, x1), (y0, y1) = c.xy_range()
        boxes.append(shapely.box(x0, y0, x1, y1))
    return shapely.union_all(boxes) if boxes else shapely.Polygon()


class ZoneSetPerimeterTestCase(unittest.TestCase):
    def test_empty_and_full_grid(self):
        for rdggs in (WGS84_003, WGS84_122):
            for indices in ([], CELLS0):
                zones = ZoneSet(rdggs, indices)
                self.assertEqual(zones.perimeter(), 0)
                self.assertEqual(zones.perimeter(plane=False), 0)

    def test_partly_shared_edge(self):
        # P53 covers the middle third of P4's right edge. P40 is inside P4.
        zones = ZoneSet(WGS84_003, ["P4", "P40", "P53"])
        expected = 4 * cell("P4").width() + 2 * cell("P53").width()
        self.assertAlmostEqual(zones.perimeter() / expected, 1, delta=1e-12)

    def test_rotated_polar_seams(self):
        # The polar cell's right edge meets the equatorial cell's top or bottom.
        for rdggs, polar, quad in (
            (WGS84_003, "N2", "P2"),
            (WGS84_003, "S2", "P6"),
            (WGS84_122, "N1", "Q1"),
            (WGS84_122, "S1", "R2"),
        ):
            with self.subTest(polar=polar, quad=quad):
                zones = ZoneSet(rdggs, [polar, quad])
                width = cell(quad, rdggs).width()
                self.assertAlmostEqual(zones.perimeter() / width, 6, delta=1e-12)

    def test_cap_and_partly_covered_parallel(self):
        # A cap's only boundary is a full parallel. P2 covers 1/12 of it.
        e = WGS84_ELLIPSOID
        phi = np.radians(cell("N").vertices(plane=False)[0][1])
        radius = e.a * np.cos(phi) / np.sqrt(1 - e.e**2 * np.sin(phi) ** 2)
        circle = 2 * np.pi * radius
        cap = ZoneSet(WGS84_003, ["N"])
        self.assertAlmostEqual(cap.perimeter(plane=False) / circle, 1, delta=1e-12)
        zones = ZoneSet(WGS84_003, ["N", "P2"])
        expected = circle + cell("P2").perimeter(plane=False) - 2 * circle / 12
        self.assertAlmostEqual(zones.perimeter(plane=False) / expected, 1, delta=1e-12)

    def test_antimeridian(self):
        # Moving a two-cell strip across the date line adds no boundary.
        across = ZoneSet(WGS84_003, ["R5", "O3"])
        strip = ZoneSet(WGS84_003, ["P4", "P5"])
        for plane in (True, False):
            ratio = across.perimeter(plane=plane) / strip.perimeter(plane=plane)
            self.assertAlmostEqual(ratio, 1, delta=1e-12)

    def test_hole_and_exterior(self):
        ring = ZoneSet(WGS84_003, [f"P{i}" for i in range(9) if i != 4])
        for plane in (True, False):
            expected = cell("P").perimeter(plane) + cell("P4").perimeter(plane)
            self.assertAlmostEqual(ring.perimeter(plane) / expected, 1, delta=1e-12)

    def test_projected_polar_edges(self):
        # Compare with a dense geodesic chain around the complete ring,
        # independent of the corner at which the ring starts.
        from rhealpixdggs.cell import _geod

        e = WGS84_ELLIPSOID
        for index in ("N0", "N1", "S5", "S8"):
            ring = cell(index).boundary(n=2049, plane=False)
            x, y = np.asarray([*ring, ring[0]]).T
            expected = _geod(e.a, e.f).line_length(x, y)
            actual = ZoneSet(WGS84_003, [index]).perimeter(plane=False)
            self.assertAlmostEqual(actual / expected, 1, delta=1e-7)

    def test_invalid_ellipsoidal_sample_count(self):
        zones = ZoneSet(WGS84_003, ["N1"])
        for n in (0, 3):
            with self.assertRaises(ValueError):
                zones.perimeter(plane=False, n=n)


class HierarchyPredicateTestCase(unittest.TestCase):
    def test_parent_of_and_child_of(self):
        p4, p40, p400 = cell("P4"), cell("P40"), cell("P400")
        self.assertTrue(p4.parent_of(p40))
        self.assertTrue(p40.child_of(p4))
        self.assertFalse(p4.parent_of(p400))  # a grandchild, not a child
        self.assertFalse(p400.child_of(p4))
        self.assertFalse(p40.parent_of(p4))
        self.assertFalse(p4.parent_of(p4))
        self.assertFalse(p4.parent_of(cell("P")))
        # inherit_id makes no difference in a nested hierarchy.
        self.assertTrue(p4.parent_of(p40, inherit_id=True))
        self.assertTrue(p40.child_of(p4, inherit_id=True))
        for method in (p4.parent_of, p4.child_of, p4.sibling_of):
            with self.assertRaises(ValueError):
                method(WGS84_003.cell())
            with self.assertRaises(ValueError):
                method(Cell(RHEALPixDGGS(N_side=4), (P, 0)))

    def test_sibling_of(self):
        p40, p41, p44, p32, p20 = (cell(i) for i in ("P40", "P41", "P44", "P32", "P20"))
        # Same parent: siblings either way. P32 sits left of P40 in the
        # neighbouring parent P3: a sibling only when inheritance is
        # ignored. P20 is not adjacent to P40 at all.
        self.assertTrue(p40.sibling_of(p41))
        self.assertTrue(p40.sibling_of(p41, inherit_id=True))
        self.assertTrue(p40.sibling_of(p44, inherit_id=True))  # corner-adjacent
        self.assertTrue(p40.sibling_of(p32))
        self.assertFalse(p40.sibling_of(p32, inherit_id=True))
        self.assertFalse(p40.sibling_of(p20))
        self.assertFalse(p40.sibling_of(p20, inherit_id=True))
        # A cell is its own sibling, as the spec's sibling() sets include
        # the cell; different resolutions are never siblings.
        self.assertTrue(p40.sibling_of(p40))
        self.assertFalse(p40.sibling_of(cell("P4")))
        self.assertFalse(p40.sibling_of(cell("P411")))


class ZoneSetTestCase(unittest.TestCase):
    def test_construction(self):
        rdggs = WGS84_003
        zs = ZoneSet(rdggs, ["P40", cell("P41"), np.str_("P4")])
        self.assertEqual(zs.cells, ("P4", "P40", "P41"))  # sorted, nested kept
        self.assertEqual(len(zs), 3)
        self.assertEqual([str(c) for c in zs], ["P4", "P40", "P41"])
        self.assertIn("P40", zs)
        self.assertIn(cell("P40"), zs)
        self.assertNotIn("P42", zs)
        self.assertEqual(zs.resolutions, (1, 2))
        self.assertEqual(zs, ZoneSet(rdggs, ["P41", "P40", "P4", "P4"]))  # a set
        self.assertNotEqual(zs, ZoneSet(rdggs, ["P4"]))
        self.assertEqual(len(ZoneSet(rdggs)), 0)
        with self.assertRaises(ValueError):
            ZoneSet(rdggs, ["P4", "X9"])
        with self.assertRaises(ValueError):
            ZoneSet(rdggs, [Cell(RHEALPixDGGS(N_side=4), (P, 0))])

    def test_parent_child_sibling_follow_the_spec_examples(self):
        # Clause 8.3.3's examples for zone 40, transposed to P40.
        p4, p40, p400 = cell("P4"), cell("P40"), cell("P400")
        children = [str(c) for c in p4.subcells()]
        grandchildren = [str(g) for c in p4.subcells() for g in c.subcells()]
        self.assertEqual(p40.parent().cells, ("P4",))
        self.assertEqual(p400.parent(levels=2).cells, ("P4", "P40"))
        self.assertEqual(p400.parent(levels=5).cells, ("P", "P4", "P40"))
        self.assertEqual(cell("P").parent().cells, ())
        self.assertEqual(set(p40.sibling(inherit_id=True).cells), set(children))
        self.assertEqual(set(p40.sibling().cells), set(k_ring("P40", 1)))
        self.assertEqual(set(p40.sibling(levels=2).cells), set(k_ring("P40", 2)))
        self.assertEqual(
            set(p400.sibling(inherit_id=True, levels=2).cells), set(grandchildren)
        )
        self.assertEqual(set(p4.child(inherit_id=True).cells), set(children))
        self.assertEqual(
            set(p4.child(inherit_id=True, levels=2).cells),
            set(children) | set(grandchildren),
        )
        # The same operations on a set apply to every member.
        zs = ZoneSet(WGS84_003, ["P40", "P41"])
        self.assertEqual(zs.parent().cells, ("P4",))
        self.assertEqual(len(zs.child()), 18)
        self.assertEqual(
            set(zs.sibling().cells), set(k_ring("P40", 1)) | set(k_ring("P41", 1))
        )
        with self.assertRaises(ValueError):
            p40.parent(levels=0)

    def test_set_algebra_matches_shapely_on_the_plane(self):
        rdggs = WGS84_003
        rng = random.Random(20260917)
        pool = [str(c) for f in (P, Q) for c in rdggs.cell((f,)).subcells()]
        pool += [str(g) for i in pool[:6] for g in cell(i).subcells()]
        for _ in range(12):
            a = ZoneSet(rdggs, rng.sample(pool, rng.randint(1, 6)))
            b = ZoneSet(rdggs, rng.sample(pool, rng.randint(1, 6)))
            ga, gb = planar_geometry(a), planar_geometry(b)
            for method, expected in (
                (a.union, ga.union(gb)),
                (a.intersection, ga.intersection(gb)),
                (a.difference, ga.difference(gb)),
                (a.sym_difference, ga.symmetric_difference(gb)),
            ):
                result = method(b)
                self.assertIsInstance(result, ZoneSet)
                # The result's cells are disjoint and, together, the
                # shapely region: equal area, and covered by it.
                cells = list(result)
                for x in cells:
                    for y in cells:
                        self.assertTrue(x is y or x.disjoint(y) or x.touches(y))
                got = planar_geometry(cells)
                self.assertAlmostEqual(
                    got.area / ga.area, expected.area / ga.area, places=9
                )
                self.assertLess(got.difference(expected).area, 1e-9 * ga.area)
                # Resolutions within the default range, the operands' own.
                low = min(a.resolutions + b.resolutions)
                high = max(a.resolutions + b.resolutions)
                self.assertTrue(all(low <= r <= high for r in result.resolutions))

    def test_set_algebra_details(self):
        rdggs = WGS84_003
        p4 = ZoneSet(rdggs, ["P4"])
        p40 = ZoneSet(rdggs, ["P40"])
        # Intersection with a descendant is the descendant.
        self.assertEqual(p4.intersection(p40).cells, ("P40",))
        self.assertEqual(p40.intersection(p4).cells, ("P40",))
        # Difference refines down to the removed cell's resolution.
        eight = p4.difference(p40)
        self.assertEqual(len(eight), 8)
        self.assertTrue(all(len(i) == 3 and i != "P40" for i in eight.cells))
        # The union of the eight children and the ninth compacts back to
        # P4 when the range allows resolution 1; by default the range is
        # the operands' own, resolution 2, so it stays as nine cells.
        self.assertEqual(eight.union(p40, min_res=1).cells, ("P4",))
        self.assertEqual(len(eight.union(p40)), 9)
        # The resolution range is a filter: cells finer than max_res drop.
        self.assertEqual(p4.difference(ZoneSet(rdggs, ["P400"]), max_res=1).cells, ())
        self.assertEqual(len(p4.difference(ZoneSet(rdggs, ["P400"]), max_res=2)), 8)
        # Disjoint operands.
        p5 = ZoneSet(rdggs, ["P5"])
        self.assertEqual(p4.intersection(p5).cells, ())
        self.assertEqual(p4.union(p5).cells, ("P4", "P5"))
        self.assertEqual(p4.difference(p5).cells, ("P4",))
        self.assertEqual(p4.sym_difference(p4).cells, ())
        # A whole face compacts to itself.
        self.assertEqual(
            ZoneSet(rdggs, [str(c) for c in rdggs.cell((P,)).subcells()])
            .union(ZoneSet(rdggs), min_res=0)
            .cells,
            ("P",),
        )
        # Cells and sets mix as operands; grids must agree.
        self.assertEqual(p4.union(cell("P5")).cells, ("P4", "P5"))
        with self.assertRaises(ValueError):
            p4.union(ZoneSet(WGS84_122, ["P0"]))

    def test_buffer(self):
        rdggs = WGS84_003
        p44 = cell("P44")
        w = p44.width()
        # Touching cells are at distance 0: buffer(0) is the 1-ring.
        self.assertEqual(set(p44.buffer(0).cells), set(k_ring("P44", 1)))
        # Ring 2 cells lie at planar distance w (edge) to sqrt(2) w (corner).
        self.assertEqual(set(p44.buffer(1.5 * w).cells), set(k_ring("P44", 2)))
        ring_two = set(k_ring("P44", 2)) - set(k_ring("P44", 1))
        self.assertEqual(
            set(p44.buffer(1.2 * w).cells) - set(k_ring("P44", 1)),
            {i for i in ring_two if p44.distance(cell(i)) <= 1.2 * w},
        )
        # On the ellipsoid every kept cell is within the distance and every
        # dropped neighbour of the result is not.
        d = 400_000.0
        kept = p44.buffer(d, plane=False)
        for c in kept:
            self.assertLessEqual(p44.distance(c, plane=False), d)
        fringe = {i for c in kept for i in k_ring(str(c), 1)} - set(kept.cells)
        for i in fringe:
            self.assertGreater(p44.distance(cell(i), plane=False), d)
        # A set buffers every member.
        zs = ZoneSet(rdggs, ["P44", "Q44"])
        self.assertEqual(
            set(zs.buffer(0).cells), set(k_ring("P44", 1)) | set(k_ring("Q44", 1))
        )

    def test_set_predicates(self):
        rdggs = WGS84_003

        def zs(*cells):
            return ZoneSet(rdggs, cells)

        a = zs("P40", "P41")
        edge = zs("P42")  # shares an edge with P41
        corner = zs("P45")  # shares only a corner with P41
        parent = zs("P4")
        far = zs("Q0", "S8")
        straddling = zs("P41", "P42")  # shares P41 with a, has P42 outside it

        self.assertTrue(a.equals(zs("P41", "P40")))
        self.assertFalse(a.equals(parent))
        self.assertTrue(parent.contains(a))
        self.assertTrue(a.within(parent))
        self.assertTrue(a.contains(a))
        self.assertFalse(a.contains(parent))
        # A set of nine children equals their parent as a region.
        self.assertTrue(zs(*(str(c) for c in cell("P4").subcells())).equals(parent))

        self.assertTrue(a.intersects(edge))
        self.assertTrue(a.touches(edge))
        self.assertTrue(a.touches(corner))
        self.assertFalse(a.disjoint(edge))
        self.assertFalse(a.overlaps(edge))
        self.assertTrue(a.disjoint(far))
        self.assertFalse(a.intersects(far))
        self.assertFalse(a.touches(far))

        self.assertTrue(a.overlaps(straddling))
        self.assertTrue(straddling.overlaps(a))
        self.assertTrue(a.intersects(straddling))
        self.assertFalse(a.touches(straddling))
        self.assertFalse(a.overlaps(parent))  # contained, not overlapping
        self.assertFalse(a.overlaps(a))
        for other in (edge, parent, far, straddling):
            self.assertFalse(a.crosses(other))
        # A Cell is accepted as the other operand.
        self.assertTrue(a.touches(cell("P42")))
        with self.assertRaises(ValueError):
            a.intersects(ZoneSet(WGS84_122, ["P0"]))

        # Against shapely on the planar squares, for random sets.
        rng = random.Random(7)
        pool = [str(c) for f in (P, Q) for c in rdggs.cell((f,)).subcells()]
        pool += [str(g) for i in pool[:4] for g in cell(i).subcells()]
        for _ in range(40):
            x = ZoneSet(rdggs, rng.sample(pool, rng.randint(1, 4)))
            y = ZoneSet(rdggs, rng.sample(pool, rng.randint(1, 4)))
            gx, gy = planar_geometry(x), planar_geometry(y)
            # Planar coordinates are built by summation, so squares that
            # touch across a face boundary can sit a few nanometres apart
            # in shapely: judge contact by distance, not exact touching.
            scale = 1e-9 * gx.area
            close = gx.distance(gy) <= 1e-6 * cell(pool[0]).width()
            shared = gx.intersection(gy).area > scale
            x_only = gx.difference(gy).area > scale
            y_only = gy.difference(gx).area > scale
            self.assertEqual(x.equals(y), not x_only and not y_only)
            self.assertEqual(x.contains(y), not y_only)
            self.assertEqual(x.within(y), not x_only)
            self.assertEqual(x.intersects(y), close)
            self.assertEqual(x.disjoint(y), not close)
            self.assertEqual(x.touches(y), close and not shared)
            self.assertEqual(x.overlaps(y), shared and x_only and y_only)
            # Cell.region_overlaps is the one-cell case of the set form.
            for c in x:
                self.assertEqual(
                    c.region_overlaps(list(y)), ZoneSet(rdggs, [c]).overlaps(y)
                )

    def test_geometry_attributes(self):
        rdggs = WGS84_003
        zs = ZoneSet(rdggs, ["P40", "P41", "P43"])
        geometry = zs.geometry
        self.assertTrue(geometry.is_valid)
        self.assertAlmostEqual(
            geometry.area, sum(shapely.area(g) for g in zs.geometries), places=9
        )
        self.assertEqual(zs.boundary.geom_type, "LineString")
        self.assertTrue(zs.convex_hull.covers(geometry))
        self.assertIs(zs.boundary_type, BoundaryType.PROJECTED_LINE)
        self.assertEqual(BoundaryType.PROJECTED_LINE.value, "projectedLine")
        self.assertEqual(len(BoundaryType), 6)
        self.assertTrue(ZoneSet(rdggs).geometry.is_empty)


if __name__ == "__main__":
    unittest.main()


class ZoneSetProtocolTestCase(unittest.TestCase):
    def test_repr_hash_and_comparison(self):
        a = ZoneSet(WGS84_003, ["P4", "P5"])
        b = ZoneSet(WGS84_003, ["P5", "P4"])
        self.assertEqual(repr(a), "ZoneSet(['P4', 'P5'])")
        self.assertEqual(a, b)
        self.assertEqual(hash(a), hash(b))
        self.assertEqual(len({a, b}), 1)
        self.assertNotEqual(a, {"P4", "P5"})
        self.assertIs(a.__eq__(3), NotImplemented)

    def test_hierarchy_levels_must_be_positive(self):
        for levels in (0, -1):
            with self.assertRaises(ValueError):
                ZoneSet(WGS84_003, ["P4"]).child(levels=levels)
            with self.assertRaises(ValueError):
                ZoneSet(WGS84_003, ["P4"]).parent(levels=levels)
            with self.assertRaises(ValueError):
                ZoneSet(WGS84_003, ["P4"]).sibling(levels=levels)
