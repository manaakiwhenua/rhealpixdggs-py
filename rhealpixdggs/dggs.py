"""
The rHEALPix discrete global grid system: :class:`RHEALPixDGGS`, a grid on
an ellipsoid of revolution whose parameters are ``N_side``, the positions
of the two polar squares and the ellipsoid's central meridian, with the
operations on its cells, from locating a point to walking the hierarchy
and the isolatitude rings. See :doc:`introduction` for the grid and
:doc:`dggs` for its orientation parameters.

Conventions:

- Lengths are in metres. Angles are in degrees unless the ellipsoid was
  built with ``radians=True``.
- An ellipsoid is an ellipsoid of revolution, never a triaxial one.
- A planar point is ``(x, y)`` in the rHEALPix projection; an ellipsoidal
  point is ``(longitude, latitude)``.

EXAMPLES:

The (1, 2)-rHEALPix DGGS with ``N_side`` 3 on the WGS84 ellipsoid, the
resolution 1 cell containing a point, its neighbours on the ellipsoid,
and the resolution 1 cells meeting a longitude-latitude quadrangle ::

    >>> from rhealpixdggs.ellipsoids import WGS84_ELLIPSOID
    >>> rdggs = RHEALPixDGGS(ellipsoid=WGS84_ELLIPSOID, north_square=1, south_square=2, N_side=3)
    >>> c = rdggs.cell_from_point(1, (0, 45), plane=False)
    >>> print(c)
    N8
    >>> for direction, cell in sorted(c.neighbors(plane=False).items()):
    ...     print(direction, cell)
    east N5
    south_east Q0
    south_west P2
    west N7
    >>> for row in rdggs.cells_from_region(1, (0, 45), (90, 0), plane=False):
    ...     print([str(cell) for cell in row])
    ['N8', 'N5', 'N2']
    ['Q0', 'Q1', 'Q2', 'R0']
    ['Q3', 'Q4', 'Q5', 'R3']

A grid rotated about the polar axis so that New Zealand sits in the
middle of an equatorial face, which :doc:`dggs` explains ::

    >>> from rhealpixdggs.ellipsoids import Ellipsoid, WGS84_A, WGS84_F
    >>> E = Ellipsoid(a=WGS84_A, f=WGS84_F, lon_0=174 - 45)
    >>> rdggs = RHEALPixDGGS(E, N_side=3)
    >>> print(rdggs.cell_from_point(1, (174, -37), plane=False))
    Q7

"""

# *****************************************************************************
#       Copyright (C) 2012 Alexander Raichev <alex.raichev@gmail.com>
#
#  Distributed under the terms of the GNU Lesser General Public License (LGPL)
#                  http: //www.gnu.org/licenses/
# *****************************************************************************
import json
import operator
from collections.abc import Callable, Iterable, Iterator, Sequence
from itertools import pairwise, product
from math import asin, copysign, degrees, floor, fsum, isclose, isfinite, isqrt, pi
from random import Random
from typing import Any, Literal, NamedTuple, cast, get_args, overload
from warnings import warn

import numpy as np
from pyproj.crs import CRS, GeographicCRS, ProjectedCRS
from pyproj.crs.coordinate_operation import CoordinateOperation
from pyproj.crs.datum import CustomDatum, CustomEllipsoid

# Cells per chunk when enumerating the lattice cells of a planar box
# (``RHEALPixDGGS._lattice_cells``), bounding the working set of callers such
# as ``rhp_wrappers.polyfill`` however many cells a box holds.
_LATTICE_CHUNK = 250_000
# Samples across a line whose parameter is not arc length.
# Named once so the annotation and the runtime check cannot drift apart.
# Literal, not Enum: this package uses Literal for arguments a caller
# passes and Enum for values it returns that implement an OGC code list.
LineSemantics = Literal["plane", "plate_carree", "geodesic"]
LINE_SEMANTICS: tuple[str, ...] = get_args(LineSemantics)

_ARC_LENGTH_SAMPLES = 4096
# The grid's planar image is a cross, so a straight planar line can cross
# part of the plane belonging to no cell.
DISCONTINUOUS_LINE_WARNING = (
    "the planar line leaves the grid's planar image: the cells returned "
    "are those it passes through, but consecutive cells in the list need "
    "not touch, so the result is not a connected path"
)
from scipy.special import roots_legendre

import rhealpixdggs.pj_rhealpix as pjr
import rhealpixdggs.projection_wrapper as pw
from rhealpixdggs.cell import (
    _CENTROID_QUADRATURE_ORDER,
    Cell,
    _gauss_legendre_unit,
    _geod,
)
from rhealpixdggs.ellipsoids import (
    UNIT_SPHERE,
    UNIT_SPHERE_RADIANS,
    WGS84_A,
    WGS84_B,
    WGS84_ELLIPSOID,
    WGS84_ELLIPSOID_RADIANS,
    WGS84_F,
    Ellipsoid,
)
from rhealpixdggs.identifiers import (
    CELLS0,
    INDEX_STRING_N_SIDES,
    SubZoneOrder,
    _format_index,
    _format_indices,
    _index_width,
    _indices_from_level_row_col,
    _indices_from_level_row_col_text,
    _level_row_col_from_indices,
    _level_row_col_from_uint64,
    _level_row_col_text_from_indices,
    _parse_index,
    _parse_indices,
    _parse_level_row_col_text,
    _position_rc,
    _suid_from_level_row_col,
    _uint64_from_level_row_col,
    _unpack_uint64,
)
from rhealpixdggs.utils import (
    FloatArray,
    _auth_lat_array,
    _normalise_antimeridian_rings,
    _wrap_longitude_array,
    auth_lat,
)


class _RegisteredGrid(NamedTuple):
    a: float
    f: float
    lon_0: float  # degrees
    N_side: int
    north_square: int
    south_square: int
    sub_zone_order: SubZoneOrder


_OGC_RHEALPIX_URI = "https://www.opengis.net/def/dggrs/OGC/1.0/rHEALPix"
# Registered DGGRSs by URI; `uri`, `from_uri` and `sub_zone_order` read this.
_REGISTERED_GRIDS = {
    _OGC_RHEALPIX_URI: _RegisteredGrid(WGS84_A, WGS84_F, 50, 3, 0, 0, "scanline"),
}


class RingTable(NamedTuple):
    """
    The isolatitude rings of one resolution, as returned by
    ``RHEALPixDGGS.ring_table``: one entry per ring, numbered 0 at the north
    pole. Angles are in the grid ellipsoid's unit (degrees or radians).

    - `population` - cells on the ring.
    - `latitude` - the (geodetic) nucleus latitude shared by every cell on
      the ring, as ``Cell.nucleus(plane=False)`` reports it.
    - `authalic_latitude` - the same latitude on the authalic sphere, which
      is where a spherical harmonic transform should place the ring; equal
      to `latitude` on a spherical grid.
    - `first_longitude` - nucleus longitude of the first cell in
      ``cells_on_ring`` order; NaN on a single-cell pole ring.
    - `longitude_spacing` - the constant longitude step between consecutive
      nuclei on the ring; NaN on a single-cell pole ring.
    """

    population: np.ndarray
    latitude: FloatArray
    authalic_latitude: FloatArray
    first_longitude: FloatArray
    longitude_spacing: FloatArray


class _LineTrace(NamedTuple):
    """
    One sweep of a line: the cells it passes through and the parameter
    interval each occupies, shared by `cells_from_line` and
    `line_crossings` so the sweep runs once for either.
    """

    start: Cell
    end: Cell
    # (cell, t0, t1) per run of the parameter, in order. A None cell is a
    # stretch lying off the grid, which only a planar segment can have.
    runs: list[tuple["Cell | None", float, float]]
    point_at: Callable[[float], tuple[float, float]]
    # The curve in longitude-latitude. For a planar line this inverts the
    # projection, so it is only called on a run lying in a cell.
    lonlat_at: Callable[[float], tuple[float, float]]
    # The geodesic's length, when the parameter is arc length; None for the
    # straight cases, whose length has to be measured.
    geodesic_length: float | None

    def cells(self) -> list[Cell]:
        """The ordered cells, with the endpoints' own cells guaranteed."""
        out = [self.start]
        for cell, _, _ in self.runs:
            if cell is not None and cell != out[-1]:
                out.append(cell)
        if out[-1] != self.end:
            out.append(self.end)
        return out


class RHEALPixDGGS:
    """
    Represents an rHEALPix DGGS on a given ellipsoid.

    INSTANCE ATTRIBUTES:

    - `ellipsoid` - The underlying ellipsoid (Ellipsoid instance).
    - `N_side` - An integer of size at least 2.
      Each planar cell has N_side x N_side child cells.
    - `(north_square, south_square)` - Integers between 0 and 3 indicating
      the positions of north polar and south polar squares, respectively,
      of the rHEALPix projection used.
    - `max_areal_resolution` - An area measured in square meters that
      upper bounds the area of the smallest ellipsoidal grid cells.
    - `max_resolution` - A nonnegative integer that is the maximum grid
      resolution needed to have ellipsoidal cells of area at most
      `max_areal_resolution`.
    - `uri` - The URI of the DGGRS this grid is: the registered one's, or
      the one given at construction, else None.
    - `child_order` - A dictionary of the ordering (Morton order) of child
      cells of a cell in terms of the row-column coordinates in the matrix
      of child cells.  Child cell are numbered 0 to `N_side**2 -1` from
      left to right and top to bottom.
    - `ul_vertex` - A dictionary with key-value pairs (c, (x, y)), where
      c is an element of `CELLS0` and (x, y) is the upper left corner point
      of the resolution 0 planar cell c.
    - `atomic_neighbors` - A dictionary with key-value pairs
      (n, {'up': a, 'down': b, 'left': c, 'right': d}),
      where n, a, b, c, and d are elements of `CELLS0` or
      {0, 1, ..., `N_side**2 -1`}.
      Describes the planar (edge) neighbors of cell0 letter / child cell number
      n.

    NOTE:

    Several RHEALPixDGGS methods have the keyword argument 'plane'.
    Setting it to True indicates that all input and output points and cells are
    interpreted as lying in the planar DGGS.
    Setting it to False indicates that they are interpreted as lying in
    the ellipsoidal DGGS.
    """

    def __init__(
        self,
        ellipsoid: Ellipsoid = WGS84_ELLIPSOID,
        N_side: int = 3,
        north_square: int = 0,
        south_square: int = 0,
        max_areal_resolution: float = 1,  # square metres
        uri: str | None = None,
    ) -> None:
        self.N_side = N_side
        self.north_square = north_square % 4  # = 0, 1, 2, or 3.
        self.south_square = south_square % 4  # = 0, 1, 2, or 3.
        self.max_areal_resolution = max_areal_resolution
        # Find the maximum grid resolution needed to have ellipsoidal
        # cells of area at most max_areal_resolution.
        self.max_resolution = int(
            np.ceil(
                np.log(ellipsoid.R_A**2 * (2 * pi / 3) / max_areal_resolution)
                / (2 * np.log(N_side))
            )
        )

        self.ellipsoid = ellipsoid
        self._projection_cache: dict[str, pw.Projection] = {}
        if uri is not None:
            key = "https://" + uri.removeprefix("http://").removeprefix("https://")
            if key in _REGISTERED_GRIDS and self._registered_uri() != key:
                raise ValueError(
                    f"{uri!r} is a registered DGGRS with other parameters; "
                    "build it with RHEALPixDGGS.from_uri"
                )
        self._uri = uri
        self._crs: CRS | None = None

        # Dictionary of the ordering (Morton order) of child cells of a cell
        # in terms of the row-column coordinates in the matrix of child cells.
        # Child cell are numbered 0 to N_side**2 -1 from left to right and top
        # to bottom.
        # Here's a diagram of the ordering and coordinates for N_side=3:
        #
        # 0 | 0 1 2
        # 1 | 3 4 5
        # 2 | 6 7 8
        #   --------
        #     0 1 2
        #
        child_order: dict[tuple[int, int] | int, int | tuple[int, int]] = {}
        for row, col in product(list(range(N_side)), repeat=2):
            order = row * N_side + col
            # Handy to have both coordinates and order as dictionary keys.
            child_order[(row, col)] = order
            child_order[order] = (row, col)
        self.child_order = child_order

        # Store the upper left vertices of the resolution 0 cells
        # in the rHEALPix grid hierarchy for this ellipsoid.
        # The default layout by CELLS0 index is
        #
        # 0
        # 1 2 3 4
        # 5.
        #
        ul_vertex = {  # Location for radius = 1
            CELLS0[0]: (-pi + self.north_square * pi / 2, 3 * pi / 4),
            CELLS0[1]: (-pi, pi / 4),
            CELLS0[2]: (-pi / 2, pi / 4),
            CELLS0[3]: (0, pi / 4),
            CELLS0[4]: (pi / 2, pi / 4),
            CELLS0[5]: (-pi + self.south_square * pi / 2, -pi / 4),
        }
        # Scale up ul_vertex by authalic radius of ellipsoid.
        self.ul_vertex = {}
        for k in list(ul_vertex.keys()):
            self.ul_vertex[k] = tuple(self.ellipsoid.R_A * np.array(ul_vertex[k]))

        # Initialize atomic neighbor relationships among cells.
        # Dictionary of up, right, down, and left neighbors of
        # resolution 0 cells and their subcells 0--(N_side**2 -1),
        # aka the atomic neighbors.
        # Based on the layouts
        #
        #   0
        #   1 2 3 4   (but folded into a cube) and
        #   5
        #
        #   0 1 2
        #   3 4 5
        #   6 7 8   (example for N_side=3).
        #
        # Face-letter keys map to face-letter values; int keys to ints.
        an: dict[str | int, dict[str, str | int]] = {}
        # Neighbors of CELLS0[1], ..., CELLS0[4]
        an[CELLS0[1]] = {
            "left": CELLS0[4],
            "right": CELLS0[2],
            "down": CELLS0[5],
            "up": CELLS0[0],
        }
        an[CELLS0[2]] = {
            "left": CELLS0[1],
            "right": CELLS0[3],
            "down": CELLS0[5],
            "up": CELLS0[0],
        }
        an[CELLS0[3]] = {
            "left": CELLS0[2],
            "right": CELLS0[4],
            "down": CELLS0[5],
            "up": CELLS0[0],
        }
        an[CELLS0[4]] = {
            "left": CELLS0[3],
            "right": CELLS0[1],
            "down": CELLS0[5],
            "up": CELLS0[0],
        }
        # Neighbors of CELLS0[0] and CELLS0[5] depend on
        # volues of north_square and south_square, respectively.
        nn = self.north_square
        an[CELLS0[0]] = {
            "down": CELLS0[(nn + 0) % 4 + 1],
            "right": CELLS0[(nn + 1) % 4 + 1],
            "up": CELLS0[(nn + 2) % 4 + 1],
            "left": CELLS0[(nn + 3) % 4 + 1],
        }
        ss = self.south_square
        an[CELLS0[5]] = {
            "up": CELLS0[(ss + 0) % 4 + 1],
            "right": CELLS0[(ss + 1) % 4 + 1],
            "down": CELLS0[(ss + 2) % 4 + 1],
            "left": CELLS0[(ss + 3) % 4 + 1],
        }

        N = self.N_side
        # Neighbors of 0, 1, ..., N**2 - 1.
        for i in range(N**2):
            an[i] = {
                "left": i - 1,
                "right": i + 1,
                "up": (i - N) % N**2,
                "down": (i + N) % N**2,
            }
        # Adjust left and right edge cases.
        for i in range(0, N**2, N):
            an[i]["left"] = i - 1 + N
        for i in range(N - 1, N**2, N):
            an[i]["right"] = i + 1 - N
        self.atomic_neighbors = an

    def __str__(self) -> str:
        result = ["rHEALPix DGGS:"]
        result.append(f"    N_side = {self.N_side}")
        result.append(f"    north_square = {self.north_square}")
        result.append(f"    south_square = {self.south_square}")
        result.append(f"    max_areal_resolution = {self.max_areal_resolution}")
        result.append(f"    max_resolution = {self.max_resolution}")
        result.append("    ellipsoid:")
        for k, v in sorted(self.ellipsoid.__dict__.items()):
            if k == "phi_0":
                continue
            result.append(" " * 8 + k + " = " + str(v))
        return "\n".join(result)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, RHEALPixDGGS):
            return NotImplemented
        return (
            other is not None
            and self.ellipsoid == other.ellipsoid
            and self.N_side == other.N_side
            and self.north_square == other.north_square
            and self.south_square == other.south_square
            and self.max_resolution == other.max_resolution
        )

    @property
    def uri(self) -> str | None:
        """
        The URI of the DGGRS this grid is: the registered DGGRS's if the
        grid is one, else the `uri` the grid was constructed with, else
        None. The only rHEALPix DGGRS OGC registers is WGS84, ``N_side``
        3, both polar squares 0, central meridian 50 degrees east, whatever
        the angular unit or ``max_areal_resolution``.

        EXAMPLES::

            >>> WGS84_003_OGC.uri
            'https://www.opengis.net/def/dggrs/OGC/1.0/rHEALPix'
            >>> WGS84_003.uri is None
            True
            >>> RHEALPixDGGS(N_side=2, uri="https://example.org/dggrs/n2").uri
            'https://example.org/dggrs/n2'

        """
        return self._registered_uri() or self._uri

    def _registered_uri(self) -> str | None:
        """The URI of the registered DGGRS with this grid's parameters, if any."""
        e = self.ellipsoid
        lon_0 = e.lon_0 if not e.radians else degrees(e.lon_0)
        for uri, g in _REGISTERED_GRIDS.items():
            if (
                not e.sphere
                and isclose(e.a, g.a, rel_tol=1e-12)
                and isclose(e.f, g.f, rel_tol=1e-12)
                and isclose((lon_0 - g.lon_0 + 180) % 360 - 180, 0, abs_tol=1e-9)
                and self.N_side == g.N_side
                and self.north_square == g.north_square
                and self.south_square == g.south_square
            ):
                return uri
        return None

    @property
    def sub_zone_order(self) -> SubZoneOrder:
        """
        The order of the subcells of a cell that this grid's DGGRS
        definition declares: the registered one's for a registered grid,
        else ``"mortonCurve"``, the order of the digits. It is the default
        order of ``Cell.subcells``, ``Cell.sub_zone_index`` and
        ``Cell.sub_zone_at``, and data laid out by position, as in
        DGGS-JSON, must use it.

        EXAMPLES::

            >>> WGS84_003_OGC.sub_zone_order
            'scanline'
            >>> WGS84_003.sub_zone_order
            'mortonCurve'

        """
        uri = self._registered_uri()
        return _REGISTERED_GRIDS[uri].sub_zone_order if uri else "mortonCurve"

    @property
    def crs(self) -> CRS:
        """
        This grid's coordinate reference system as a ``pyproj.CRS``: the
        projected CRS of the rHEALPix projection with this grid's
        ``lon_0`` and polar squares, on WGS 84 (EPSG:4326) when the
        ellipsoid is WGS84 and otherwise on a geographic CRS of the
        ellipsoid. ``crs.to_wkt()`` and ``crs.to_json()`` give the WKT2
        and PROJJSON definitions. The planar coordinates of this package
        are coordinates in this CRS; PROJ's own ``rhealpix`` agrees with
        them to within a few micrometres. ``crs_on`` gives the same CRS
        on a named realisation of the datum.

        EXAMPLES::

            >>> WGS84_003_OGC.crs.name
            'rHEALPix (WGS 84, lon_0=50, north_square=0, south_square=0)'
            >>> WGS84_003_OGC.crs.geodetic_crs.to_authority()
            ('EPSG', '4326')
            >>> [p.name for p in WGS84_003_OGC.crs.coordinate_operation.params]
            ['lon_0', 'north_square', 'south_square']

        """
        if self._crs is None:
            E = self.ellipsoid
            if not E.sphere and E.a == WGS84_A and E.b == WGS84_B:
                base = CRS("EPSG:4326")
            else:
                if E.sphere:
                    name = f"sphere of radius {float(E.R)!r} m"
                    ellipsoid = CustomEllipsoid(
                        name=name, semi_major_axis=E.a, semi_minor_axis=E.b
                    )
                else:
                    name = f"ellipsoid a={float(E.a)!r} m, 1/f={float(1 / E.f)!r}"
                    ellipsoid = CustomEllipsoid(
                        name=name, semi_major_axis=E.a, inverse_flattening=1 / E.f
                    )
                base = GeographicCRS(
                    name=name, datum=CustomDatum(name=name, ellipsoid=ellipsoid)
                )
            self._crs = self.crs_on(base)
        return self._crs

    def crs_on(self, base: CRS | str) -> CRS:
        """
        This grid's CRS (see ``crs``) on the geographic CRS `base`, a
        ``pyproj.CRS`` or anything ``pyproj.CRS`` accepts, for data
        referenced to a named realisation of the datum rather than to the
        ensemble: WGS 84 (G2139) is EPSG:9755, for instance. Raise
        ValueError unless `base` is geographic on this grid's ellipsoid,
        since the projection is defined on that ellipsoid alone.

        EXAMPLES::

            >>> crs = WGS84_003_OGC.crs_on("EPSG:9755")
            >>> crs.geodetic_crs.name
            'WGS 84 (G2139)'
            >>> crs.coordinate_operation == WGS84_003_OGC.crs.coordinate_operation
            True

        """
        base = CRS(base)
        E = self.ellipsoid
        ellipsoid = base.ellipsoid
        if (
            not base.is_geographic
            or ellipsoid is None
            or not isclose(ellipsoid.semi_major_metre, E.a, rel_tol=1e-12)
            or not isclose(ellipsoid.semi_minor_metre, E.b, rel_tol=1e-12)
        ):
            raise ValueError(
                f"{base.name!r} is not a geographic CRS on this grid's ellipsoid"
            )
        lon_0 = degrees(E.lon_0) if E.radians else E.lon_0
        lon_0_text = format(float(lon_0), ".15g")
        squares = f"north_square={self.north_square}, south_square={self.south_square}"
        conversion = CoordinateOperation.from_json_dict(
            {
                "type": "Conversion",
                "name": f"rHEALPix lon_0={lon_0_text}, {squares}",
                "method": {"name": "PROJ rhealpix"},
                "parameters": [
                    {"name": "lon_0", "value": float(lon_0), "unit": "degree"},
                    {
                        "name": "north_square",
                        "value": self.north_square,
                        "unit": "unity",
                    },
                    {
                        "name": "south_square",
                        "value": self.south_square,
                        "unit": "unity",
                    },
                ],
            }
        )
        return ProjectedCRS(
            conversion=conversion,
            geodetic_crs=base,
            name=f"rHEALPix ({base.name}, lon_0={lon_0_text}, {squares})",
        )

    @property
    def codespace(self) -> str | None:
        """
        The namespace that makes this grid's zone identifiers globally
        unique: the URI of its DGGRS definition, OGC's for the registered
        grid and the `uri` given at construction for any other, which
        should resolve to that grid's definition. None for a grid given
        no URI, which then has no codespace for exchange. See the
        conformance chapter of the documentation.

        EXAMPLES::

            >>> WGS84_003_OGC.codespace
            'https://www.opengis.net/def/dggrs/OGC/1.0/rHEALPix'
            >>> WGS84_003.codespace is None
            True

        """
        return self.uri

    def to_dggrs_definition(
        self, title: str = "rHEALPix", description: str | None = None
    ) -> dict[str, Any]:
        """
        This grid's DGGRS definition in the schema of OGC API - DGGS, as a
        JSON-serialisable dict: the document the grid's ``uri`` should
        resolve to, and for the registered grid the one OGC publishes.
        `description` defaults to a summary of the parameters.

        EXAMPLES::

            >>> import json
            >>> d = WGS84_003_OGC.to_dggrs_definition()
            >>> d["uri"]
            'https://www.opengis.net/def/dggrs/OGC/1.0/rHEALPix'
            >>> d["dggh"]["definition"]["projString"]
            '+proj=rhealpix +lon_0=50 +ellps=WGS84'
            >>> d["dggh"]["parameters"]["orientation"]["latitude"]
            -41.93785391016014
            >>> d["zirs"]["textZIRS"]["type"], d["subZoneOrder"]["type"]
            ('hierarchicalConcatenation', 'scanline')
            >>> sorted(json.loads(json.dumps(WGS84_002.to_dggrs_definition())))
            ['description', 'dggh', 'subZoneOrder', 'title', 'zirs']

        """
        E = self.ellipsoid
        N = self.N_side
        lon_0 = degrees(E.lon_0) if E.radians else E.lon_0
        phi_0 = degrees(E.phi_0) if E.radians else E.phi_0
        lon_0_text = format(float(lon_0), ".15g")
        if E.sphere:
            ellipsoid = f"+R={float(E.R)!r}"
            ellipsoid_name = f"a sphere of radius {float(E.R)!r} m"
        elif E.a == WGS84_A and E.b == WGS84_B:
            ellipsoid = "+ellps=WGS84"
            ellipsoid_name = "the WGS84 ellipsoid"
        else:
            ellipsoid = f"+a={float(E.a)!r} +rf={float(1 / E.f)!r}"
            ellipsoid_name = f"the ellipsoid {ellipsoid}"
        proj = f"+proj=rhealpix +lon_0={lon_0_text} {ellipsoid}"
        if self.north_square or self.south_square:
            proj += (
                f" +north_square={self.north_square} +south_square={self.south_square}"
            )
        squares = (
            f"polar squares at positions {self.north_square} and {self.south_square}"
        )
        if N in INDEX_STRING_N_SIDES:
            text = (
                "The indexing is hierarchical, starting at level 0 with the letters "
                "N and S for the north and south polar zones and O, P, Q, R for "
                f"the equatorial band. Each refined level adds one digit from 0 to "
                f"{N * N - 1} in row-major order from top to bottom and left to right."
            )
        else:
            text = (
                "The indexing is hierarchical, starting at level 0 with the letters "
                "N and S for the north and south polar zones and O, P, Q, R for "
                f"the equatorial band. Each refined level adds one integer from 0 to "
                f"{N * N - 1} in row-major order from top to bottom and left to "
                "right; the text form lists the letter and the integers separated "
                "by commas within parentheses, as (N, 10, 15)."
            )
        orders = {
            "mortonCurve": "the order of the identifier digits, a Morton curve "
            "through the sub-zones",
            "scanline": "row-major, top-to-bottom, left-to-right scanlines "
            "throughout the entire parent zone",
            "hilbertCurve": "a Hilbert curve through the sub-zones",
            "spiralFromCenter": "a spiral outward from the centre sub-zone",
        }
        if description is None:
            description = (
                f"An rHEALPix Discrete Global Grid Reference System using a "
                f"refinement ratio of {N * N}, the prime meridian at {lon_0_text}\u00b0 "
                f"East, {ellipsoid_name}, {squares}, hierarchical "
                f"indexing with level 0 zones named N,O,P,Q,R,S and a sub-zone "
                f"ordering using {orders[self.sub_zone_order]}."
            )
        strategy = ["nestedChildCell"]
        if N % 2:
            # An odd N_side puts a child's nucleus on its parent's.
            strategy.append("nodeCentredChildCell")
        definition: dict[str, Any] = {
            "title": title,
            "description": description,
        }
        if self.uri is not None:
            definition["uri"] = self.uri
        definition["dggh"] = {
            "definition": {
                "spatialDimensions": 2,
                "temporalDimensions": 0,
                "crs": self.crs.to_json_dict(),
                "projString": proj,
                "basePolyhedron": "cube",
                "refinementRatio": N * N,
                "refinementStrategy": strategy,
                "constraints": {"cellAxisAligned": True, "cellEqualSized": True},
                "zoneTypes": ["square"],
            },
            "parameters": {
                "ellipsoid": (
                    "[EPSG:7030]" if ellipsoid == "+ellps=WGS84" else ellipsoid
                ),
                "orientation": {
                    "description": (
                        f"Prime meridian set to {lon_0_text}\u00b0 East, with two "
                        "corners of the cube positioned at this longitude and "
                        "latitudes corresponding to the extremities of the "
                        "equatorial band at \u00b1 arcsin(2/3) authalic latitude "
                        f"(~{float(phi_0)!r} geodetic)"
                    ),
                    "latitude": -float(phi_0),
                    "longitude": float(lon_0),
                    "azimuth": 0,
                },
            },
        }
        definition["zirs"] = {
            "textZIRS": {"description": text, "type": "hierarchicalConcatenation"},
            "uint64ZIRS": {
                "description": (
                    "A 64-bit integer with the 30 least significant bits "
                    "corresponding to a column, the next 29 bits to a row, and "
                    "the 5 most significant bits to the level of an OGC 2D Tile "
                    "Matrix Set identifier, with the north and south polar faces "
                    f"at positions {self.north_square} and {self.south_square}."
                ),
                "type": "ogc2DTMSHexLevelRowCol",
            },
        }
        definition["subZoneOrder"] = {
            "description": f"Sub-zones are ordered by {orders[self.sub_zone_order]}.",
            "type": self.sub_zone_order,
        }
        return definition

    @classmethod
    def from_dggrs_definition(
        cls,
        document: dict[str, Any] | str,
        radians: bool = False,
        max_areal_resolution: float = 1,
    ) -> "RHEALPixDGGS":
        """
        Build a grid from the dict or JSON text produced by
        ``to_dggrs_definition``. The refinement ratio gives ``N_side`` and
        the PROJ string gives the ellipsoid, meridian and polar squares.
        As with ``from_uri``, the angular unit and area limit are local
        choices, not part of the definition. Raise ValueError if the
        declared sub-zone order disagrees with the grid. No URI is fetched.

        EXAMPLES::

            >>> d = WGS84_003_OGC.to_dggrs_definition()
            >>> RHEALPixDGGS.from_dggrs_definition(d) == WGS84_003_OGC
            True

        """
        data = json.loads(document) if isinstance(document, str) else document
        try:
            definition = data["dggh"]["definition"]
            ratio = definition["refinementRatio"]
            proj = definition["projString"]
        except (KeyError, TypeError) as exc:
            raise ValueError(
                "Expected a DGGRS definition with refinementRatio and projString"
            ) from exc
        if not isinstance(ratio, int) or ratio < 4 or isqrt(ratio) ** 2 != ratio:
            raise ValueError("refinementRatio must be the square of an integer >= 2")
        if not isinstance(proj, str) or not proj.strip():
            raise ValueError("Expected an rHEALPix projString")
        params: dict[str, str] = {}
        for token in proj.split():
            key, _, value = token.partition("=")
            if not key.startswith("+") or not value or key in params:
                raise ValueError(f"Invalid or repeated PROJ parameter: {token}")
            params[key] = value
        if params.pop("+proj", None) != "rhealpix":
            raise ValueError("Expected +proj=rhealpix")
        north = int(params.pop("+north_square", "0"))
        south = int(params.pop("+south_square", "0"))
        if north not in range(4) or south not in range(4):
            raise ValueError("Polar square positions must be between 0 and 3")
        lon = float(params.pop("+lon_0", "0"))
        if not isfinite(lon):
            raise ValueError("Expected a finite central meridian")
        if radians:
            lon = float(np.deg2rad(lon))
        if params == {"+ellps": "WGS84"}:
            ellipsoid = Ellipsoid(lon_0=lon, radians=radians)
        elif params.keys() == {"+R"}:
            radius = float(params["+R"])
            if not isfinite(radius) or radius <= 0:
                raise ValueError("Expected a positive sphere radius")
            ellipsoid = Ellipsoid(R=radius, lon_0=lon, radians=radians)
        elif params.keys() == {"+a", "+rf"}:
            a, rf = float(params["+a"]), float(params["+rf"])
            if not (isfinite(a) and a > 0 and isfinite(rf) and rf > 1):
                raise ValueError("Invalid semimajor axis or inverse flattening")
            ellipsoid = Ellipsoid(a=a, f=1 / rf, lon_0=lon, radians=radians)
        else:
            raise ValueError("Unsupported rHEALPix PROJ parameters")
        uri = data.get("uri")
        if uri is not None and not isinstance(uri, str):
            raise ValueError("Expected a DGGRS URI string")
        grid = cls(
            ellipsoid,
            N_side=isqrt(ratio),
            north_square=north,
            south_square=south,
            max_areal_resolution=max_areal_resolution,
            uri=uri,
        )
        if "subZoneOrder" in data:
            order = data["subZoneOrder"]
            if not isinstance(order, dict) or order.get("type") != grid.sub_zone_order:
                raise ValueError("subZoneOrder does not match the grid")
        return grid

    @classmethod
    def from_uri(
        cls, uri: str, radians: bool = False, max_areal_resolution: float = 1
    ) -> "RHEALPixDGGS":
        """
        The registered DGGRS with URI `uri`, in degrees or, if `radians`,
        radians. The ``http`` form of the URI is accepted too. Raise
        ValueError for a URI that names no registered rHEALPix DGGRS.

        EXAMPLES::

            >>> rdggs = RHEALPixDGGS.from_uri(
            ...     "https://www.opengis.net/def/dggrs/OGC/1.0/rHEALPix"
            ... )
            >>> rdggs.ellipsoid.lon_0, rdggs.N_side
            (50, 3)

        """
        key = "https://" + uri.removeprefix("http://").removeprefix("https://")
        if key not in _REGISTERED_GRIDS:
            raise ValueError(
                f"{uri!r} is not a registered rHEALPix DGGRS; "
                f"known: {', '.join(_REGISTERED_GRIDS)}"
            )
        g = _REGISTERED_GRIDS[key]
        lon_0 = np.deg2rad(g.lon_0) if radians else g.lon_0
        return cls(
            Ellipsoid(a=g.a, f=g.f, lon_0=lon_0, radians=radians),
            N_side=g.N_side,
            north_square=g.north_square,
            south_square=g.south_square,
            max_areal_resolution=max_areal_resolution,
        )

    @overload
    def healpix(
        self, u: float, v: float, inverse: bool = ...
    ) -> tuple[float, float]: ...

    @overload
    def healpix(
        self, u: FloatArray, v: FloatArray, inverse: bool = ...
    ) -> tuple[FloatArray, FloatArray]: ...

    def healpix(
        self, u: float | FloatArray, v: float | FloatArray, inverse: bool = False
    ) -> tuple[float, float] | tuple[FloatArray, FloatArray]:
        """
        Return the HEALPix projection of point `(u, v)` (or its inverse if
        `inverse` = True) appropriate to this rHEALPix DGGS. `u` and `v` may
        be floats or numpy arrays of a common shape; arrays are projected in
        one pass and come back as a pair of float64 arrays.

        EXAMPLES::

            >>> from rhealpixdggs.utils import my_round
            >>> rdggs = UNIT_003_RADIANS
            >>> print(tuple(x.tolist() for x in my_round(rdggs.healpix(-pi, pi/2), 14)))
            (-2.35619449019234, 1.5707963267949)
            >>> x, y = rdggs.healpix(np.array([-pi, 0.0]), np.array([pi/2, 0.0]))
            >>> print(x.round(14).tolist(), y.round(14).tolist())
            [-2.35619449019234, 0.0] [1.5707963267949, 0.0]

        NOTE:

        Uses ``pj_healpix`` instead of the PROJ.4 version of HEALPix.
        """
        if "healpix" not in self._projection_cache:
            self._projection_cache["healpix"] = pw.Projection(
                ellipsoid=self.ellipsoid, proj="healpix"
            )
        return self._projection_cache["healpix"](u, v, inverse=inverse)

    @overload
    def rhealpix(
        self, u: float, v: float, inverse: bool = ..., region: str = ...
    ) -> tuple[float, float]: ...

    @overload
    def rhealpix(
        self, u: FloatArray, v: FloatArray, inverse: bool = ..., region: str = ...
    ) -> tuple[FloatArray, FloatArray]: ...

    def rhealpix(
        self,
        u: float | FloatArray,
        v: float | FloatArray,
        inverse: bool = False,
        region: str = "none",
    ) -> tuple[float, float] | tuple[FloatArray, FloatArray]:
        """
        Return the rHEALPix projection of the point `(u, v)` (or its inverse if
        `inverse` = True) appropriate to this rHEALPix DGGS. `u` and `v` may
        be floats or numpy arrays of a common shape; arrays are projected in
        one pass and come back as a pair of float64 arrays. `region` hints
        that every point lies in that region of the planar image (see
        ``pj_rhealpix.rhealpix_ellipsoid``).

        EXAMPLES::

            >>> from rhealpixdggs.utils import my_round
            >>> rdggs = UNIT_003_RADIANS
            >>> print(tuple(x.tolist() for x in my_round(rdggs.rhealpix(0, pi/3), 14)))
            (-1.858272006684, 2.06871881030324)
            >>> x, y = rdggs.rhealpix(np.array([0.0, 0.0]), np.array([pi/3, 0.0]))
            >>> print(x.round(14).tolist(), y.round(14).tolist())
            [-1.858272006684, 0.0] [2.06871881030324, 0.0]

        NOTE:

        Uses ``pj_rhealpix`` instead of the PROJ.4 version of rHEALPix.
        """
        if region not in self._projection_cache:
            self._projection_cache[region] = pw.Projection(
                ellipsoid=self.ellipsoid,
                proj="rhealpix",
                north_square=self.north_square,
                south_square=self.south_square,
                region=region,
            )
        return self._projection_cache[region](u, v, inverse=inverse)

    def combine_triangles(
        self, u: float, v: float, inverse: bool = False, region: str = "none"
    ) -> tuple[float, float]:
        """
        Return the combine_triangles() transformation of the point `(u, v)`
        (or its inverse if `inverse` = True) appropriate to the underlying
        ellipsoid.
        It maps the HEALPix projection to the rHEALPix projection.

        EXAMPLES::

            >>> from rhealpixdggs.utils import my_round
            >>> rdggs = UNIT_003
            >>> p = (0, 0)
            >>> q = (-pi/4, pi/2)
            >>> print(tuple(x.tolist() for x in rdggs.combine_triangles(*p)))
            (0.0, 0.0)
            >>> print(tuple(x.tolist() for x in my_round(rdggs.combine_triangles(*q), 14)))
            (-2.35619449019234, 1.5707963267949)
        """
        R_A = self.ellipsoid.R_A
        ns = self.north_square
        ss = self.south_square
        # Scale down.
        u, v = np.array((u, v)) / R_A
        # Combine triangles.
        if region != "equatorial":
            u, v = pjr.combine_triangles(
                u, v, inverse=inverse, north_square=ns, south_square=ss
            )
        # Scale up.
        return tuple(R_A * np.array((u, v)))

    def triangle(
        self, x: float, y: float, inverse: bool = True
    ) -> tuple[int | None, str]:
        """
        If `inverse` = False, then assume `(x,y)` lies in the image of the
        HEALPix projection that comes with this DGGS, and
        return the number of the HEALPix polar triangle (0, 1, 2, 3, or None)
        and the region ('north_polar', 'south_polar', or 'equatorial') that
        `(x, y)` lies in.
        If `inverse` = True, then assume `(x, y)` lies in the image of
        the rHEALPix projection that comes with this DGGS, map `(x, y)`
        to its HEALPix image (x', y'), and return the number of the HEALPix
        polar triangle and the region that (x', y') lies in.
        If `(x, y)` lies in the equatorial region, then the triangle number
        returned is None.

        OUTPUT:

        The pair (triangle_number, region).

        NOTES:

        This is a wrapper for pjr.triangle().

        EXAMPLES::

            >>> rdggs = RHEALPixDGGS()
            >>> c = rdggs.cell(['N', 7])
            >>> print(rdggs.triangle(*c.nucleus(), inverse=True))
            (0, 'north_polar')

            >>> c = rdggs.cell(['N', 3])
            >>> print(rdggs.triangle(*c.nucleus(), inverse=True))
            (3, 'north_polar')

            >>> c = rdggs.cell(['P', 3])
            >>> print(rdggs.triangle(*c.nucleus(), inverse=True))
            (None, 'equatorial')

            >>> c = rdggs.cell(['S', 5, 2])
            >>> print(rdggs.triangle(*c.nucleus(), inverse=True))
            (1, 'south_polar')

        """
        R_A = self.ellipsoid.R_A
        ns = self.north_square
        ss = self.south_square
        # Scale down.
        x, y = np.array((x, y)) / R_A
        # Get triangle.
        return pjr.triangle(x, y, inverse=inverse, north_square=ns, south_square=ss)

    def xyz(
        self, u: float, v: float, lonlat: bool = False
    ) -> tuple[float, float, float]:
        """
        Given a point `(u, v)` in the planar image of the rHEALPix projection,
        project it back to the ellipsoid and return its 3D rectangular
        coordinates.
        If `lonlat` = True, then assume `(u, v)` is a longitude-latitude
        point.

        EXAMPLES::

            >>> from rhealpixdggs.utils import my_round
            >>> rdggs = UNIT_003_RADIANS
            >>> print(tuple(x.tolist() for x in my_round(rdggs.xyz(0, pi/4, lonlat=True), 14)))
            (0.70710678118655, 0.0, 0.70710678118655)
        """
        if lonlat:
            lam, phi = u, v
        else:
            lam, phi = self.rhealpix(u, v, inverse=True)
        return self.ellipsoid.xyz(lam, phi)

    def xyz_cube(
        self, u: float, v: float, lonlat: bool = False
    ) -> tuple[float, float, float]:
        """
        Given a point `(u, v)` in the planar version of this rHEALPix DGGS,
        fold the rHEALPix image into a cube centered at the origin,
        and return the resulting point's 3D rectangular coordinates.
        If `lonlat` = True, then assume `(u, v)` is a longitude-latitude
        point.

        EXAMPLES::

            >>> from rhealpixdggs.utils import my_round
            >>> rdggs = UNIT_003
            >>> print(tuple(x.tolist() for x in my_round(rdggs.xyz_cube(0, 0), 14)))
            (0.78539816339745, 0.0, -0.78539816339745)

        """
        if lonlat:
            x, y = self.rhealpix(u, v)
        else:
            x, y = u, v
        w = self.cell_width(0)
        north = self.north_square
        south = self.south_square
        # Shift rHEALPix projection (with (x, y) in it) so that cell O
        # has downleft corner (0, 0).
        x, y = np.array((x, y)) + np.array((2 * w, w / 2))
        q: tuple[float, float, float]
        # Fold projection.
        if y < 0:
            # S
            x += -south * w
            if south == 0:
                q = (x, 0, y)
            elif south == 1:
                q = (y + w, 0, -x)
            elif south == 2:
                q = (w - x, 0, -y - w)
            else:
                q = (-y, 0, x - w)
        elif y > w:
            # N
            x += -north * w
            if north == 0:
                q = (x, w, -y + w)
            elif north == 1:
                q = (-y + 2 * w, w, -x)
            elif north == 2:
                q = (-x + w, w, y - 2 * w)
            else:
                q = (y - w, w, x - w)
        elif x < w:
            # O
            q = (x, y, 0)
        elif (x >= w) and (x < 2 * w):
            # P
            x += -w
            q = (w, y, -x)
        elif (x >= 2 * w) and (x < 3 * w):
            # Q
            x += -2 * w
            q = (w - x, y, -w)
        else:
            # R
            x += -3 * w
            q = (0, y, x - w)
        # Translate the cube's center to (0, 0).
        centered = np.array(q) + (w / 2) * np.array((-1, -1, 1))
        return tuple(centered)

    def cell(
        self,
        suid: list[str | int] | tuple[str | int, ...] | None = None,
        level_order_index: int | None = None,
        post_order_index: int | None = None,
    ) -> Cell:
        """
        Return a cell (Cell instance) of this DGGS either from its ID or
        from its resolution and index.

        EXAMPLES::

            >>> rdggs = RHEALPixDGGS()
            >>> c = rdggs.cell(('N', 4, 5))
            >>> print(isinstance(c, Cell))
            True
            >>> print(c)
            N45

        """
        return Cell(self, suid, level_order_index, post_order_index)

    def grid(self, resolution: int) -> Iterator[Cell]:
        """
        Generator function for all the cells at resolution `resolution`.

        EXAMPLES::

            >>> rdggs = RHEALPixDGGS()
            >>> grid0 = rdggs.grid(0)
            >>> print([str(x) for x in grid0])
            ['N', 'O', 'P', 'Q', 'R', 'S']

        """
        suid = [CELLS0[0]] + [0 for i in range(resolution)]
        c = self.cell(suid)
        yield c
        cs = c.successor(resolution)
        while cs:
            yield cs
            cs = cs.successor(resolution)

    def num_cells(
        self, res_1: int, res_2: int | None = None, subcells: bool = False
    ) -> int:
        """
        Return the number of cells of resolutions `res_1` to `res_2`
        (inclusive).
        Assume `res_1 <= res_2`.
        If `subcells` = True, then return the number of subcells at resolutions
        `res_1` to `res_2` (inclusive) of a cell at resolution `res_1`.
        If `res_2=None` and `subcells=False, then return the number of
        cells at resolution `res_1`.
        If `res_2=None` and `subcells` = True, then return the number of
        subcells from resolution `res_1` to resolution `self.max_resolution`.

        EXAMPLES::

            >>> rdggs = RHEALPixDGGS()
            >>> rdggs.num_cells(0)
            6
            >>> rdggs.num_cells(0, 1)
            60
            >>> rdggs.num_cells(0, subcells=True)
            231627523606480
            >>> rdggs.num_cells(0, 1, subcells=True)
            10
            >>> rdggs.num_cells(5, 6, subcells=True)
            10

        """
        k = self.N_side**2
        if subcells:
            if (res_2 is None) or (res_2 < res_1):
                res_2 = self.max_resolution
            num = int((k ** (res_2 - res_1 + 1) - 1) / (k - 1))
        else:
            if (res_2 is None) or (res_2 < res_1):
                res_2 = res_1
            num = int(6 * (k ** (res_2 + 1) - k**res_1) / (k - 1))
        return num

    @overload
    def cell_width(self, resolution: int, plane: Literal[True] = ...) -> float: ...

    @overload
    def cell_width(self, resolution: int, plane: Literal[False]) -> None: ...

    @overload
    def cell_width(self, resolution: int, plane: bool) -> float | None: ...

    def cell_width(self, resolution: int, plane: bool = True) -> float | None:
        """
        Return the width of a planar cell at the given resolution.
        If `plane` = False, then return None,
        because the ellipsoidal cells don't have constant width.

        EXAMPLES::

            >>> rdggs = UNIT_003
            >>> print(rdggs.cell_width(0) == pi/2)
            True
            >>> print(rdggs.cell_width(1) == pi/6)
            True

        """
        if plane:
            return self.ellipsoid.R_A * (pi / 2) * self.N_side ** (-resolution)
        return None

    def cell_area(self, resolution: int, plane: bool = True) -> float:
        """
        Return the area of a planar or ellipsoidal cell at the given
        resolution.

        EXAMPLES::

            >>> rdggs = UNIT_003
            >>> a = rdggs.cell_area(1)
            >>> print(a == (pi/6)**2)
            True
            >>> print(rdggs.cell_area(1, plane=False) == 8/(3*pi)*a)
            True

        """
        w = self.cell_width(resolution)
        if plane:
            return w**2
        else:
            return 8 / (3 * pi) * w**2

    def area_error_budget(self) -> dict[int, dict]:
        """
        Return an analytical error budget for cell area equality testing at
        each resolution from 0 to ``max_resolution``.

        rHEALPix is theoretically equal-area: all cells at a given resolution
        have identical area by construction.  Floating-point arithmetic
        introduces a small representational error when that area is computed;
        this method exposes it so callers can apply a principled tolerance when
        testing whether two computed cell areas should be considered equal.

        The tolerance is derived analytically by tracing the rounding errors
        through ``cell_area(r, plane=False) = 8/(3π) × (R_A × π/2 × N_side⁻ʳ)²``:

        * ``N_side⁻ʳ``         — one division of an exact integer, ≤ ε rel. error
        * ``R_A × (π/2)``      — two multiplications, ≤ 2ε
        * ``× N_side⁻ʳ``       — one more multiplication, ≤ 3ε cumulative
        * squaring (``w²``)    — doubles rel. error, ≤ 7ε
        * ``8/(3π) × w²``      — two multiplications and one division, ≤ 10ε

        The relative tolerance is therefore bounded by 10 × machine epsilon
        regardless of resolution.

        Returns a ``dict`` keyed by resolution.  Each value is a ``dict`` with:

        ``cell_area_m2``
            Theoretical equal area per cell in square metres.
        ``abs_tolerance``
            Absolute area tolerance (m²) for equal-area comparisons.
        ``rel_tolerance``
            Relative tolerance (dimensionless); constant across resolutions.

        EXAMPLES::

            >>> rdggs = WGS84_003
            >>> budget = rdggs.area_error_budget()
            >>> all(r in budget for r in range(rdggs.max_resolution + 1))
            True
            >>> budget[0]['cell_area_m2'] > budget[1]['cell_area_m2']
            True
            >>> budget[0]['rel_tolerance'] == budget[1]['rel_tolerance']
            True

        """
        import sys

        # Conservative upper bound: 10 rounding steps in the area formula.
        # See docstring for the derivation.
        rel_tol = 10 * sys.float_info.epsilon
        budget = {}
        for r in range(self.max_resolution + 1):
            area = self.cell_area(r, plane=False)
            budget[r] = {
                "cell_area_m2": area,
                "abs_tolerance": area * rel_tol,
                "rel_tolerance": rel_tol,
            }
        return budget

    def interval(self, a: Cell, b: Cell) -> Iterator[Cell]:
        """
        Generator function for all the resolution
        `max(a.resolution, b.resolution)` cells between cell
        `a` and cell `b` (inclusive and with respect to the
        postorder ordering on cells).
        Note that `a` and `b` don't have to lie at the same resolution.

        EXAMPLES::

            >>> rdggs = RHEALPixDGGS()
            >>> a = rdggs.cell(('N', 1))
            >>> b = rdggs.cell(('N',))
            >>> print([str(c) for c in list(rdggs.interval(a, b))])
            ['N1', 'N2', 'N3', 'N4', 'N5', 'N6', 'N7', 'N8']

        """
        # Choose the starting cell, which might not be A.
        assert a.resolution is not None and b.resolution is not None
        resolution = max(a.resolution, b.resolution)
        if a.resolution < resolution:
            cell = a.successor(resolution)
        else:
            cell = Cell(self, a.suid[: resolution + 1])
        while cell is not None and cell <= b:
            yield cell
            cell = cell.successor(resolution)

    def cell_from_point(
        self, resolution: int, p: tuple[float, float], plane: bool = True
    ) -> Cell | None:
        """
        Return the resolution `resolution` cell that contains the point `p`.
        If `plane` = True, then `p` and the output cell lie in the
        planar DGGS.
        Otherwise, `p` and the output cell lie in the ellipsoidal DGGS.

        EXAMPLES::

            >>> rdggs = RHEALPixDGGS()
            >>> p = (0, 0)
            >>> c = rdggs.cell_from_point(1, p)
            >>> print(c)
            Q3
            >>> rdggs = RHEALPixDGGS(N_side=15)
            >>> p = (80, -20)
            >>> c = rdggs.cell_from_point(1, p, plane=False)
            >>> print(c)
            (Q, 178)

        """
        # Get the rectangular coordinates of p.
        if plane:
            x, y = p
        else:
            x, y = self.rhealpix(*p)

        # Determine the resolution 0 cell c0 that (x, y) lies in,
        # since resolution 0 cells are anamolous.
        ns = self.north_square
        ss = self.south_square
        R = self.ellipsoid.R_A
        if (
            y > R * pi / 4
            and y < R * 3 * pi / 4
            and x > R * (-pi + ns * (pi / 2))
            and x < R * (-pi / 2 + ns * (pi / 2))
        ):
            s0 = CELLS0[0]
        elif (
            y > -R * 3 * pi / 4
            and y < -R * pi / 4
            and x > R * (-pi + ss * (pi / 2))
            and x < R * (-pi / 2 + ss * (pi / 2))
        ):
            s0 = CELLS0[5]
        elif y >= -R * pi / 4 and y <= R * pi / 4 and x >= -R * pi and x < -R * pi / 2:
            s0 = CELLS0[1]
        elif y >= -R * pi / 4 and y <= R * pi / 4 and x >= -R * pi / 2 and x < 0:
            s0 = CELLS0[2]
        elif y >= -R * pi / 4 and y <= R * pi / 4 and x >= 0 and x < R * pi / 2:
            s0 = CELLS0[3]
        elif y >= -R * pi / 4 and y <= R * pi / 4 and x >= R * pi / 2 and x < R * pi:
            s0 = CELLS0[4]
        else:
            # (x, y) doesn't lie in the DGGS.
            return None

        suid: list[str | int] = [s0]
        if resolution == 0:
            # Done.
            return Cell(self, suid)

        # Compute the horizontal and vertical distances between (x, y) and
        # the ul_vertex of c0 as fractions of the width of c0.
        w = self.cell_width(0)
        dx = abs(x - self.ul_vertex[s0][0]) / w
        dy = abs(y - self.ul_vertex[s0][1]) / w
        if dx == 1:
            # This case is analytically impossible
            # but, i guess, numerically possible because of rounding errors.
            # Border case. Take a smidgen off dx.
            dx -= 0.5 * self.cell_width(self.max_resolution) / w
        if dy == 1:
            # Border case. Take a smidgen off dy.
            dy -= 0.5 * self.cell_width(self.max_resolution) / w

        N = self.N_side
        # Compute the base N expansions of dx and dy and truncate them
        # at index resolution to get the row and column SUIDs of
        # the resolution resolution cell c containing (x,y).
        suid_row = np.base_repr(int(float(str(dy * N**resolution))), N)
        suid_col = np.base_repr(int(float(str(dx * N**resolution))), N)
        # Using int(float(str(.))) instead of the straightforward int(.),
        # because the latter gave me rounding errors.
        # Prefix with the appropriate amount of zeros.
        suid_row = "0" * (resolution - len(suid_row)) + suid_row
        suid_col = "0" * (resolution - len(suid_col)) + suid_col

        # Use the column and row SUIDs of c to get the SUID of c.
        for i in range(resolution):
            digit = self.child_order[(int(suid_row[i], N), int(suid_col[i], N))]
            suid.append(cast(int, digit))
        return Cell(self, suid)

    def cells_from_points(
        self,
        u: FloatArray,
        v: FloatArray,
        resolution: int,
        plane: bool = True,
    ) -> np.ndarray:
        """
        Return the index strings of the resolution `resolution` cells
        containing the points ``(u[k], v[k])``, as a numpy string array in
        input order: the ``str()`` of ``cell_from_point(resolution, (u[k],
        v[k]), plane=plane)`` for each point, or an empty string where that
        would be None (the point lies outside the planar image). `u` and `v`
        are planar `x` and `y` if `plane` = True, else longitude and
        latitude. The decisions are those of ``cell_from_point``, made for
        every point at once.

        EXAMPLES::

            >>> rdggs = WGS84_003
            >>> lon, lat = np.array([0.0, 174.8]), np.array([0.0, -41.3])
            >>> rdggs.cells_from_points(lon, lat, 3, plane=False).tolist()
            ['Q333', 'R887']
            >>> x, y = np.array([0.0, 1e8]), np.array([0.0, 0.0])
            >>> rdggs.cells_from_points(x, y, 2, plane=True).tolist()
            ['Q33', '']

        """
        x_in, y_in = np.broadcast_arrays(
            np.asarray(u, dtype=np.float64), np.asarray(v, dtype=np.float64)
        )
        if not plane:
            x, y = self.rhealpix(x_in, y_in)
        else:
            x, y = x_in, y_in
        valid, face, digits = self._parse_planar_points(
            x.ravel(), y.ravel(), resolution
        )
        out = np.full(x.size, "", dtype=f"<U{resolution + 1}")
        if valid.any():
            out[valid] = self._format_indices(face[valid], digits[valid], resolution)
        return out.reshape(x_in.shape)

    def _parse_planar_points(
        self, x: FloatArray, y: FloatArray, resolution: int
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        The resolution `resolution` cells containing the planar points
        ``(x[k], y[k])``, in the form ``_parse_indices`` produces: a validity
        mask (False where no cell contains the point), the base cell as a
        code 0-5 (-1 where invalid) and the digits as an int64 array of
        ``max(resolution, 1)`` columns (zero beyond the resolution and where
        invalid).
        """
        count = x.size
        ns, ss = self.north_square, self.south_square
        R = self.ellipsoid.R_A
        # The resolution 0 cell of each point, by cell_from_point's tests in
        # its order (strict at the polar squares' edges, half-open along the
        # equatorial band); -1 where none matches.
        band = (y >= -R * pi / 4) & (y <= R * pi / 4)
        tests = [
            (y > R * pi / 4)
            & (y < R * 3 * pi / 4)
            & (x > R * (-pi + ns * (pi / 2)))
            & (x < R * (-pi / 2 + ns * (pi / 2))),
            (y > -R * 3 * pi / 4)
            & (y < -R * pi / 4)
            & (x > R * (-pi + ss * (pi / 2)))
            & (x < R * (-pi / 2 + ss * (pi / 2))),
            band & (x >= -R * pi) & (x < -R * pi / 2),
            band & (x >= -R * pi / 2) & (x < 0),
            band & (x >= 0) & (x < R * pi / 2),
            band & (x >= R * pi / 2) & (x < R * pi),
        ]
        codes = [0, 5, 1, 2, 3, 4]
        face = np.full(count, -1, dtype=np.int64)
        for test, code in zip(reversed(tests), reversed(codes), strict=True):
            face[test] = code
        valid = face >= 0
        digits = np.zeros((count, max(resolution, 1)), dtype=np.int64)
        # Offsets from the base cell's corner as fractions of its width,
        # nudged off exactly 1, then truncated to base-N digits; a fraction
        # that rounds up to N**resolution keeps only its leading digits, as
        # the string slicing in cell_from_point does.
        if valid.any() and resolution > 0:
            N = self.N_side
            w = self.cell_width(0)
            corners = np.array([self.ul_vertex[letter] for letter in CELLS0])
            dx = np.abs(x[valid] - corners[face[valid], 0]) / w
            dy = np.abs(y[valid] - corners[face[valid], 1]) / w
            smidgen = 0.5 * self.cell_width(self.max_resolution) / w
            dx = np.where(dx == 1, dx - smidgen, dx)
            dy = np.where(dy == 1, dy - smidgen, dy)
            col_index = (dx * N**resolution).astype(np.int64)
            row_index = (dy * N**resolution).astype(np.int64)
            col_index = np.where(col_index >= N**resolution, col_index // N, col_index)
            row_index = np.where(row_index >= N**resolution, row_index // N, row_index)
            powers = N ** np.arange(resolution - 1, -1, -1)
            col = (col_index[:, None] // powers) % N
            row = (row_index[:, None] // powers) % N
            digits[valid] = row * N + col
        return valid, face, digits

    def _format_indices(
        self, face: np.ndarray, digits: np.ndarray, resolution: int
    ) -> np.ndarray:
        """
        The index strings of valid cells given as base cell codes and digit
        rows, all of resolution `resolution` (digit columns beyond it are
        ignored: ``_parse_planar_points`` always yields at least one).
        """
        return _format_indices(face, digits, resolution, self.N_side)

    def cells_in_box(
        self,
        resolution: int,
        ul: tuple[float, float],
        dr: tuple[float, float],
        plane: bool = True,
    ) -> np.ndarray:
        """
        Return the index strings, as a numpy string array in no particular
        order, of every resolution `resolution` cell whose planar square
        meets the planar image of the axis-aligned box with upper-left
        vertex `ul` and lower-right vertex `dr` -- a planar rectangle if
        `plane` = True, else a longitude-latitude quadrangle -- plus a
        one-cell margin around that image. The set is a superset of the
        cells ``cells_from_region`` returns for the same box, computed
        without constructing ``Cell`` objects, and is meant as the candidate
        set for tests such as ``rhp_wrappers.polyfill``'s.

        The image of a longitude-latitude box is bounded by the images of
        its edges: parallels map to horizontal lines in the equatorial
        region and to segments of concentric squares in the polar regions,
        meridians to vertical lines or to straight rays to the pole. The
        box is therefore split at the region boundaries ``+/-phi_0`` and, in
        the equatorial band, at the meridian opposite ``lon_0`` where the
        planar image wraps; each part's planar bounding box is that of its
        projected corners and of the points where the polar squares'
        diagonal meridians cross its latitude edges. A part reaching a pole
        or spanning all longitudes is the whole polar square.

        EXAMPLES::

            >>> rdggs = WGS84_003
            >>> found = set(rdggs.cells_in_box(1, (0, 60), (90, 0), plane=False))
            >>> rows = rdggs.cells_from_region(1, (0, 60), (90, 0), plane=False)
            >>> set(str(c) for row in rows for c in row) <= found
            True
            >>> sorted(rdggs.cells_in_box(0, (0, 60), (90, 0), plane=False).tolist())
            ['N', 'O', 'P', 'Q', 'R']

        """
        boxes = self._candidate_boxes(ul, dr, plane)
        found = [
            self._format_indices(face, digits, resolution)
            for face, digits in self._lattice_cells(boxes, resolution)
        ]
        if not found:
            return np.array([], dtype="<U1")
        return np.unique(np.concatenate(found))

    def _candidate_boxes(
        self, ul: tuple[float, float], dr: tuple[float, float], plane: bool
    ) -> list[tuple[float, float, float, float]]:
        """
        Planar boxes ``(x1, x2, y1, y2)`` whose union contains the planar
        image of the box with upper-left vertex `ul` and lower-right vertex
        `dr` (a planar rectangle if `plane`, else a longitude-latitude
        quadrangle), as ``cells_in_box`` describes.
        """
        R = self.ellipsoid.R_A
        boxes: list[tuple[float, float, float, float]] = []
        if plane:
            boxes.append((ul[0], dr[0], dr[1], ul[1]))
        else:
            half = self.ellipsoid.pi()
            quarter = half / 2
            lon_0 = self.ellipsoid.lon_0
            phi_0 = self.ellipsoid.phi_0
            lon_lo, lon_hi = ul[0], dr[0]
            lat_lo, lat_hi = dr[1], ul[1]
            whole = lon_hi - lon_lo >= 2 * half
            # Meridians whose images are the polar squares' diagonals, and
            # the wrap meridian, as longitudes in the box's range.
            diagonals = [lon_0 + k * quarter for k in range(-8, 9)]
            wrap_meridians = [lon_0 + (2 * k + 1) * half for k in range(-2, 3)]

            def polar(square: str, lo: float, hi: float) -> None:
                if (
                    whole
                    or lo <= -half / 2
                    and square == "S"
                    or hi >= half / 2
                    and square == "N"
                ):
                    x, y = self.ul_vertex[square]
                    boxes.append((x, x + self.cell_width(0), y - self.cell_width(0), y))
                    return
                # Sample strictly inside the polar region: at exactly +/-phi_0
                # the projection uses the equatorial formula, whose image of
                # that parallel is the band's edge, a cut for most longitudes
                # rather than the polar square's perimeter. The margin below
                # covers the nudge.
                nudge = half * 1e-12
                if square == "N":
                    lo = max(lo, phi_0 + nudge)
                else:
                    hi = min(hi, -phi_0 - nudge)
                lons = [lon_lo, lon_hi] + [m for m in diagonals if lon_lo < m < lon_hi]
                pts_lon = np.repeat(np.array(lons, dtype=np.float64), 2)
                pts_lat = np.tile(np.array([lo, hi], dtype=np.float64), len(lons))
                x, y = self.rhealpix(pts_lon, pts_lat)
                boxes.append((x.min(), x.max(), y.min(), y.max()))

            def equatorial(lo: float, hi: float) -> None:
                cuts = (
                    [lon_lo]
                    + [m for m in wrap_meridians if lon_lo < m < lon_hi]
                    + [lon_hi]
                )
                if whole:
                    cuts = [lon_0 - half, lon_0 + half]
                y = self.rhealpix(np.array([lon_lo, lon_lo]), np.array([lo, hi]))[1]
                at_wrap = [m for m in wrap_meridians if abs(m - lon_hi) <= half * 1e-12]
                if at_wrap:
                    cuts[-1] = at_wrap[0]
                for a, b in pairwise(cuts):
                    # x is longitude relative to lon_0, wrapped into
                    # [-pi, pi) and scaled; a piece ending at the wrap
                    # meridian runs to the image's right edge.
                    xa = self.rhealpix(np.array([a]), np.array([lo]))[0][0]
                    xb = (
                        pi * R
                        if b in wrap_meridians
                        else self.rhealpix(np.array([b]), np.array([lo]))[0][0]
                    )
                    boxes.append((xa, xb, y.min(), y.max()))
                if at_wrap:
                    # The wrap meridian itself projects to the image's left
                    # edge, so a box reaching it also meets the first column.
                    boxes.append((-pi * R, -pi * R, y.min(), y.max()))

            if lat_hi > phi_0:
                polar("N", max(lat_lo, phi_0), lat_hi)
            if lat_lo < -phi_0:
                polar("S", lat_lo, min(lat_hi, -phi_0))
            if lat_lo <= phi_0 and lat_hi >= -phi_0:
                equatorial(max(lat_lo, -phi_0), min(lat_hi, phi_0))
        return boxes

    def _lattice_cells(
        self,
        boxes: list[tuple[float, float, float, float]],
        resolution: int,
        chunk: int | None = None,
    ) -> Iterator[tuple[np.ndarray, np.ndarray]]:
        """
        Yield the resolution `resolution` cells whose planar squares meet
        the planar boxes ``(x1, x2, y1, y2)``, each widened by one cell and
        clipped to the image, as ``(face, digits)`` arrays in the form of
        ``_parse_indices`` (valid cells only), in chunks of at most about
        `chunk` cells so that the working set stays bounded however large
        the boxes are. A cell met by two boxes is yielded twice.
        """
        if chunk is None:
            chunk = _LATTICE_CHUNK
        R = self.ellipsoid.R_A
        w = self.cell_width(resolution)
        x_anchor, y_anchor = -pi * R, -3 * pi * R / 4
        for x1, x2, y1, y2 in boxes:
            x1, x2 = max(x1 - w, -pi * R), min(x2 + w, pi * R)
            y1, y2 = max(y1 - w, -3 * pi * R / 4), min(y2 + w, 3 * pi * R / 4)
            if x2 < x1 or y2 < y1:
                continue
            i0, i1 = floor((x1 - x_anchor) / w), floor((x2 - x_anchor) / w)
            j0, j1 = floor((y1 - y_anchor) / w), floor((y2 - y_anchor) / w)
            xs = x_anchor + (np.arange(i0, i1 + 1) + 0.5) * w
            rows_per_chunk = max(1, chunk // len(xs))
            for j in range(j0, j1 + 1, rows_per_chunk):
                ys = (
                    y_anchor + (np.arange(j, min(j + rows_per_chunk, j1 + 1)) + 0.5) * w
                )
                gx, gy = np.meshgrid(xs, ys, indexing="ij")
                valid, face, digits = self._parse_planar_points(
                    gx.ravel(), gy.ravel(), resolution
                )
                if valid.any():
                    yield face[valid], digits[valid]

    def cell_from_region(
        self, ul: tuple[float, float], dr: tuple[float, float], plane: bool = True
    ) -> Cell | None:
        """
        Return the smallest planar or ellipsoidal cell wholly containing
        the region bounded by the axis-aligned rectangle with upper left
        and lower right vertices given by the the points `ul` and `dr`,
        respectively.
        If such as cell does not exist, then return None.
        If `plane` = True, then `ul` and `dr` and the returned cell
        lie in the planar DGGS.
        Otherwise, `ul` and `dr` and the returned cell lie in the ellipsoidal
        DGGS.

        To specify an ellipsoidal cap region, set `ul` = (-pi, pi/2) and
        `dr` = (-pi, phi) for a northern cap from latitudes pi/2 to phi, or
        set `ul` = (-pi, phi) and `dr` = (-pi, -pi/2) for a southern cap from
        latitudes phi to -pi/2.
        (As usual, if `self.ellipsoid.radians` = False,
        then use degrees instead of radians when specifying ul and dr.)

        EXAMPLES::

            >>> rdggs = UNIT_003
            >>> p = (0, pi/12)
            >>> q = (pi/6 - 1e-6, 0)
            >>> c = rdggs.cell_from_region(p, q)
            >>> print(c)
            Q3

        """
        if not plane:
            # Compute planar ul and dr as follows.
            # Get all four vertices of the ellipsoidal cap or quadrangle.
            PI = self.ellipsoid.pi()
            if ul == (-PI, PI / 2) or dr == (-PI, -PI / 2):
                # Cap.
                if dr[1] != -PI / 2:
                    phi = dr[1]
                else:
                    phi = ul[1]
                vertices = [
                    (-3 * PI / 4, phi),
                    (-PI / 4, phi),
                    (PI / 4, phi),
                    (3 * PI / 4, phi),
                ]
            else:
                # Quadrangle.
                vertices = [ul, (ul[0], dr[1]), dr, (dr[0], ul[1])]
            # Project the vertices onto the plane.
            vertices = [self.rhealpix(*p) for p in vertices]
            # Find the upper left and lower right vertices of the
            # planar bounding rectangle.
            ul = (min([p[0] for p in vertices]), max([p[1] for p in vertices]))
            dr = (max([p[0] for p in vertices]), min([p[1] for p in vertices]))

        # Find the resolution max_resolution cells containing ul and dr.
        resolution = self.max_resolution
        ul_cell = self.cell_from_point(resolution, ul)
        dr_cell = self.cell_from_point(resolution, dr)
        if ul_cell is None or dr_cell is None:
            return None
        ul_suid = ul_cell.suid
        dr_suid = dr_cell.suid

        # Find the longest common prefix of ul_suid and dr_suid.
        least = resolution + 1  # Default if the suids agree everywhere
        for i in range(resolution + 1):
            if ul_suid[i] != dr_suid[i]:
                least = i
                break
        if least == 0:
            # No one cell contains R.
            return None
        else:
            return self.cell(ul_suid[:least])

    def cell_latitudes(
        self,
        resolution: int,
        phi_min: float,
        phi_max: float,
        nucleus: bool = True,
        plane: bool = True,
    ) -> list[float]:
        """
        Return a list of every latitude phi whose parallel intersects
        a resolution `resolution` cell nucleus and satisfies
        `phi_min` < phi < `phi_max`.
        If `plane` = True, then use rHEALPix y-coordinates for `phi_min`,
        `phi_max`, and the result. Return the list in increasing order.
        If `nucleus` = False, then return a list of every latitude phi whose
        parallel intersects the north or south boundary of a resolution
        `resolution` cell and that satisfies `phi_min` < phi < `phi_max`.

        NOTE:

        By convention, the pole latitudes pi/2 and -pi/2 (or their
        corresponding rHEALPix y-coordinates) will be excluded.

        There are 2*self.N_side**resolution - 1 nuclei
        latitudes between the poles if self.N_side is odd and
        2*self.N_side**resolution if self.N_side is even.
        Consequently, there are 2*self.N_side**resolution
        boundary latitudes between the poles if self.N_side is odd and
        2*self.N_side**resolution - 1 boundary latitudes if self.N_side is
        even. Resolution 0 with even N_side is the exception: the one
        nucleus latitude is the equator and the two boundary latitudes
        are the polar squares' rims.

        EXAMPLES::

            >>> from rhealpixdggs.utils import my_round
            >>> rdggs = WGS84_003_RADIANS
            >>> for phi in rdggs.cell_latitudes(1, -pi/2, pi/2, plane=False):
            ...     print(my_round(phi, 14))
            -1.02150660972679
            -0.46233979145691
            0.0
            0.46233979145691
            1.02150660972679

            >>> for phi in rdggs.cell_latitudes(1, -pi/2, pi/2, nucleus=False, plane=False):
            ...     print(my_round(phi, 14))
            -1.29894395947616
            -0.73195363195267
            -0.22506566919844
            0.22506566919844
            0.73195363195267
            1.29894395947616

        """
        if phi_min > phi_max:
            return []
        # Work in the plane first, because that's easier.
        R = self.ellipsoid.R_A
        # Set y_min and y_max.
        if plane:
            y_min = phi_min
            y_max = phi_max
        else:
            y_min = self.healpix(0, phi_min)[1]
            y_max = self.healpix(0, phi_max)[1]
        w = self.cell_width(resolution)
        # Set first y, which is the only step that depends on the
        # nucleus keyword.
        if self.N_side % 2 == 1:
            if nucleus:
                y = -R * pi / 2 + w
            else:
                y = -R * pi / 2 + w / 2
        else:
            if resolution == 0:
                # Anomalous.
                if nucleus:
                    y = 0
                else:
                    y = -R * pi / 4
            else:
                if nucleus:
                    y = -R * pi / 2 + w / 2
                else:
                    y = -R * pi / 2 + w
        # Step by multiples of w rather than a running sum, so that
        # rounding cannot let a pole in.
        first = max(int(np.ceil((y_min - y) / w - 1e-9)), 1) if y <= y_min else 0
        stop = int(np.ceil((y_max - y) / w - 1e-9))
        result = [y + k * w for k in range(first, stop)]
        # Convert to latitudes if desired.
        if not plane:
            result = [self.healpix(R * pi / 4, y, inverse=True)[1] for y in result]
        return result

    def cells_from_meridian(
        self, resolution: int, lam: float, phi_min: float, phi_max: float
    ) -> list[Cell]:
        """
        Return a list of the resolution `resolution` cells that intersect
        the meridian segment of longitude `lam` whose least latitude is
        `phi_min` and whose greatest latitude is `phi_max`.
        Sort the cells from north to south and west to east in case
        two cells with the same nucleus latitude intersect the
        meridian.

        EXAMPLES::

            >>> rdggs = WGS84_003_RADIANS
            >>> cells = rdggs.cells_from_meridian(1, 0.1, -pi/2, pi/2)
            >>> print([str(cell) for cell in cells])
            ['N4', 'N2', 'N1', 'Q0', 'Q3', 'Q6', 'S8', 'S7', 'S4']

        """
        if phi_min > phi_max:
            return []
        start = self.cell_from_point(resolution, (lam, phi_max), plane=False)
        end = self.cell_from_point(resolution, (lam, phi_min), plane=False)
        # Points on the ellipsoid always land in a cell.
        assert start is not None and end is not None
        if start == end:
            return [start]
        # Get latitudes of cell nuclei that lie ibetween start and end.
        phis = self.cell_latitudes(resolution, phi_min, phi_max, True, plane=False)
        if not phis:
            return [start, end]
        # Will have at least three cells in the final list.
        # Collect all the cells that contain the points
        # (lam, phi) for phi in phis.
        result = []
        for phi in reversed(phis):
            c = self.cell_from_point(resolution, (lam, phi), plane=False)
            assert c is not None  # points on the ellipsoid always land in a cell
            new_cells = [c]
            if c.ellipsoidal_shape in ["dart", "skew_quad"]:
                # Either the east or the west neighbor of c
                # might also intersect the meridian.
                # So include the neighbor too.
                west = c.neighbor("west", plane=False)
                east = c.neighbor("east", plane=False)
                assert west is not None and east is not None
                if west.intersects_meridian(lam):
                    new_cells = [west, c]
                elif east.intersects_meridian(lam):
                    new_cells = [c, east]
            result.extend(new_cells)
        # Add start and end if they weren't added in the for loop.
        if start not in result[0:2]:
            result.insert(0, start)
        if end not in result[-1:-3]:
            result.append(end)
        return result

    def cells_from_parallel(
        self, resolution: int, phi: float, lam_min: float, lam_max: float
    ) -> list[Cell]:
        """
        Return a list of the resolution `resolution` cells that intersect
        the parallel segment of latitude `phi` whose least longitude is
        `lam_min` and whose greatest longitude is `lam_max`.
        Sort the list from west to east.

        EXAMPLES::

            >>> rdggs = WGS84_003_RADIANS
            >>> cells = rdggs.cells_from_parallel(1, pi/3, -pi, pi)
            >>> print([str(cell) for cell in cells])
            ['N6', 'N7', 'N8', 'N5', 'N2', 'N1', 'N0', 'N3']

        """
        if lam_min > lam_max:
            return []
        start = self.cell_from_point(resolution, (lam_min, phi), plane=False)
        end = self.cell_from_point(resolution, (lam_max, phi), plane=False)
        # Points on the ellipsoid always land in a cell.
        assert start is not None and end is not None
        PI = self.ellipsoid.pi()
        if start == end:
            if start.ellipsoidal_shape == "cap" or lam_max - lam_min < PI / 2:
                return [start]
            else:
                # Need to wrap all the way around globe.
                end = start.neighbor("west", plane=False)
                assert end is not None
        result = []
        current = start
        while current != end:
            result.append(current)
            nxt = current.neighbor("east", plane=False)
            assert nxt is not None
            current = nxt
        result.append(end)
        return result

    def _trace_line(
        self,
        resolution: int,
        lstart: tuple[float, float],
        lend: tuple[float, float],
        plane: bool = True,
        wrap_antimeridian: bool = False,
        line: LineSemantics | None = None,
    ) -> "_LineTrace | None":
        """
        Sweep the segment from `lstart` to `lend` once, returning the
        cells it passes through together with the parameter interval each
        occupies, or None if an endpoint is off the grid.

        `cells_from_line` and `line_crossings` are the public faces of
        this; the docstring of the former documents the arguments.

        `line` names the curve the endpoints describe:

        - ``"plane"``: straight in planar coordinates.
        - ``"plate_carree"``: straight in longitude-latitude coordinates.
        - ``"geodesic"``: the shortest path on the grid's ellipsoid, which
          is what a linestring digitised in a geographic CRS usually
          means. `wrap_antimeridian` is ignored, a geodesic already taking
          the short way, and an antipodal pair raises ValueError, its
          shortest path not being unique.

        The longitude-latitude readings take geographic coordinates on this
        grid's ellipsoid, not a projected coordinate reference system.
        Coordinates from a projected CRS are not rejected: an easting of
        1748736 is read as that many degrees of longitude and wrapped into
        range, so a short line can come back as a million cells rather than
        as an error. Transform to longitude and latitude first.

        The boolean `plane` flag predates `line` and chooses between the
        two straight cases. It applies only when `line` is not given:
        `plane` = True means ``"plane"`` and False means
        ``"plate_carree"``. There is no `plane` value for a geodesic, so
        that one is reachable only through `line`.

        A plate carree segment is not a geodesic. In
        particular, a longitude-latitude segment spanning more than half
        a turn of longitude does not, by default, wrap around the
        antimeridian: a segment from longitude 179 to longitude -179 runs
        the long way around, through longitude 0 -- the literal planar
        reading of the coordinates. Splitting inputs at the antimeridian
        (as GeoJSON's RFC 7946 prescribes for data producers) avoids the
        ambiguity entirely; alternatively, set `wrap_antimeridian` = True
        to trace such a segment the short way, across the antimeridian,
        which traces exactly the same cells as splitting it there. The
        flag is meaningless (and ignored) for `plane` = True.

        The sequence is exact, computed by a sweep over the segment's
        planar image: every parameter value where the projected segment
        crosses a cell edge is found (the projection of a longitude-
        latitude segment is piecewise smooth, with its pieces' boundaries
        -- region and polar-triangle changes and the longitude wrap --
        known in closed form, and each planar coordinate at most singly
        non-monotone per piece, so every crossing is bracketed and solved
        to machine precision), and each inter-crossing interval's midpoint
        is located with `cell_from_point`, which is exact for every cell
        shape, including polar cap cells. Cells the segment meets in a
        single point only (passing exactly through a cell corner) are not
        included.

        If either endpoint lies outside the grid (`cell_from_point`
        returns None there), return []. If some middle stretch of a
        *planar* segment leaves the grid's cross-shaped image, the cells
        on both sides of the gap are still returned, in order.

        EXAMPLES::

            >>> rdggs = WGS84_003
            >>> cells = rdggs.cells_from_line(3, (-89.669615, 86.549596), (-134, 86), False)
            >>> print([str(cell) for cell in cells])
            ['N448', 'N447']

        The same endpoints under the two longitude-latitude semantics: the
        geodesic from Europe to Siberia passes north of the plate carree
        line and misses Q0 entirely::

            >>> print([str(c) for c in rdggs.cells_from_line(1, (-20, 35), (60, 52), line="plate_carree")])
            ['P2', 'Q0', 'N2', 'N1']
            >>> print([str(c) for c in rdggs.cells_from_line(1, (-20, 35), (60, 52), line="geodesic")])
            ['P2', 'N2', 'N1']

        """
        if line is None:
            line = "plane" if plane else "plate_carree"
        if line not in LINE_SEMANTICS:
            allowed = ", ".join(repr(value) for value in LINE_SEMANTICS)
            raise ValueError(f"line must be one of {allowed}, not {line!r}")
        # `plane` is still the flag `cell_from_point` takes: a geodesic is
        # given in longitude-latitude, like a plate carree line.
        plane = line == "plane"

        if line == "geodesic" and self._antipodal(lstart, lend):
            raise ValueError(
                "the shortest path between antipodal points is not unique: "
                f"{lstart} and {lend}"
            )

        if wrap_antimeridian and line == "plate_carree":
            # Take the short way in longitude: shift the end longitude by
            # a full turn so the segment crosses the antimeridian. The
            # projection wraps longitudes, so the out-of-range value
            # locates to the same cells throughout.
            full = 2 * pi if self.ellipsoid.radians else 360.0
            dlon = lend[0] - lstart[0]
            if abs(dlon) > full / 2:
                lend = (lend[0] - copysign(full, dlon), lend[1])

        start = self.cell_from_point(resolution, lstart, plane)
        end = self.cell_from_point(resolution, lend, plane)
        if start is None or end is None:
            return None

        R = self.ellipsoid.R_A
        w = self.cell_width(resolution)
        # Known in closed form for a geodesic, where the parameter is arc
        # length; measured by densifying for the two straight cases, whose
        # parameter is not proportional to distance on the ellipsoid.
        geodesic_length: float | None = None

        def point_at(t: float) -> tuple[float, float]:
            return (
                lstart[0] + t * (lend[0] - lstart[0]),
                lstart[1] + t * (lend[1] - lstart[1]),
            )

        def points_at(ts: FloatArray) -> tuple[FloatArray, FloatArray]:
            return (
                lstart[0] + ts * (lend[0] - lstart[0]),
                lstart[1] + ts * (lend[1] - lstart[1]),
            )

        if line == "geodesic":
            # By fraction of arc length, so the crossing parameters are
            # length fractions directly.
            ell = self.ellipsoid
            geod = _geod(ell.a, ell.f)
            to_deg = 180 / pi if ell.radians else 1.0
            from_deg = pi / 180 if ell.radians else 1.0
            lon1, lat1 = lstart[0] * to_deg, lstart[1] * to_deg
            lon2, lat2 = lend[0] * to_deg, lend[1] * to_deg
            azimuth, _, length = geod.inv(lon1, lat1, lon2, lat2)
            geodesic_length = float(length)

            # Undo Geod's (-180, 180] wrap relative to the start, so the
            # parametrisation stays continuous and both forms agree.
            def unwrap(lon: Any) -> Any:
                return lon - 360.0 * np.round((lon - lon1) / 360.0)

            def point_at(t: float) -> tuple[float, float]:
                lon, lat, _ = geod.fwd(lon1, lat1, azimuth, t * length)
                return (float(unwrap(lon)) * from_deg, lat * from_deg)

            def points_at(ts: FloatArray) -> tuple[FloatArray, FloatArray]:
                n = ts.shape[0]
                if n == 1:
                    # pyproj dispatches a one-element array to its scalar
                    # path and then scalarises it, which numpy deprecates.
                    lon, lat = point_at(float(ts[0]))
                    return (
                        np.array([lon], dtype=np.float64),
                        np.array([lat], dtype=np.float64),
                    )
                lons, lats, _ = geod.fwd(
                    np.full(n, lon1),
                    np.full(n, lat1),
                    np.full(n, azimuth),
                    ts * length,
                )
                return (unwrap(lons) * from_deg, lats * from_deg)

        if plane:
            q = point_at
            q_array = points_at
        else:
            proj = self.rhealpix

            def q(t: float) -> tuple[float, float]:
                return proj(*point_at(t))

            def q_array(ts: FloatArray) -> tuple[FloatArray, FloatArray]:
                return proj(*points_at(ts))

        # Piece boundaries: parameter values where the planar image of
        # the segment may kink or jump. For a planar segment there are
        # none; for a longitude-latitude segment they are the crossings
        # of the equatorial/polar region boundaries, the polar-triangle
        # edges and face columns (longitude multiples of a quarter turn,
        # relative to the ellipsoid's lon_0), and the longitude/latitude
        # wraps -- all exact, since longitude and latitude are linear in
        # the parameter.
        breakpoints = {0.0, 1.0}

        def add_linear_crossings(
            f0: float, f1: float, targets: Iterable[float]
        ) -> None:
            for target in targets:
                if f1 != f0:
                    t = (target - f0) / (f1 - f0)
                    if 0.0 < t < 1.0:
                        breakpoints.add(t)

        if line == "plate_carree":
            ell = self.ellipsoid
            half = pi if ell.radians else 180.0
            quarter = half / 2
            # Geodetic latitude of the region boundary (the authalic
            # latitude arcsin(2/3)).
            phi_reg = auth_lat(asin(2.0 / 3), ell.e, inverse=True, radians=True)
            if not ell.radians:
                phi_reg = phi_reg * 180 / pi
            add_linear_crossings(
                lstart[1],
                lend[1],
                [
                    ell.lat_0 + phi_reg,
                    ell.lat_0 - phi_reg,
                    ell.lat_0 + quarter,
                    ell.lat_0 - quarter,
                ],
            )
            lo = min(lstart[0], lend[0]) - ell.lon_0
            hi = max(lstart[0], lend[0]) - ell.lon_0
            k0, k1 = floor(lo / quarter), int(np.ceil(hi / quarter))
            add_linear_crossings(
                lstart[0],
                lend[0],
                [ell.lon_0 + k * quarter for k in range(k0, k1 + 1)],
            )

        # All planar cell edges of this resolution lie on one global
        # lattice: face origins are exact multiples of the face width,
        # which is an exact multiple of the cell width.
        x_anchor = -pi * R
        y_anchor = -3 * pi * R / 4

        def lattice_lines_between(a: float, b: float, anchor: float) -> list[float]:
            lo, hi = (a, b) if a <= b else (b, a)
            i0 = floor((lo - anchor) / w) + 1
            i1 = floor((hi - anchor) / w)
            return [anchor + i * w for i in range(i0, i1 + 1)]

        def monotone_cuts(
            axis: int,
            scan_ts: list[float],
            scan_vs: list[float],
            at: Callable[[float], tuple[float, float]] | None = None,
        ) -> list[tuple[float, float]]:
            # Split the scanned piece into runs on which q(t)[axis] is
            # monotone, returning the run boundaries as (t, q(t)[axis]):
            # scan for direction flips, then pin each extremum by
            # golden-section search. Within one smooth piece each planar
            # coordinate has the form c + l(t)*sigma(t) with l linear and
            # sigma monotone, so it has at most one interior extremum,
            # which the 64-point scan brackets comfortably. The extremum
            # only needs locating to 1e-8 of the piece's parameter range:
            # the coordinate is flat there, varying with the square of the
            # offset, so its value at the cut is already exact to the
            # floating-point floor whatever the piece's length.
            evaluate = q if at is None else at
            inv_phi = (5**0.5 - 1) / 2
            tol = 1e-8 * (scan_ts[-1] - scan_ts[0])
            cuts = [(scan_ts[0], scan_vs[0])]
            direction = 0
            for i in range(1, len(scan_ts)):
                d = (scan_vs[i] > scan_vs[i - 1]) - (scan_vs[i] < scan_vs[i - 1])
                if d == 0:
                    continue
                if direction == 0:
                    direction = d
                elif d != direction:
                    # Maximise direction * q(t)[axis] on [lo, hi].
                    lo, hi = scan_ts[max(i - 2, 0)], scan_ts[i]
                    m1 = hi - inv_phi * (hi - lo)
                    m2 = lo + inv_phi * (hi - lo)
                    g1 = direction * float(evaluate(m1)[axis])
                    g2 = direction * float(evaluate(m2)[axis])
                    while hi - lo > tol:
                        if g1 < g2:
                            lo, m1, g1 = m1, m2, g2
                            m2 = lo + inv_phi * (hi - lo)
                            g2 = direction * float(evaluate(m2)[axis])
                        else:
                            hi, m2, g2 = m2, m1, g1
                            m1 = hi - inv_phi * (hi - lo)
                            g1 = direction * float(evaluate(m1)[axis])
                    tc = 0.5 * (lo + hi)
                    cuts.append((tc, float(evaluate(tc)[axis])))
                    direction = d
            cuts.append((scan_ts[-1], scan_vs[-1]))
            return cuts

        if line == "geodesic":
            # The same boundaries as a plate carree line, but found by
            # scanning and bracketing: they vary non-linearly with t.
            ell = self.ellipsoid
            half = pi if ell.radians else 180.0
            quarter = half / 2
            phi_reg = auth_lat(asin(2.0 / 3), ell.e, inverse=True, radians=True)
            if not ell.radians:
                phi_reg = phi_reg * 180 / pi
            lat_targets = [
                ell.lat_0 + phi_reg,
                ell.lat_0 - phi_reg,
                ell.lat_0 + quarter,
                ell.lat_0 - quarter,
            ]
            scan_ts = [i / 256 for i in range(257)]
            scan_lon, scan_lat = points_at(np.array(scan_ts, dtype=np.float64))
            scan_lon, scan_lat = scan_lon.tolist(), scan_lat.tolist()
            lo = min(scan_lon) - ell.lon_0
            hi = max(scan_lon) - ell.lon_0
            lon_targets = [
                ell.lon_0 + k * quarter
                for k in range(floor(lo / quarter), int(np.ceil(hi / quarter)) + 1)
            ]
            geo_brackets: list[tuple[float, float, float, float, int, float]] = []
            for axis, scan_vs, targets in (
                (1, scan_lat, lat_targets),
                (0, scan_lon, lon_targets),
            ):
                for (ra, va), (rb, vb) in pairwise(
                    monotone_cuts(axis, scan_ts, scan_vs, point_at)
                ):
                    for target in targets:
                        fa, fb = va - target, vb - target
                        # The cuts chain, so a crossing at a run's end is
                        # caught at the next run's start.
                        if fa == 0.0:
                            breakpoints.add(ra)
                        elif (fa < 0.0) != (fb < 0.0):
                            geo_brackets.append((ra, rb, fa, fb, axis, target))
            if geo_brackets:
                breakpoints.update(
                    root
                    for root in self._solve_brackets(geo_brackets, points_at)
                    if 0.0 < root < 1.0
                )

        # Sweep the pieces, projecting each piece's 65-point scan as one
        # array, and gather every lattice-line crossing as a bracket
        # (ta, tb, f(ta), f(tb), axis, line) with f(t) = q(t)[axis] - line
        # changing sign on [ta, tb]. The brackets are then solved together.
        crossings: set[float] = set()
        brackets: list[tuple[float, float, float, float, int, float]] = []
        N_SCAN = 64
        for pa, pb in pairwise(sorted(breakpoints)):
            if pb - pa < 1e-14:  # pragma: no cover - coincident breakpoints
                continue
            # Evaluate strictly inside the piece, clear of its kinks.
            eps = (pb - pa) * 1e-12
            ta, tb = pa + eps, pb - eps
            scan_ts = [ta + (tb - ta) * i / N_SCAN for i in range(N_SCAN + 1)]
            scan_x, scan_y = q_array(np.array(scan_ts, dtype=np.float64))
            for axis, scan_vs in ((0, scan_x.tolist()), (1, scan_y.tolist())):
                anchor = x_anchor if axis == 0 else y_anchor
                cuts = monotone_cuts(axis, scan_ts, scan_vs)
                for (ra, va), (rb, vb) in pairwise(cuts):
                    for edge in lattice_lines_between(va, vb, anchor):
                        fa, fb = va - edge, vb - edge
                        if fa == 0:  # pragma: no cover - exact hit at a run start
                            crossings.add(ra)
                        elif fb == 0:  # pragma: no cover - exact hit at a piece end
                            crossings.add(rb)
                        else:
                            brackets.append((ra, rb, fa, fb, axis, edge))
            if pb < 1.0:
                # The piece boundary itself may be a cell change (a face
                # jump, or a kink lying exactly on a cell edge).
                crossings.add(pb)

        if brackets:
            crossings.update(self._solve_brackets(brackets, q_array))

        # One cell per interval, found from its midpoint. A None cell is
        # a stretch off the grid, which only a planar segment can have.
        ts = [0.0] + sorted(crossings) + [1.0]
        runs: list[tuple[Cell | None, float, float]] = []
        for a, b in pairwise(ts):
            cell = self.cell_from_point(resolution, point_at(0.5 * (a + b)), plane)
            if runs and runs[-1][0] == cell:
                runs[-1] = (cell, runs[-1][1], b)
            else:
                runs.append((cell, a, b))
        lonlat_at = (
            (
                lambda s: cast(
                    tuple[float, float], self.rhealpix(*point_at(s), inverse=True)
                )
            )
            if plane
            else point_at
        )
        if any(cell is None for cell, _, _ in runs):
            # Only a planar line can do this: every point of the ellipsoid
            # lies in some cell, so the other two semantics never leave.
            warn(DISCONTINUOUS_LINE_WARNING, stacklevel=3)
        return _LineTrace(start, end, runs, point_at, lonlat_at, geodesic_length)

    def cells_from_line(
        self,
        resolution: int,
        lstart: tuple[float, float],
        lend: tuple[float, float],
        plane: bool = True,
        wrap_antimeridian: bool = False,
        line: LineSemantics | None = None,
    ) -> list[Cell]:
        """
        Return the ordered list of resolution `resolution` cells that the
        line from `lstart` to `lend` passes through. See `_trace_line` for
        the arguments; this is its cells alone.
        """
        trace = self._trace_line(
            resolution, lstart, lend, plane, wrap_antimeridian, line
        )
        return [] if trace is None else trace.cells()

    def line_crossings(
        self,
        resolution: int,
        lstart: tuple[float, float],
        lend: tuple[float, float],
        plane: bool = True,
        wrap_antimeridian: bool = False,
        line: LineSemantics | None = None,
    ) -> list[tuple[Cell, float]]:
        """
        Return, per cell in the order `cells_from_line` gives them, the
        fraction of the line's length on the ellipsoid that lies in that
        cell -- what a feature's length has to be multiplied by to
        attribute it to cells. The arguments are `cells_from_line`'s.

        A cell may appear more than once: a line can leave a cell and come
        back, which polar paths do, and each visit is its own entry.

        The fractions sum to 1. A cell touched at a single point only --
        an endpoint sitting exactly on a cell edge, say -- is reported
        with a fraction of 0, keeping the entries in step with
        `cells_from_line`.

        The grid's planar image is a cross, so a straight ``"plane"`` line
        can pass through a region belonging to no cell. Those planar
        points have no counterpart on the ellipsoid at all -- the inverse
        projection has no answer there -- so that stretch contributes no
        length to attribute, and the fractions still sum to 1 rather than
        falling short.

        EXAMPLES::

            >>> rdggs = WGS84_003
            >>> crossings = rdggs.line_crossings(1, (-20, 35), (60, 52), line="geodesic")
            >>> for cell, fraction in crossings:
            ...     print(cell, round(fraction, 6))
            P2 0.184176
            N2 0.45492
            N1 0.360904
            >>> print(round(sum(f for _, f in crossings), 12))
            1.0

        """
        trace = self._trace_line(
            resolution, lstart, lend, plane, wrap_antimeridian, line
        )
        if trace is None:
            return []
        # Points off the grid have no counterpart on the ellipsoid, so
        # they contribute no ground length at all.
        lengths = [
            0.0 if cell is None else self._arc_length(trace, t0, t1)
            for cell, t0, t1 in trace.runs
        ]
        total = fsum(lengths)
        if total == 0.0:
            return [(cell, 0.0) for cell in trace.cells()]

        # In step with the cells, so a cell holding no run of its own gets
        # a zero share rather than going missing.
        shares: dict[int, float] = {}
        ordered = trace.cells()
        position = 0
        for (cell, _, _), length in zip(trace.runs, lengths, strict=True):
            if cell is None:
                continue
            while ordered[position] != cell:
                position += 1
            shares[position] = shares.get(position, 0.0) + length
        return [(cell, shares.get(i, 0.0) / total) for i, cell in enumerate(ordered)]

    def _arc_length(self, trace: "_LineTrace", t0: float, t1: float) -> float:
        """
        The length on the ellipsoid of the traced line between parameters
        `t0` and `t1`.
        """
        if trace.geodesic_length is not None:
            # The geodesic is parametrised by arc length already.
            return (t1 - t0) * trace.geodesic_length
        # Otherwise the curve is straight in some other space, so measure
        # it: sample at a density set by the whole line, not by the piece,
        # so short pieces are not sampled more finely than long ones.
        steps = max(2, int(np.ceil((t1 - t0) * _ARC_LENGTH_SAMPLES)) + 1)
        ell = self.ellipsoid
        geod = _geod(ell.a, ell.f)
        to_deg = 180 / pi if ell.radians else 1.0
        # A run's ends sit on cell edges, which at the grid's boundary are
        # outside the inverse projection's domain. Nudge inward until they
        # are not; how far depends on how steeply the curve meets it.
        middle = 0.5 * (t0 + t1)

        def lonlat_inside(t: float) -> tuple[float, float] | None:
            for nudge in (0.0, 1e-9, 1e-7, 1e-5, 1e-3):
                try:
                    return trace.lonlat_at(t + (middle - t) * nudge)
                except ValueError:
                    continue
            return None

        sampled = [
            lonlat_inside(t0 + (t1 - t0) * i / (steps - 1)) for i in range(steps)
        ]
        points = [point for point in sampled if point is not None]
        if len(points) < 2:
            return 0.0
        return fsum(
            geod.inv(a[0] * to_deg, a[1] * to_deg, b[0] * to_deg, b[1] * to_deg)[2]
            for a, b in pairwise(points)
        )

    def geodesic_points(
        self,
        start: tuple[float, float],
        end: tuple[float, float],
        n: int = 2,
    ) -> list[tuple[float, float]]:
        """
        Return `n` longitude-latitude points evenly spaced by arc length
        along the geodesic from `start` to `end` on this grid's ellipsoid,
        including both endpoints. `n` must be at least 2.

        This is the densifier that tracing a geodesic as a chain of short
        straight segments needs; `cells_from_line(..., line="geodesic")`
        traces one exactly and needs no densification.

        Raise ValueError for `n` < 2, or if the endpoints are antipodal,
        where no single geodesic between them is shortest.

        EXAMPLES::

            >>> rdggs = WGS84_003
            >>> pts = rdggs.geodesic_points((0, 0), (90, 0), 3)
            >>> print([(round(lon, 9), round(lat, 9)) for lon, lat in pts])
            [(0.0, 0.0), (45.0, 0.0), (90.0, 0.0)]

        """
        if n < 2:
            raise ValueError(f"n must be at least 2, not {n}")
        if self._antipodal(start, end):
            raise ValueError(
                "the shortest path between antipodal points is not unique: "
                f"{start} and {end}"
            )
        ell = self.ellipsoid
        geod = _geod(ell.a, ell.f)
        to_deg = 180 / pi if ell.radians else 1.0
        from_deg = pi / 180 if ell.radians else 1.0
        lon1, lat1 = start[0] * to_deg, start[1] * to_deg
        azimuth, _, length = geod.inv(lon1, lat1, end[0] * to_deg, end[1] * to_deg)
        distances = np.linspace(0.0, length, n)
        lons, lats, _ = geod.fwd(
            np.full(n, lon1), np.full(n, lat1), np.full(n, azimuth), distances
        )
        points = [
            (float(lon) * from_deg, float(lat) * from_deg)
            for lon, lat in zip(lons, lats, strict=True)
        ]
        # Exactly as passed: fwd() round trips to a fraction of a
        # nanometre, and a densifier that moves its endpoints is a nuisance.
        points[0] = (float(start[0]), float(start[1]))
        points[-1] = (float(end[0]), float(end[1]))
        return points

    def _antipodal(
        self, p: tuple[float, float], q: tuple[float, float], tol: float = 1e-9
    ) -> bool:
        """
        Whether `p` and `q` are antipodal, so that no single geodesic
        between them is shortest. Both are longitude-latitude pairs in the
        ellipsoid's angular unit.
        """
        half = pi if self.ellipsoid.radians else 180.0
        if abs(p[1] + q[1]) > tol:
            return False
        dlon = abs(q[0] - p[0]) % (2 * half)
        return abs(dlon - half) <= tol

    @staticmethod
    def _solve_brackets(
        brackets: list[tuple[float, float, float, float, int, float]],
        q_array: Callable[[FloatArray], tuple[FloatArray, FloatArray]],
    ) -> list[float]:
        """
        Solve every bracket ``(ta, tb, fa, fb, axis, line)`` -- a sign
        change of ``f(t) = q(t)[axis] - line`` on ``[ta, tb]`` -- to
        machine precision, all in lockstep: each iteration projects the
        current trial point of every unsolved bracket in one call to
        `q_array`.

        The root finder is ITP (Oliveira & Takahashi 2020): a regula falsi
        estimate, truncated towards the midpoint and projected into a
        window that shrinks like bisection's, so it converges superlinearly
        on the smooth monotone pieces met here while never needing more
        iterations than bisection to the same precision.
        """
        a = np.array([b[0] for b in brackets], dtype=np.float64)
        b_ = np.array([b[1] for b in brackets], dtype=np.float64)
        fa = np.array([b[2] for b in brackets], dtype=np.float64)
        fb = np.array([b[3] for b in brackets], dtype=np.float64)
        axis = np.array([b[4] for b in brackets])
        line = np.array([b[5] for b in brackets], dtype=np.float64)
        # Orient each bracket so that g(a) < 0 < g(b).
        sgn = np.where(fb > fa, 1.0, -1.0)
        ga, gb = fa * sgn, fb * sgn
        # ITP parameters: the target half-width eps is the spacing of
        # doubles near 1 (t lies in [0, 1]); k1 scales the truncation to the
        # bracket, k2 = 2 and n0 = 1 are the paper's defaults.
        eps = 2.0**-53
        k1 = 0.2 / (b_ - a)
        n_half = np.ceil(np.log2((b_ - a) / (2 * eps)))
        n_max = n_half + 1
        active = (b_ - a) > 2 * eps
        for j in range(120):
            idx = np.flatnonzero(active)
            if idx.size == 0:
                break
            aa, bb, gaa, gbb = a[idx], b_[idx], ga[idx], gb[idx]
            x_half = 0.5 * (aa + bb)
            r = np.maximum(eps * 2.0 ** (n_max[idx] - j) - 0.5 * (bb - aa), 0.0)
            delta = k1[idx] * (bb - aa) ** 2
            x_f = (bb * gaa - aa * gbb) / (gaa - gbb)
            sigma = np.where(x_half >= x_f, 1.0, -1.0)
            x_t = np.where(delta <= np.abs(x_half - x_f), x_f + sigma * delta, x_half)
            x = np.where(np.abs(x_t - x_half) <= r, x_t, x_half - sigma * r)
            # A trial point that rounds onto an end means the bracket can
            # shrink no further: it is solved.
            stuck = (x <= aa) | (x >= bb)
            xs, ys = q_array(x)
            g = (np.where(axis[idx] == 0, xs, ys) - line[idx]) * sgn[idx]
            below = (g < 0) & ~stuck
            above = (g > 0) & ~stuck
            exact = (g == 0) & ~stuck
            a[idx[below]], ga[idx[below]] = x[below], g[below]
            b_[idx[above]], gb[idx[above]] = x[above], g[above]
            a[idx[exact]] = b_[idx[exact]] = x[exact]
            active[idx[stuck]] = False
            active &= (b_ - a) > 2 * eps
        return (0.5 * (a + b_)).tolist()

    @property
    def has_index_strings(self) -> bool:
        """
        True if the cells of this grid have index strings: a face letter
        followed by one digit per resolution, which is defined for
        ``N_side`` 2 and 3 (see the Choosing N_side page and issue #146).
        The cells of other grids are addressed by their suid tuples, and
        every function that reads or writes index strings raises
        ValueError for them.

        EXAMPLES::

            >>> WGS84_003.has_index_strings
            True
            >>> RHEALPixDGGS(N_side=4).has_index_strings
            False

        """
        return self.N_side in INDEX_STRING_N_SIDES

    def _index_width(self) -> int:
        """Characters per digit in this grid's index strings; raise ValueError if it has none."""
        return _index_width(self.N_side)

    def _require_index_strings(self) -> None:
        """Raise ValueError if this grid has no index strings."""
        _index_width(self.N_side)

    def parse_index(self, index: str) -> tuple[str | int, ...] | None:
        """
        Return the suid of the cell with index string `index`, or None if
        `index` is not an index string of this grid: a face letter from
        ``CELLS0`` followed by one decimal digit below ``N_side ** 2`` per
        resolution, at most ``max_resolution`` of them. Raise ValueError if
        the grid has no index strings.

        EXAMPLES::

            >>> WGS84_003.parse_index('P41')
            ('P', 4, 1)
            >>> WGS84_003.parse_index('P9') is None
            True
            >>> WGS84_002.parse_index('P41') is None
            True
            >>> WGS84_003.parse_index('P' + '0' * 16) is None
            True

        """
        return _parse_index(index, self.N_side, self.max_resolution)

    def format_index(self, suid: Sequence[str | int]) -> str:
        """
        Return the index string of the cell with suid `suid`, the inverse of
        ``parse_index``. Raise ValueError if the grid has no index strings.

        EXAMPLES::

            >>> WGS84_003.format_index(('P', 4, 1))
            'P41'

        """
        return _format_index(suid, self.N_side)

    def index_resolution(self, index: str) -> int:
        """
        Return the resolution of the cell with valid index string `index`.

        EXAMPLES::

            >>> WGS84_003.index_resolution('P41')
            2

        """
        return (len(index) - 1) // self._index_width()

    def index_ancestor(self, index: str, resolution: int) -> str:
        """
        Return the index string of the ancestor at `resolution` of the cell
        with valid index string `index`, or `index` itself if `resolution`
        is the cell's own or deeper.

        EXAMPLES::

            >>> WGS84_003.index_ancestor('P412', 1)
            'P4'
            >>> WGS84_003.index_ancestor('P412', 5)
            'P412'

        """
        return index[: 1 + resolution * self._index_width()]

    def index_children(self, index: str) -> list[str]:
        """
        Return the index strings of the ``N_side ** 2`` children of the cell
        with valid index string `index`, in digit order.

        EXAMPLES::

            >>> WGS84_002.index_children('P4')
            ['P40', 'P41', 'P42', 'P43']

        """
        width = self._index_width()
        return [f"{index}{digit:0{width}d}" for digit in range(self.N_side**2)]

    def cell_from_level_row_col(self, level: int, row: int, col: int) -> Cell:
        """
        The cell at `row` and `col` of the resolution `level` cells of the
        planar grid: the inverse of ``Cell.level_row_col``.

        Raise ValueError if `level` exceeds ``max_resolution`` or the row
        and column are outside the frame or in a part of it that is no
        cell's.

        EXAMPLES::

            >>> print(WGS84_003.cell_from_level_row_col(2, 13, 13))
            P44

        """
        level, row, col = (operator.index(v) for v in (level, row, col))
        return Cell(self, _suid_from_level_row_col(self, level, row, col))

    def cell_from_uint64(self, value: int) -> Cell:
        """
        The cell whose uint64 zone identifier is `value`: the inverse of
        ``Cell.uint64``. Raise ValueError if `value` names no cell of this
        grid.

        EXAMPLES::

            >>> print(WGS84_003_OGC.cell_from_uint64(3458765673461713695))
            R553110

        """
        return self.cell_from_level_row_col(*_unpack_uint64(operator.index(value)))

    def cell_from_level_row_col_text(self, text: str) -> Cell:
        """
        The cell whose ``Cell.level_row_col_text`` is `text`, in either
        case. Raise ValueError if `text` is not three hexadecimal numbers
        joined by hyphens or names no cell of this grid.

        EXAMPLES::

            >>> print(WGS84_003_OGC.cell_from_level_row_col_text("6-438-b1f"))
            R553110

        """
        return self.cell_from_level_row_col(*_parse_level_row_col_text(text))

    def level_row_col_from_indices(
        self, indices: Iterable[str]
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        The positions (see ``Cell.level_row_col``) of cells given by index
        strings, as three int64 arrays: level, row and column. Raise
        ValueError for an invalid index, or if the grid has no index
        strings.

        EXAMPLES::

            >>> level, row, col = WGS84_003.level_row_col_from_indices(["P4", "P44"])
            >>> level.tolist(), row.tolist(), col.tolist()
            ([1, 2], [4, 13], [4, 13])

        """
        return _level_row_col_from_indices(self, indices)

    def indices_from_level_row_col(
        self,
        level: Iterable[int] | np.ndarray,
        row: Iterable[int] | np.ndarray,
        col: Iterable[int] | np.ndarray,
    ) -> list[str]:
        """
        The index strings of the cells at the positions (see
        ``Cell.level_row_col``) given by arrays of level, row and column,
        broadcast together. Raise ValueError for a position naming no cell
        of this grid, or if the grid has no index strings.

        EXAMPLES::

            >>> WGS84_003.indices_from_level_row_col([1, 2], [4, 13], [4, 13])
            ['P4', 'P44']

        """
        return _indices_from_level_row_col(self, level, row, col)

    def uint64_from_level_row_col(
        self,
        level: Iterable[int] | np.ndarray,
        row: Iterable[int] | np.ndarray,
        col: Iterable[int] | np.ndarray,
    ) -> np.ndarray:
        """
        The uint64 zone identifiers (see ``Cell.uint64``) of the cells at the
        positions given by arrays of level, row and column, broadcast
        together, as a uint64 array. Unlike the conversions from index
        strings, this works for every grid. Raise ValueError for a position
        naming no cell of this grid or too fine for the identifier's fields.

        EXAMPLES::

            >>> WGS84_003_OGC.uint64_from_level_row_col([0, 6], [0, 1080], [0, 2847]).tolist()
            [0, 3458765673461713695]

        """
        return _uint64_from_level_row_col(self, level, row, col)

    def level_row_col_from_uint64(
        self, values: Iterable[int] | np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        The positions (see ``Cell.level_row_col``) of the cells whose uint64
        zone identifiers are `values`, as three int64 arrays: level, row and
        column. Unlike the conversions to index strings, this works for
        every grid. Raise ValueError for a value naming no cell of this
        grid.

        EXAMPLES::

            >>> level, row, col = WGS84_003_OGC.level_row_col_from_uint64(
            ...     [0, 3458765673461713695]
            ... )
            >>> level.tolist(), row.tolist(), col.tolist()
            ([0, 6], [0, 1080], [0, 2847])

        """
        return _level_row_col_from_uint64(self, values)

    def level_row_col_text_from_indices(self, indices: Iterable[str]) -> list[str]:
        """
        The positions as hexadecimal level-row-col text (see
        ``Cell.level_row_col_text``) of cells given by index strings. Raise
        ValueError for an invalid index, or if the grid has no index
        strings.

        EXAMPLES::

            >>> WGS84_003_OGC.level_row_col_text_from_indices(["N", "R553110"])
            ['0-0-0', '6-438-B1F']

        """
        return _level_row_col_text_from_indices(self, indices)

    def indices_from_level_row_col_text(self, texts: Iterable[str]) -> list[str]:
        """
        The index strings of the cells whose hexadecimal level-row-col text
        (see ``Cell.level_row_col_text``) is `texts`, in either case. Raise
        ValueError for text that is malformed or names no cell of this
        grid, or if the grid has no index strings.

        EXAMPLES::

            >>> WGS84_003_OGC.indices_from_level_row_col_text(["0-0-0", "6-438-b1f"])
            ['N', 'R553110']

        """
        return _indices_from_level_row_col_text(self, texts)

    def uint64_from_indices(self, indices: Iterable[str]) -> np.ndarray:
        """
        The uint64 zone identifiers (see ``Cell.uint64``) of cells given by
        index strings, as a uint64 array. Raise ValueError for an invalid
        index, or if the grid has no index strings.

        EXAMPLES::

            >>> WGS84_003_OGC.uint64_from_indices(["N", "R553110"]).tolist()
            [0, 3458765673461713695]

        """
        return self.uint64_from_level_row_col(*self.level_row_col_from_indices(indices))

    def indices_from_uint64(self, values: Iterable[int] | np.ndarray) -> list[str]:
        """
        The index strings of the cells whose uint64 zone identifiers (see
        ``Cell.uint64``) are `values`. Raise ValueError for a value naming
        no cell of this grid, or if the grid has no index strings.

        EXAMPLES::

            >>> WGS84_003_OGC.indices_from_uint64([0, 3458765673461713695])
            ['N', 'R553110']

        """
        self._require_index_strings()
        return self.indices_from_level_row_col(*self.level_row_col_from_uint64(values))

    def _parse_indices(
        self, indices: Iterable[str]
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Parse cell index strings into arrays: a validity mask, the base cell
        as a code 0-5 (the position in ``CELLS0``), the digits as an
        ``(len(indices), max_resolution)`` int64 array (zero beyond a cell's
        resolution) and each index's resolution. Invalid indices -- empty,
        unknown base cell, a character that is not a digit below
        ``N_side ** 2``, or finer than ``max_resolution`` -- get resolution
        0, base cell code -1 and zero digits. Raise ValueError if the grid
        has no index strings.
        """
        return _parse_indices(indices, self.N_side, self.max_resolution)

    def _index_geometry(
        self, face: np.ndarray, digits: np.ndarray, resolution: np.ndarray
    ) -> tuple[FloatArray, FloatArray, FloatArray, np.ndarray]:
        """
        The planar upper-left corner, width and region code (0 equatorial,
        1 north polar, -1 south polar) of the cells parsed by
        ``_parse_indices``, computed as ``Cell.ul_vertex`` and
        ``Cell.width`` compute them.
        """
        N = self.N_side
        levels = np.arange(1, digits.shape[1] + 1)
        active = levels[None, :] <= resolution[:, None]
        power = N ** np.where(active, resolution[:, None] - levels[None, :], 0)
        row = digits // N
        col = digits % N
        scale = np.power(float(N), -resolution.astype(np.float64))
        dx = np.where(active, col * power, 0).sum(axis=1) * scale
        dy = np.where(active, row * power, 0).sum(axis=1) * scale
        corners = np.array([self.ul_vertex[letter] for letter in CELLS0])
        safe_face = np.where(face >= 0, face, 0)
        w0 = self.cell_width(0)
        x = corners[safe_face, 0] + w0 * dx
        y = corners[safe_face, 1] - w0 * dy
        width = self.ellipsoid.R_A * (pi / 2) * scale
        region = np.where(face == 0, 1, np.where(face == 5, -1, 0)).astype(np.int8)
        return x, y, width, region

    def _nw_corner(
        self,
        face: np.ndarray,
        digits: np.ndarray,
        resolution: np.ndarray,
        x: FloatArray,
        y: FloatArray,
        width: FloatArray,
    ) -> np.ndarray:
        """
        For each cell, which of its planar corners (0 upper-left, 1 upper-
        right, 2 lower-right, 3 lower-left) is the ellipsoidal north-west
        vertex: the choice ``Cell.nw_vertex`` makes, by the same rules.
        """
        shape = self._shape_code(face, digits, resolution)
        dart = shape == 2
        skew = shape == 3
        shift = np.zeros(len(face), dtype=np.int64)
        if skew.any():
            R = self.ellipsoid.R_A
            nucleus_x = (x[skew] + width[skew] / 2) / R
            nucleus_y = (y[skew] - width[skew] / 2) / R
            triangle, _ = pjr._triangle_array(
                nucleus_x,
                nucleus_y,
                north_square=self.north_square,
                south_square=self.south_square,
                inverse=True,
            )
            north = face[skew] == 0
            i = np.where(
                north,
                (triangle - self.north_square) % 4,
                (triangle - self.south_square) % 4,
            )
            shift[skew] = np.where(north, (-i) % 4, i)
        if dart.any():
            # The polewards vertex is the corner nearest the polar square's
            # centre in Chebyshev distance.
            centres = np.array(
                [self.cell([letter]).nucleus(plane=True) for letter in CELLS0]
            )
            cx, cy = centres[face[dart], 0], centres[face[dart], 1]
            xd, yd, wd = x[dart], y[dart], width[dart]
            corner_x = np.stack([xd, xd + wd, xd + wd, xd], axis=1)
            corner_y = np.stack([yd, yd, yd - wd, yd - wd], axis=1)
            distance = np.maximum(
                np.abs(corner_x - cx[:, None]), np.abs(corner_y - cy[:, None])
            )
            i = distance.argmin(axis=1)
            shift[dart] = np.where(face[dart] == 0, i, (i + 1) % 4)
        return shift

    def boundary_array(
        self, indices: Iterable[str], n: int = 2, plane: bool = False
    ) -> FloatArray:
        """
        Return the boundaries of the cells with index strings `indices` as one
        float64 array of shape ``(len(indices), 4*n - 4, 2)``: row `k` holds
        the points of ``cell.boundary(n=n, plane=plane)`` for the cell whose
        ``str()`` is ``indices[k]``, in that method's order (clockwise from
        the upper-left corner when `plane` = True, from the north-west vertex
        when `plane` = False), with `x` and `y` (or longitude and latitude)
        along the last axis. The rings are not closed; ``shapely.polygons``
        closes them itself. An invalid index gives a row of NaN.

        When `plane` = False every distinct planar point is projected once,
        in one array call per resolution and region, so adjacent cells'
        copies of a shared point are identical floats, except that a shared
        edge on the antimeridian is +180 in the western cell's ring and
        -180 in the eastern's. In the equatorial
        region the inverse projection is separable (longitude depends only on
        `x`, latitude only on `y`), so that call holds one point per distinct
        lattice column and one per distinct row: the number of projected
        points for a block of equatorial cells grows with the block's
        perimeter rather than its area, every coordinate is still one the
        projection computed rather than an interpolation, and all points in
        one lattice column (or row) share one longitude (or latitude) value
        across the whole block.

        A cell straddling the antimeridian yields a ring whose longitudes
        jump between -180 and 180; splitting such rings is the caller's
        concern. A cell whose edge lies on the antimeridian does not: that
        edge takes the sign that keeps the ring's longitude span under
        half a turn, +180 for a cell just west of it and -180 for a cell
        just east, the same as ``Cell.boundary`` gives.

        EXAMPLES::

            >>> rdggs = WGS84_003
            >>> indices = [str(c) for c in rdggs.cell(('P', 0)).subcells()]
            >>> b = rdggs.boundary_array(indices, n=3)
            >>> b.shape
            (9, 8, 2)
            >>> import shapely
            >>> polygons = shapely.polygons(b)
            >>> bool(shapely.is_valid(polygons).all())
            True
            >>> bool(np.isnan(rdggs.boundary_array(['P0', 'X9'])[1]).all())
            True

        """
        valid, face, digits, resolution = self._parse_indices(indices)
        n = max(n, 2)
        m = 4 * n - 4
        result = np.full((len(valid), m, 2), np.nan)
        if valid.any():
            result[valid] = self._boundary_array(
                face[valid], digits[valid], resolution[valid], n, plane
            )
        return result

    def shapes(self, indices: Iterable[str]) -> np.ndarray:
        """
        Return the ellipsoidal shape of each cell with index strings
        `indices` as one array of strings: entry `k` is
        ``cell.ellipsoidal_shape`` (``'quad'``, ``'cap'``, ``'dart'`` or
        ``'skew_quad'``) for the cell whose ``str()`` is ``indices[k]``,
        or the empty string for an invalid index.

        EXAMPLES::

            >>> WGS84_003.shapes(['P0', 'N', 'N0', 'N1', 'bad']).tolist()
            ['quad', 'cap', 'dart', 'skew_quad', '']

        """
        valid, face, digits, resolution = self._parse_indices(indices)
        names = np.array(["quad", "cap", "dart", "skew_quad", ""])
        code = np.full(len(valid), 4, dtype=np.int64)
        if valid.any():
            code[valid] = self._shape_code(
                face[valid], digits[valid], resolution[valid]
            )
        return names[code]

    def nuclei(
        self, indices: Iterable[str], plane: bool = False, authalic: bool = False
    ) -> FloatArray:
        """
        Return the nuclei of the cells with index strings `indices` as one
        float64 array of shape ``(len(indices), 2)``: row `k` is
        ``cell.nucleus(plane=plane)`` for the cell whose ``str()`` is
        ``indices[k]``, as `x`, `y` or longitude, latitude. An invalid index
        gives a row of NaN.

        With `authalic` = True the latitude is the authalic latitude: the
        nuclei on the sphere of radius ``ellipsoid.R_A`` that has the
        ellipsoid's area, where the rHEALPix projection is equal-area and
        its inverse is closed form. That is where the projection's inverse
        naturally lands, so this skips the series that converts to the
        ellipsoid and is what spherical formulas between nuclei should use.
        `authalic` with `plane` raises ValueError. See
        ``nuclei_from_level_row_col`` for cells given as positions.

        EXAMPLES::

            >>> rdggs = WGS84_003
            >>> rdggs.nuclei(['N4', 'P44', 'bad']).round(9).tolist()
            [[-180.0, 90.0], [-45.0, 0.0], [nan, nan]]
            >>> rdggs.nuclei(['P4', 'P1']).round(6).tolist()
            [[-45.0, 0.0], [-45.0, 26.490119]]
            >>> rdggs.nuclei(['P4', 'P1'], authalic=True).round(6).tolist()
            [[-45.0, 0.0], [-45.0, 26.3878]]

        """
        valid, face, digits, resolution = self._parse_indices(indices)
        result = np.full((len(valid), 2), np.nan)
        if valid.any():
            x, y, width, _ = self._index_geometry(
                face[valid], digits[valid], resolution[valid]
            )
            result[valid] = self._nuclei_from_corners(x, y, width, plane, authalic)
        return result

    def nuclei_from_level_row_col(
        self,
        level: Iterable[int] | np.ndarray,
        row: Iterable[int] | np.ndarray,
        col: Iterable[int] | np.ndarray,
        plane: bool = False,
        authalic: bool = False,
    ) -> FloatArray:
        """
        Return the nuclei of the cells at positions `level`, `row` and
        `col` (see ``Cell.level_row_col``; the three broadcast together)
        as ``nuclei`` returns them, one row per position. Every grid has
        positions, so this serves grids without index strings too. Raise
        ValueError if a position names no cell.

        EXAMPLES::

            >>> WGS84_003.nuclei_from_level_row_col(1, [4, 3], 4).round(6).tolist()
            [[-45.0, 0.0], [-45.0, 26.490119]]

        """
        face, level_, row_, col_ = _position_rc(self, level, row, col)
        corners = np.array([self.ul_vertex[letter] for letter in CELLS0])
        scale = np.power(float(self.N_side), -level_.astype(np.float64))
        w0 = self.cell_width(0)
        x = corners[face, 0] + w0 * (col_ * scale)
        y = corners[face, 1] - w0 * (row_ * scale)
        width = self.ellipsoid.R_A * (pi / 2) * scale
        return self._nuclei_from_corners(x, y, width, plane, authalic)

    def _nuclei_from_corners(
        self,
        x: FloatArray,
        y: FloatArray,
        width: FloatArray,
        plane: bool,
        authalic: bool,
    ) -> FloatArray:
        """The nuclei of cells with planar upper-left corners and widths, as
        an (n, 2) array in the plane, on the ellipsoid or on the authalic
        sphere."""
        if plane and authalic:
            raise ValueError("authalic nuclei are on the sphere, not in the plane")
        x, y = x + width / 2, y - width / 2
        if authalic:
            R = self.ellipsoid.R_A
            radians = self.ellipsoid.radians
            lon, beta = pjr._rhealpix_sphere_inverse_array(
                x / R,
                y / R,
                north_square=self.north_square,
                south_square=self.south_square,
            )
            if not radians:
                lon, beta = np.degrees(lon), np.degrees(beta)
            x = _wrap_longitude_array(lon + self.ellipsoid.lon_0, radians=radians)
            y = beta
        elif not plane:
            x, y = self.rhealpix(x, y, inverse=True)
        return np.stack([x, y], axis=1)

    def nucleus_distances(
        self, indices_a: Iterable[str], indices_b: Iterable[str], exact: bool = False
    ) -> FloatArray:
        """
        Return the distance between the nuclei of the cells with index
        strings `indices_a` and `indices_b`, pair by pair, as a float64
        array; one of the two may hold a single index to pair with every
        index of the other. The distance is in the ellipsoid's length
        units: metres on the WGS84 grids, and on the unit sphere the
        central angle in radians. A pair with an invalid index gives NaN.

        By default the distance is the great circle between the nuclei on
        the authalic sphere (see ``nuclei``), from a closed form in a few
        trigonometric operations: within 0.112 percent (``a / R_A - 1``)
        of the geodesic on the ellipsoid, at every distance. With `exact` =
        True it is that geodesic, from ``pyproj.Geod``, which takes about
        twenty times as long. Both measure nucleus to nucleus; the least
        distance between the cells' boundaries is ``Cell.distance``.

        EXAMPLES::

            >>> WGS84_003.nucleus_distances(['P4'], ['P1', 'P5']).round(1).tolist()
            [2934192.8, 3335851.6]
            >>> WGS84_003.nucleus_distances(['P4'], ['P1', 'P5'], exact=True).round(1).tolist()
            [2931135.7, 3339584.7]

        """
        return self._nucleus_inverse(indices_a, indices_b, exact)[0]

    def bearings(
        self, indices_a: Iterable[str], indices_b: Iterable[str], exact: bool = False
    ) -> FloatArray:
        """
        Return the initial bearing from the nucleus of each cell of
        `indices_a` to the nucleus of the corresponding cell of
        `indices_b`, pair by pair as ``nucleus_distances`` pairs them:
        clockwise from north, from -180 to 180 degrees (radians on a
        grid in radians). A pair with an invalid index gives NaN.

        By default the bearing is on the authalic sphere, within 0.064
        degrees of the geodesic's azimuth at short range and 0.1 degrees
        up to 5,000 km, more beyond, and with no meaningful value between
        near-antipodal nuclei, where the geodesic's own azimuth is
        unstable. With `exact` = True it is the geodesic's azimuth, from
        ``pyproj.Geod``.

        EXAMPLES::

            >>> WGS84_003.bearings(['P4'], ['P1', 'P5']).round(3).tolist()
            [0.0, 90.0]
            >>> WGS84_003.bearings(['P1'], ['P2'], exact=True).round(3).tolist()
            [83.184]

        """
        return self._nucleus_inverse(indices_a, indices_b, exact)[1]

    def _nucleus_inverse(
        self, indices_a: Iterable[str], indices_b: Iterable[str], exact: bool
    ) -> tuple[FloatArray, FloatArray]:
        """Distances and bearings between paired nuclei; see
        ``nucleus_distances``."""
        a = self.nuclei(indices_a, authalic=not exact)
        b = self.nuclei(indices_b, authalic=not exact)
        if len(a) != len(b) and 1 not in (len(a), len(b)):
            raise ValueError(
                f"{len(a)} and {len(b)} indices cannot be paired; give equal "
                "numbers, or one index against many"
            )
        a, b = np.broadcast_arrays(a, b)
        return self._inverse(a[:, 0], a[:, 1], b[:, 0], b[:, 1], exact)

    def _inverse(
        self,
        lon_a: Any,
        lat_a: Any,
        lon_b: Any,
        lat_b: Any,
        exact: bool,
    ) -> tuple[Any, Any]:
        """
        The distance and initial bearing from each point `a` to its `b`,
        floats or arrays, in the grid's angular unit: the geodesic on the
        ellipsoid when `exact`, where the latitudes are geodetic, else
        the great circle on the authalic sphere, where they are authalic.
        """
        E = self.ellipsoid
        if exact:
            geod = _geod(E.a, E.f)
            if np.ndim(lon_a) and np.size(lon_a) == 1:
                # pyproj probes a one-element array as a scalar, which numpy
                # deprecates; give it the scalar.
                azimuth, _, distance = geod.inv(
                    float(lon_a[0]),
                    float(lat_a[0]),
                    float(lon_b[0]),
                    float(lat_b[0]),
                    radians=E.radians,
                )
                return np.array([distance]), np.array([azimuth])
            azimuth, _, distance = geod.inv(
                lon_a, lat_a, lon_b, lat_b, radians=E.radians
            )
            return distance, azimuth
        if not E.radians:
            lon_a, lat_a, lon_b, lat_b = (
                np.radians(v) for v in (lon_a, lat_a, lon_b, lat_b)
            )
        dl = lon_b - lon_a
        cos_a, cos_b = np.cos(lat_a), np.cos(lat_b)
        h = np.sin((lat_b - lat_a) / 2) ** 2 + cos_a * cos_b * np.sin(dl / 2) ** 2
        distance = 2 * E.R_A * np.arcsin(np.sqrt(np.clip(h, 0, 1)))
        bearing = np.arctan2(
            np.sin(dl) * cos_b,
            cos_a * np.sin(lat_b) - np.sin(lat_a) * cos_b * np.cos(dl),
        )
        if not E.radians:
            bearing = np.degrees(bearing)
        return distance, bearing

    def rings(self, indices: Iterable[str]) -> np.ndarray:
        """
        Return the isolatitude ring of each cell with index strings `indices`
        as one int64 array: entry `k` is ``cell.ring()`` for the cell whose
        ``str()`` is ``indices[k]``, or -1 for an invalid index. Ring numbers
        are only comparable within one resolution, so the valid indices must
        all share one resolution; otherwise raise a ValueError.
        See :doc:`isolatitude`.

        EXAMPLES::

            >>> WGS84_003.rings(['N4', 'N0', 'P4', 'S8', 'bad']).tolist()
            [0, 1, 3, 5, -1]

        """
        valid, face, digits, resolution = self._parse_indices(indices)
        result = np.full(len(valid), -1, dtype=np.int64)
        if not valid.any():
            return result
        resolutions = np.unique(resolution[valid])
        if len(resolutions) > 1:
            raise ValueError(
                f"indices span resolutions {resolutions.tolist()}; "
                "ring numbers are only comparable within one resolution"
            )
        N = self.N_side
        k = int(resolutions[0])
        n = N**k
        q = -(-n // 2)
        d = digits[valid][:, :k]
        power = N ** np.arange(k - 1, -1, -1)
        row = ((d // N) * power).sum(axis=1)
        col = ((d % N) * power).sum(axis=1)
        m = np.maximum(np.abs(2 * row - (n - 1)), np.abs(2 * col - (n - 1))) // 2
        f = face[valid]
        result[valid] = np.where(
            f == 0, m, np.where(f == 5, q + n + (q - 1 - m), q + row)
        )
        return result

    def _ring_layout(self, resolution: int) -> tuple[int, int]:
        """
        The cells per base-cell side `n` and rings per polar cap `q` of
        resolution `resolution`; raise a ValueError for a negative resolution.
        """
        if resolution < 0:
            raise ValueError(f"resolution must be nonnegative, not {resolution}")
        n = self.N_side**resolution
        return n, -(-n // 2)

    def ring_table(self, resolution: int) -> RingTable:
        """
        Return the isolatitude rings of resolution `resolution` as a
        ``RingTable``: for each ring, numbered 0 at the north pole through
        ``n + 2 * q - 1`` at the south pole (``n = N_side ** resolution``
        cells per base-cell side, ``q = ceil(n / 2)`` rings per polar cap),
        the number of cells on it, the nucleus latitude they share, that
        latitude on the authalic sphere, and the longitude of the first
        nucleus and the constant step to the next, in ``cells_on_ring``
        order. Nothing is projected: the table comes from the closed forms
        of the rHEALPix projection, the latitudes converted from the
        authalic sphere to the ellipsoid.
        See :doc:`isolatitude`.

        EXAMPLES::

            >>> table = WGS84_003.ring_table(1)
            >>> table.population.tolist()
            [1, 8, 12, 12, 12, 8, 1]
            >>> table.latitude.round(6).tolist()
            [90.0, 58.528017, 26.490119, 0.0, -26.490119, -58.528017, -90.0]
            >>> table.authalic_latitude.round(6).tolist()
            [90.0, 58.413662, 26.3878, 0.0, -26.3878, -58.413662, -90.0]
            >>> table.first_longitude.tolist()
            [nan, -180.0, -165.0, -165.0, -165.0, -180.0, nan]
            >>> table.longitude_spacing.tolist()
            [nan, 45.0, 30.0, 30.0, 30.0, 45.0, nan]

        """
        n, q = self._ring_layout(resolution)
        m = np.arange(q)
        sigma = (2 * m + (n % 2 == 0)) / n
        cap_sin = 1 - sigma**2 / 3
        belt_sin = (2 / 3) * (1 - (2 * np.arange(n) + 1) / n)
        sin_beta = np.concatenate([cap_sin, belt_sin, -cap_sin[::-1]])
        beta = np.arcsin(np.clip(sin_beta, -1, 1))
        phi = _auth_lat_array(beta, self.ellipsoid.e, radians=True, inverse=True)

        cap_count = 8 * m + (4 if n % 2 == 0 else 0)
        if n % 2:
            cap_count[0] = 1
        population = np.concatenate([cap_count, np.full(n, 4 * n), cap_count[::-1]])

        quarter = pi / 2 if self.ellipsoid.radians else 90.0
        with np.errstate(divide="ignore"):
            cap_step = quarter / (2 * m + (n % 2 == 0))
        cap_step = np.where(cap_count == 1, np.nan, cap_step)
        step = np.concatenate([cap_step, np.full(n, quarter / n), cap_step[::-1]])
        cap_first = np.where(cap_count == 1, np.nan, -2 * quarter)
        first = np.concatenate(
            [cap_first, np.full(n, -2 * quarter + quarter / (2 * n)), cap_first[::-1]]
        )

        scale = 1.0 if self.ellipsoid.radians else 180 / pi
        return RingTable(
            population=population,
            latitude=phi * scale,
            authalic_latitude=beta * scale,
            first_longitude=first,
            longitude_spacing=step,
        )

    def cells_on_ring(self, resolution: int, ring: int) -> np.ndarray:
        """
        Return the index strings, as a numpy string array, of the cells of
        resolution `resolution` on isolatitude ring `ring` (numbered as in
        ``ring_table``), in increasing nucleus longitude from the
        ``first_longitude`` of the ring; raise a ValueError if there is no
        such ring.
        See :doc:`isolatitude`.

        EXAMPLES::

            >>> WGS84_003.cells_on_ring(1, 1).tolist()
            ['N6', 'N7', 'N8', 'N5', 'N2', 'N1', 'N0', 'N3']
            >>> WGS84_003.cells_on_ring(1, 3).tolist()
            ['O3', 'O4', 'O5', 'P3', 'P4', 'P5', 'Q3', 'Q4', 'Q5', 'R3', 'R4', 'R5']

        """
        n, q = self._ring_layout(resolution)
        if not 0 <= ring < n + 2 * q:
            raise ValueError(
                f"resolution {resolution} has rings 0 to {n + 2 * q - 1}, not {ring}"
            )
        if q <= ring < q + n:
            rows = np.full(4 * n, ring - q)
            cols = np.tile(np.arange(n), 4)
            face = np.repeat(np.arange(1, 5), n)
        else:
            m = ring if ring < q else n + 2 * q - 1 - ring
            # Chebyshev distance from the centre, in half cell widths.
            d = 2 * m + (n % 2 == 0)
            lo, hi = (n - 1 - d) // 2, (n - 1 + d) // 2
            if d == 0:
                rows = cols = np.array([lo])
            else:
                span = np.arange(lo, hi + 1)
                inner = span[1:-1]
                rows = np.concatenate(
                    [np.full(len(span), lo), np.full(len(span), hi), inner, inner]
                )
                cols = np.concatenate(
                    [span, span, np.full(len(inner), lo), np.full(len(inner), hi)]
                )
            face = np.full(len(rows), 0 if ring < q else 5)
        N = self.N_side
        power = N ** np.arange(resolution - 1, -1, -1)
        digits = ((rows[:, None] // power) % N) * N + (cols[:, None] // power) % N
        indices = self._format_indices(face, digits, resolution)
        if len(indices) == 1:
            return indices
        longitude = self.nuclei(indices)[:, 0]
        half_turn = pi if self.ellipsoid.radians else 180.0
        longitude = np.where(
            longitude >= half_turn, longitude - 2 * half_turn, longitude
        )
        return indices[np.argsort(longitude, kind="stable")]

    def centroids(self, indices: Iterable[str], plane: bool = False) -> FloatArray:
        """
        Return the centroids of the cells with index strings `indices` as one
        float64 array of shape ``(len(indices), 2)``: row `k` is
        ``cell.centroid(plane=plane)`` for the cell whose ``str()`` is
        ``indices[k]``, as `x`, `y` or longitude, latitude. An invalid index
        gives a row of NaN.

        The ellipsoidal centroids use the quadrature rules ``Cell.centroid``
        uses, evaluated for all cells of each shape in one projection call;
        the weighted sums are ordinary array sums rather than ``fsum``, so
        the two can differ in the last bits.

        EXAMPLES::

            >>> rdggs = WGS84_003
            >>> c = rdggs.centroids(['P44', 'N4', 'N0'])
            >>> c.round(9).tolist()
            [[-45.0, 0.0], [-180.0, 90.0], [90.0, 53.008107449]]
            >>> lat = rdggs.cell(['N', 0]).centroid(plane=False)[1]
            >>> bool(abs(lat - c[2, 1]) < 1e-9)
            True

        """
        valid, face, digits, resolution = self._parse_indices(indices)
        result = np.full((len(valid), 2), np.nan)
        if valid.any():
            result[valid] = self._centroids(
                face[valid], digits[valid], resolution[valid], plane
            )
        return result

    def _centroids(
        self,
        face: np.ndarray,
        digits: np.ndarray,
        resolution: np.ndarray,
        plane: bool,
    ) -> FloatArray:
        """
        ``centroids`` for the valid cells parsed by ``_parse_indices``, as a
        ``(len(face), 2)`` array.
        """
        result = np.empty((len(face), 2))
        x, y, width, region = self._index_geometry(face, digits, resolution)
        nucleus_x, nucleus_y = x + width / 2, y - width / 2
        if plane:
            result[:, 0] = nucleus_x
            result[:, 1] = nucleus_y
            return result
        lon, lat = self.rhealpix(nucleus_x, nucleus_y, inverse=True)
        out_lon, out_lat = lon.copy(), lat.copy()
        shape = self._shape_code(face, digits, resolution)
        # Quads: mean latitude along the nucleus meridian by 20-point
        # Gauss-Legendre quadrature over the planar y range, as fixed_quad
        # evaluates it; the mean longitude is the nucleus longitude.
        quad = shape == 0
        if quad.any():
            # Latitude is independent of x in the equatorial region, so
            # quads in one planar row (same y and width) share their mean
            # latitude: integrate once per distinct row and broadcast.
            rows, inverse = np.unique(
                np.column_stack([y[quad], width[quad], nucleus_x[quad] * 0]),
                axis=0,
                return_inverse=True,
            )
            nodes, weights = roots_legendre(20)
            y1 = (rows[:, 0] - rows[:, 1])[:, None]
            y2 = rows[:, 0][:, None]
            ys = (y2 - y1) * (nodes + 1) / 2.0 + y1
            x_rep = np.zeros(len(rows))
            np.put(x_rep, inverse, nucleus_x[quad])
            xs = np.broadcast_to(x_rep[:, None], ys.shape)
            phis = self.rhealpix(xs.ravel(), ys.ravel(), inverse=True)[1].reshape(
                ys.shape
            )
            integral = (y2 - y1)[:, 0] / 2.0 * np.sum(weights * phis, axis=1)
            out_lat[quad] = ((1 / (y2 - y1)[:, 0]) * integral)[inverse.ravel()]
        # Darts and skew quads: area-weighted means over the planar square by
        # the fixed product rules of Cell._centroid_quadrature.
        t, w = _gauss_legendre_unit(_CENTROID_QUADRATURE_ORDER)
        u, v = np.meshgrid(t, t, indexing="ij")
        rules = {}
        rules["skew"] = (u.ravel(), v.ravel(), np.outer(w, w).ravel())
        a, b = u.ravel(), (u * v).ravel()
        tri_w = (np.outer(w, w) * t[:, None]).ravel()
        s_r, r_r = np.concatenate([a, b]), np.concatenate([b, a])
        rules["rising"] = (s_r, r_r, np.concatenate([tri_w, tri_w]))
        rules["falling"] = (1 - s_r, r_r, np.concatenate([tri_w, tri_w]))
        centres = np.array(
            [self.cell([letter]).nucleus(plane=True) for letter in CELLS0]
        )
        safe = np.where(face >= 0, face, 0)
        rising = (nucleus_x - centres[safe, 0]) * (nucleus_y - centres[safe, 1]) > 0
        kinds = {
            "skew": shape == 3,
            "rising": (shape == 2) & rising,
            "falling": (shape == 2) & ~rising,
        }
        # Project each group in chunks of about 200,000 points, so the
        # working set stays a few tens of megabytes however many cells there
        # are (each dart or skew quad needs several hundred points, and the
        # array projection holds a dozen or so temporaries the size of its
        # input).
        for kind, members in kinds.items():
            s_u, r_u, weights_u = rules[kind]
            chunk = max(1, 200_000 // len(s_u))
            for code, region_name in ((1, "north_polar"), (-1, "south_polar")):
                group = np.flatnonzero(members & (region == code))
                for start in range(0, len(group), chunk):
                    rows = group[start : start + chunk]
                    x1 = x[rows][:, None]
                    y1 = (y[rows] - width[rows])[:, None]
                    wg = width[rows][:, None]
                    xs = x1 + wg * s_u
                    ys = y1 + wg * r_u
                    lons, lats = self.rhealpix(
                        xs.ravel(), ys.ravel(), inverse=True, region=region_name
                    )
                    lons, lats = lons.reshape(xs.shape), lats.reshape(xs.shape)
                    out_lat[rows] = np.sum(weights_u * lats, axis=1)
                    if kind == "skew":
                        out_lon[rows] = np.sum(weights_u * lons, axis=1)
        result[:, 0] = out_lon
        result[:, 1] = out_lat
        return result

    def _shape_code(
        self, face: np.ndarray, digits: np.ndarray, resolution: np.ndarray
    ) -> np.ndarray:
        """
        ``Cell.ellipsoidal_shape`` as a code: 0 quad, 1 cap, 2 dart, 3 skew
        quad, for the cells parsed by ``_parse_indices``.
        """
        N = self.N_side
        levels = np.arange(1, digits.shape[1] + 1)
        active = levels[None, :] <= resolution[:, None]
        polar = (face == 0) | (face == 5)
        centre = (N**2 - 1) // 2
        cap = polar & (
            (resolution == 0)
            | ((N % 2 == 1) & (~active | (digits == centre)).all(axis=1))
        )
        diagonal = np.isin(digits, [i * (N + 1) for i in range(N)])
        anti = np.isin(digits, [(i + 1) * (N - 1) for i in range(N)])
        dart = (
            polar
            & ~cap
            & ((~active | diagonal).all(axis=1) | (~active | anti).all(axis=1))
        )
        return np.where(~polar, 0, np.where(cap, 1, np.where(dart, 2, 3)))

    def _boundary_array(
        self,
        face: np.ndarray,
        digits: np.ndarray,
        resolution: np.ndarray,
        n: int,
        plane: bool,
    ) -> FloatArray:
        """
        ``boundary_array`` for the valid cells parsed by ``_parse_indices``.
        """
        m = 4 * n - 4
        count = len(face)
        ul_x, ul_y, width, region_code = self._index_geometry(face, digits, resolution)
        shift = self._nw_corner(face, digits, resolution, ul_x, ul_y, width)
        # The planar boundary of every cell, clockwise from the upper-left
        # corner, with the same arithmetic as Cell.boundary(plane=True) so
        # the coordinates are identical to it: the north edge, then the east,
        # south and west edges from the previous corner.
        delta = width / (n - 1)
        steps = np.arange(1, n) * delta[:, None]
        x0, y0 = ul_x[:, None], ul_y[:, None]
        x_north = x0 + steps
        x_east = x_north[:, -1:]
        y_east = y0 - steps
        y_south = y_east[:, -1:]
        x_south = x_east - steps
        x_west = x_south[:, -1:]
        y_west = y_south + steps[:, :-1]
        ones = np.ones((1, n - 1))
        x = np.concatenate(
            [x0, x_north, x_east * ones, x_south, x_west * ones[:, 1:]], 1
        )
        y = np.concatenate([y0, y0 * ones, y_east, y_south * ones, y_west], 1)
        if plane:
            return np.stack([x, y], axis=-1)
        # Rotate each ring to start at the north-west vertex, as
        # Cell.boundary(plane=False) does.
        order = (np.arange(m) + (shift * (n - 1))[:, None]) % m
        x = np.take_along_axis(x, order, axis=1)
        y = np.take_along_axis(y, order, axis=1)
        # All boundary points lie on the fine lattice of pitch w/(n - 1)
        # anchored at the planar image's corner, shared with every
        # same-resolution neighbour's points, so integer lattice keys
        # identify coincident points robustly. Each point is projected once,
        # from the planar coordinates its key denotes rather than from any
        # one cell's arithmetic for it (which differs from a neighbour's in
        # the last bit), so a cell's boundary is the same whatever cells it
        # is computed with, and a shared edge gets one set of coordinates.
        R = self.ellipsoid.R_A
        x_anchor, y_anchor = -pi * R, -3 * pi * R / 4
        cols = np.rint((x - x_anchor) / delta[:, None]).astype(np.int64)
        rows = np.rint((y - y_anchor) / delta[:, None]).astype(np.int64)

        # The planar point a lattice key denotes, kept within the image,
        # which the rounding can overshoot by a bit at its edges.
        def lattice_x(col: np.ndarray, pitch: float) -> FloatArray:
            return np.minimum(x_anchor + col * pitch, -x_anchor)

        def lattice_y(row: np.ndarray, pitch: float) -> FloatArray:
            return np.minimum(y_anchor + row * pitch, -y_anchor)

        lon = np.empty((count, m))
        lat = np.empty((count, m))
        for res in np.unique(resolution):
            at = resolution == res
            pitch = delta[at][0]
            equatorial = at & (region_code == 0)
            if equatorial.any():
                # Longitude depends on x alone here and latitude on y alone,
                # so each column and each row is projected once.
                xs, ys = x[equatorial].ravel(), y[equatorial].ravel()
                col_ids, col_first, col_inv = np.unique(
                    cols[equatorial].ravel(), return_index=True, return_inverse=True
                )
                row_ids, row_first, row_inv = np.unique(
                    rows[equatorial].ravel(), return_index=True, return_inverse=True
                )
                lons, lats = self.rhealpix(
                    np.concatenate([lattice_x(col_ids, pitch), xs[row_first]]),
                    np.concatenate([ys[col_first], lattice_y(row_ids, pitch)]),
                    inverse=True,
                    region="equatorial",
                )
                lon[equatorial] = lons[: len(col_ids)][col_inv].reshape(-1, m)
                lat[equatorial] = lats[len(col_ids) :][row_inv].reshape(-1, m)
            for code, region in ((1, "north_polar"), (-1, "south_polar")):
                polar = at & (region_code == code)
                if not polar.any():
                    continue
                c, r = cols[polar].ravel(), rows[polar].ravel()
                _, first, inverse = np.unique(
                    c * (1 << 32) + r, return_index=True, return_inverse=True
                )
                lons, lats = self.rhealpix(
                    lattice_x(c[first], pitch),
                    lattice_y(r[first], pitch),
                    inverse=True,
                    region=region,
                )
                lon[polar] = lons[inverse].reshape(-1, m)
                lat[polar] = lats[inverse].reshape(-1, m)
        lon = _normalise_antimeridian_rings(lon, radians=self.ellipsoid.radians)
        return np.stack([lon, lat], axis=-1)

    def cell_boundaries(
        self, cells: Iterable[Cell], n: int = 2, plane: bool = True
    ) -> dict[Cell, list[tuple[float, float]]]:
        """
        Return a dictionary mapping each cell in `cells` to its boundary
        points -- each value agreeing with that cell's own
        ``boundary(n=n, plane=plane)`` in point count, order, and
        coordinates (up to floating point) -- while computing the
        projection of every shared boundary point only once.

        Adjacent cells share their common edge's points (and cells
        meeting at a corner share that corner point), so computing each
        cell's boundary independently projects every interior edge of a
        map of cells twice. This method projects each distinct planar
        boundary point once and reuses it, roughly halving the projection
        work for contiguous sets of cells; as a corollary, two adjacent
        cells' copies of their shared points are identical floats rather
        than two independently computed (and potentially last-digit
        different) values, which helps downstream consumers that dissolve
        or snap cell geometries; the one exception is an edge on the
        antimeridian, which is +180 in the western cell's ring and -180 in
        the eastern's (see ``boundary_array``).

        Points are shared only between cells of the same region
        ('equatorial', 'north_polar', 'south_polar'): the inverse
        projection takes a per-cell region hint that legitimately
        disambiguates points lying exactly on a region boundary, so
        edges along those parallels are computed per region, exactly as
        ``boundary()`` computes them.

        This is ``boundary_array`` repackaged as a dictionary of point
        lists; see it for how the points are shared and projected.

        `cells` may mix resolutions; sharing happens per resolution.
        For `plane` = True there is no projection work to share and this
        is simply a convenience over calling ``boundary()`` per cell.

        EXAMPLES::

            >>> rdggs = WGS84_003
            >>> cells = list(rdggs.cell(('P', 0)).subcells())
            >>> boundaries = rdggs.cell_boundaries(cells, n=3, plane=False)
            >>> all(len(b) == 4 * 3 - 4 for b in boundaries.values())
            True

        """
        if plane:
            return {cell: cell.boundary(n=n, plane=True) for cell in cells}
        cell_list = list(cells)
        boundaries = self.boundary_array([str(cell) for cell in cell_list], n=n)
        return {
            cell: list(zip(row[:, 0], row[:, 1], strict=True))
            for cell, row in zip(cell_list, boundaries, strict=True)
        }

    def cells_from_region(
        self,
        resolution: int,
        ul: tuple[float, float],
        dr: tuple[float, float],
        plane: bool = True,
    ) -> list[list[Cell]]:
        """
        If `plane` = True, then return a list of lists of resolution
        `resolution` cells that cover the axis-aligned rectangle whose
        upper left and lower right vertices are the points `ul` and `dr`,
        respectively.
        In the output, sort each sublist of cells from left to right (in the
        planar DGGS) and sort the sublists from top to bottom.

        If `plane` = False, then return a list of lists of resolution
        `resolution`
        cells that cover the longitude-latitude aligned ellipsoidal quadrangle
        whose northwest and southeast vertices are the points `ul` and `dr`,
        respectively. Defunct quads with `ul` = (stuff, pi/2) or
        `dr` = (stuff, -pi/2) also work
        (and rely on the fact that the north and south pole can both
        be specified by infinitely many longitudes).

        To specify an ellipsoidal cap region, set `ul` = (-pi, pi/2) and
        `dr` = (-pi, phi) for a northern cap from latitudes pi/2 to phi, or
        set `ul` = (-pi, phi) and `dr` = (-pi, -pi/2) for a southern cap from
        latitudes phi to -pi/2. (As usual, if `self.ellipsoid.radians` = False,
        then use degrees instead of radians when specifying ul and dr.)

        In the output, sort each sublist of cells from west to east (in the
        ellipsoidal DGGS) and sort the sublists from north to south.

        Return the empty list if if `ul[0] > dr[0]` or `ul[1] < dr[1]`.

        NOTE:

        If `plane` = True, then the resulting list is a matrix, that is,
        each sublist has the same length.  This is not necessarily so if
        `plane` = False; see the examples below.

        EXAMPLES::

            >>> rdggs = WGS84_003_RADIANS
            >>> R_A = rdggs.ellipsoid.R_A
            >>> ul = R_A*np.array((-0.1, pi/4))
            >>> dr = R_A*np.array((0.1, -pi/4))  # Rectangle
            >>> M = rdggs.cells_from_region(1, ul, dr)
            >>> for row in M:
            ...     print([str(cell) for cell in row])
            ['P2', 'Q0']
            ['P5', 'Q3']
            ['P8', 'Q6']

            >>> ul = (0, pi/3)
            >>> dr = (pi/2, 0)  # Quad
            >>> M = rdggs.cells_from_region(1, ul, dr, plane=False)
            >>> for row in M:
            ...     print([str(cell) for cell in row])
            ['N2', 'N1', 'N0']
            ['Q0', 'Q1', 'Q2', 'R0']
            ['Q3', 'Q4', 'Q5', 'R3']

            >>> ul = (0, -pi/6)
            >>> dr = (pi/2, -pi/2)  # Defunct quad / lune segment
            >>> M = rdggs.cells_from_region(1, ul, dr, plane=False)
            >>> for row in M:
            ...     print([str(cell) for cell in row])
            ['Q6', 'Q7', 'Q8', 'R6']
            ['S8', 'S7', 'S6']
            ['S4']

            >>> ul = (-pi, -pi/5)
            >>> dr = (-pi, -pi/2)  # Cap
            >>> M = rdggs.cells_from_region(1, ul, dr, plane=False)
            >>> for row in M:
            ...     print([str(cell) for cell in row])
            ['O6', 'O7', 'O8', 'P6', 'P7', 'P8', 'Q6', 'Q7', 'Q8', 'R6', 'R7', 'R8']
            ['S0', 'S1', 'S2', 'S5', 'S8', 'S7', 'S6', 'S3']
            ['S4']

        """
        if ul[0] > dr[0] or ul[1] < dr[1]:
            return []
        if plane:
            # Rectangle region.
            # Get the four corner cells.
            ur_cell = self.cell_from_point(resolution, (dr[0], ul[1]), plane)
            dl_cell = self.cell_from_point(resolution, (ul[0], dr[1]), plane)
            ul_cell = self.cell_from_point(resolution, ul, plane)
            dr_cell = self.cell_from_point(resolution, dr, plane)
            if ul_cell is None or ur_cell is None or dl_cell is None or dr_cell is None:
                return []
            if ul_cell == dr_cell:
                return [[ul_cell]]
            # Starting from ul, collect cells from left to right and
            # then top to bottom, ending at dr.
            result = []
            row_start = ul_cell
            row_end = ur_cell
            while True:
                row = []
                current = row_start
                while current != row_end:
                    row.append(current)
                    nxt = current.neighbor("right", plane)
                    assert nxt is not None
                    current = nxt
                row.append(current)
                result.append(row)
                if current == dr_cell:
                    # Done.
                    break
                # Update row start and end cells to their down neighbors,
                # and collect another row of cells.
                next_start = row_start.neighbor("down", plane)
                next_end = row_end.neighbor("down", plane)
                assert next_start is not None and next_end is not None
                row_start = next_start
                row_end = next_end
                current = row_start
            return result
        # Ellipsoid: quad or cap region.
        phi_min = dr[1]
        phi_max = ul[1]
        # Get the cell nucleus latitudes between phi_min and phi_max.
        phis = self.cell_latitudes(resolution, phi_min, phi_max, True, plane)
        # Collect the cells along the parallels of phis.
        PI = self.ellipsoid.pi()
        if (ul == (-PI, PI / 2) and dr[0] == -PI) or (
            dr == (-PI, -PI / 2) and ul[0] == -PI
        ):
            # Cap.
            lam_min = -PI
            lam_max = PI
        else:
            # Quad.
            lam_min = ul[0]
            lam_max = dr[0]
        result = []
        for phi in reversed(phis):
            cells = self.cells_from_parallel(resolution, phi, lam_min, lam_max)
            result.append(cells)
        # Add the cells along parallels phi_min and phi_max if necessary.
        ul_cell = self.cell_from_point(resolution, ul, plane)
        if not result or result[0][0] != ul_cell:
            # Add cells along phi_max parallel.
            cells = self.cells_from_parallel(resolution, phi_max, lam_min, lam_max)
            result.insert(0, cells)
            ul_cell = self.cell_from_point(resolution, ul, plane)
        dl_cell = self.cell_from_point(resolution, (ul[0], dr[1]), plane)
        if not result or result[-1][0] != dl_cell:
            # Add cells along phi_min parallel.
            cells = self.cells_from_parallel(resolution, phi_min, lam_min, lam_max)
            result.append(cells)
        return result

    def random_point(
        self, plane: bool = True, rng: Random | None = None
    ) -> tuple[float, float]:
        """
        Return a point in this DGGS sampled uniformly at
        random from the plane or from the ellipsoid.
        The draw comes from `rng`, a ``random.Random``, so a seeded one
        makes it reproducible; by default it is fresh and unseeded.

        EXAMPLES::

            >>> from random import Random
            >>> rdggs = RHEALPixDGGS()
            >>> print(rdggs.random_point(rng=Random(1)))
            (-14318770.45545909, 3024934.1268202867)

        """
        if rng is None:
            rng = Random()
        # The six resolution 0 cells have equal area, so a uniform choice
        # of cell then a uniform point within it is uniform overall.
        c = self.cell([CELLS0[rng.randint(0, 5)]])
        return c.random_point(plane=plane, rng=rng)

    def random_cell(
        self, resolution: int | None = None, rng: Random | None = None
    ) -> Cell:
        """
        Return a cell of the given resolution chosen uniformly at random
        from all cells at that resolution.
        If `resolution=None`, then the cell resolution is first chosen
        uniformly at random from [0,..,self.max_resolution].
        The draw comes from `rng`, a ``random.Random``, so a seeded one
        makes it reproducible; by default it is fresh and unseeded.

        EXAMPLES::

            >>> from random import Random
            >>> print(RHEALPixDGGS().random_cell(rng=Random(1)))
            R1417

        """
        if rng is None:
            rng = Random()
        if resolution is None:
            resolution = rng.randint(0, self.max_resolution)
        suid: list[str | int] = []
        suid.append(CELLS0[rng.randint(0, 5)])
        for _ in range(1, resolution + 1):
            suid.append(rng.randint(0, self.N_side**2 - 1))
        return Cell(self, suid)

    def minimal_cover(
        self, resolution: int, points: list[tuple[float, float]], plane: bool = True
    ) -> list[Cell]:
        """
        Find the minimal set of resolution `resolution` cells that covers
        the list of points `points`.
        If `plane` = True, then assume `points` is a list of x-y
        coordinates in the planar DGGS.
        If `plane` = False, then assume `points` is a list of
        longitude-latitude coordinates in the ellipsoidal DGGS.
        This method will be made redundant by standard GIS rasterization
        tools that implement the rHEALPix projection.

        EXAMPLES::

            >>> rdggs = RHEALPixDGGS()
            >>> c1 = rdggs.cell(['N', 0, 2, 1])
            >>> c2 = rdggs.cell(['P', 7, 3, 3])
            >>> points = [c.nucleus() for c in [c1, c2]]
            >>> for r in range(5):
            ...     cover = sorted(rdggs.minimal_cover(r, points))
            ...     print([str(c) for c in cover])
            ['N', 'P']
            ['N0', 'P7']
            ['N02', 'P73']
            ['N021', 'P733']
            ['N0214', 'P7334']

        """
        cover: dict[str, Cell] = {}  # Use a dictionary to ignore repeated cells.
        for p in points:
            c = self.cell_from_point(resolution, p, plane=plane)
            if c is not None:
                cover[str(c)] = c
        return list(cover.values())


# Some common rHEALPix DGGSs.
WGS84_002 = RHEALPixDGGS(
    ellipsoid=WGS84_ELLIPSOID, north_square=0, south_square=0, N_side=2
)
WGS84_003 = RHEALPixDGGS(
    ellipsoid=WGS84_ELLIPSOID, north_square=0, south_square=0, N_side=3
)
WGS84_003_RADIANS = RHEALPixDGGS(
    ellipsoid=WGS84_ELLIPSOID_RADIANS, north_square=0, south_square=0, N_side=3
)
# The OGC-registered rHEALPix DGGRS: WGS84_003 rotated so that 50 degrees
# east is the central meridian.
WGS84_003_OGC = RHEALPixDGGS.from_uri(_OGC_RHEALPIX_URI)
WGS84_003_OGC_RADIANS = RHEALPixDGGS.from_uri(_OGC_RHEALPIX_URI, radians=True)
UNIT_003 = RHEALPixDGGS(ellipsoid=UNIT_SPHERE, north_square=0, south_square=0, N_side=3)
UNIT_003_RADIANS = RHEALPixDGGS(
    ellipsoid=UNIT_SPHERE_RADIANS, north_square=0, south_square=0, N_side=3
)
