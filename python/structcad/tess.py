"""Triangles for display and export: few, closed along the edges, with a guaranteed distance from the shape and the normals of the exact surfaces.
The triangulation is in src/tess.cpp."""
from functools import cached_property
import numpy as np
from . import _core
from .io import _face_uses


class Facets:
    """Triangles of a shape, face by face.

    Made by :meth:`structcad.api.Shape.tessellate`.

    Parameters
    ----------
    shape : Shape
        Triangulated shape.
    tess : _core.Tess
        Triangles in the kernel.

    Attributes
    ----------
    shape : Shape
        Triangulated shape.
    nodes : numpy.ndarray
        Points on the exact vertices, edges and faces, shape (n, 3). Neighbouring faces share the points of their edge, so solids are watertight.
    deviation : float
        No point of a triangle or of a divided edge is farther from the shape than this.

    See Also
    --------
    tessellate

    Examples
    --------
    >>> import structcad as sc
    >>> F = sc.Model().box(1, 2, 3).tessellate()
    >>> F, F.deviation
    (<Facets 8 nodes, 12 triangles>, 0.0)
    """

    def __init__(self, shape, tess):
        self.shape, self._t, self.nodes = shape, tess, tess.nodes
        self.deviation = float(max(tess.edge_deviation, tess.deviations.max()))

    def __repr__(self):
        return f"<Facets {len(self.nodes)} nodes, {len(self.triangles)} triangles>"

    @cached_property
    def faces(self):
        """Triangles, points and normals of every face.

        Returns
        -------
        list of (int, numpy.ndarray, numpy.ndarray, numpy.ndarray)
            Per use of a face: its index in the model; its triangles, shape (k, 3), as rows of its points, counterclockwise seen from outside;
            the numbers of its points in `nodes`, shape (p,); and the unit normals of the exact surface there, shape (p, 3), outwards. A face
            between two solids is used twice, from both sides. Sheets are seen from the side of the normal of the face.
        """
        T = self._t
        t, v, N, a, b = T.triangles, T.points, T.normals, T.triangle_start, T.point_start
        at = {f: i for i, f in enumerate(T.faces.tolist())}
        r = []
        for f, sign in _face_uses(self.shape):
            i = at[f]
            q, n = t[a[i]:a[i + 1]], N[b[i]:b[i + 1]]
            r.append((f, q, v[b[i]:b[i + 1]], n) if sign > 0 else (f, q[:, ::-1], v[b[i]:b[i + 1]], -n))
        return r

    @cached_property
    def triangles(self):
        """All triangles.

        Returns
        -------
        numpy.ndarray
            Rows of `nodes`, shape (k, 3), counterclockwise seen from outside, in the order of `faces`.
        """
        return np.concatenate([v[t] for _, t, v, _ in self.faces])

    @cached_property
    def edges(self):
        """Points along the edges.

        Returns
        -------
        dict
            ``{index of the edge: rows of nodes along it}``.
        """
        T = self._t
        return dict(zip(T.edges.tolist(), np.split(T.edge_nodes, T.edge_start[1:-1])))

    @cached_property
    def mesh(self):
        """The triangles as a mesh whose nodes follow the design parameters.

        Returns
        -------
        FEMesh
            Mesh with the same nodes, made when first asked for. Its triangles are oriented like the faces, not like the solids.

        See Also
        --------
        sensitivity
        """
        from .mesh import FEMesh
        s = self.shape
        return FEMesh(s, self._t.mesh(s.model._m, s._b), "tri")

    def sensitivity(self, name):
        r"""Derivatives of the nodes with respect to a parameter.

        Parameters
        ----------
        name : str
            Name of the parameter.

        Returns
        -------
        numpy.ndarray
            :math:`\partial X/\partial p`, shape (n, 3).

        Raises
        ------
        ValueError
            If `name` is unknown.

        See Also
        --------
        mesh : Also gives the Jacobian, gradients of functions of the nodes and the nodes for other values of the parameters.
        structcad.mesh.FEMesh.sensitivity

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=2.0)
        >>> F = m.sphere(m["r"]).tessellate(0.01)
        >>> print(round(float(abs(F.sensitivity("r") - F.nodes / 2).max()), 9))
        0.0
        """
        return self.mesh.sensitivity(name)


def tessellate(shape, deflection=None, angle=0.35):
    r"""Triangles for display and export, see :meth:`structcad.api.Shape.tessellate`.

    Parameters
    ----------
    shape : Shape
        Solids and sheets.
    deflection : float, optional
        Largest distance between the triangles and the shape, in the unit of the model; default 1/500 of the diagonal of the bounding box.
    angle : float, default 0.35
        Largest turn of the normal along the side of a triangle, radians; at most pi/3 is used.

    Returns
    -------
    Facets
        Triangles, points, normals and the guaranteed distance.

    Raises
    ------
    ValueError
        If the shape has no faces, or `deflection` or `angle` is not positive.
    RuntimeError
        If a face cannot reach the deflection, or would need more than 1e7 points; the message names the face or edge and the place.

    See Also
    --------
    structcad.mesh.mesh_shape : Triangles of good shape and chosen size, for analysis.

    Notes
    -----
    Every edge is divided once, for both faces. A face is triangulated in a chart that is stretched by its curvature, by a constrained Delaunay
    triangulation; there the triangles are nearly those of least deviation for their number. Planes, cylinders and cones get no inner points.

    Every triangle has a bound of its distance from the surface, and triangles beyond the deflection are divided:

    - cylinder and cone: exact, from the angle between the corners; sphere: exact, from the distance of the plane from the centre;
    - torus and spline surfaces: the height of the surface over the plane of the triangle is a parabola plus a rest. The largest value of the parabola
      is computed, the rest is bounded by the third derivatives, from intervals on the torus and from the Bezier points of the derivatives on splines.
      For a linear interpolant such bounds go back to [1]_;
    - offsets of spline surfaces, and curves other than lines and circles: measured at points in between, so there the distance is not proven.

    Normals are those of the surfaces at the points and are not averaged over faces, so sharp edges stay sharp and tangent faces look smooth.
    Where an offset folds the normal has no limit, and triangles too narrow to be seen (a tenth of the deflection) may stand on the surface.
    The tip of a cone has no normal: each triangle that ends there gets a point of its own with the mean of its other two normals.

    References
    ----------
    .. [1] D. Filip, R. Magedson and R. Markot, "Surface algorithms using bounds on derivatives", *Computer Aided Geometric Design* 3(4), 295-311,
       1986. doi:10.1016/0167-8396(86)90005-1

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.tess import tessellate
    >>> F = tessellate(sc.Model().cylinder(1, 2), 0.01)
    >>> F.deviation < 0.01, len(F.faces)
    (True, 4)
    """
    if not shape._b.n_solids and not shape._b.free_faces:
        raise ValueError("nothing to show or export: the shape has neither solids nor sheets")
    m = shape.model._m
    d = _core.tess_size(m, shape._b) / 500 if deflection is None else float(deflection)
    if not d > 0 or not float(angle) > 0:
        raise ValueError("deflection and angle must be positive")
    return Facets(shape, _core.tessellate(m, shape._b, d, float(angle)))
