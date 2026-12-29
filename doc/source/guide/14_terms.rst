Terms
=====

The words of this documentation, each for one thing.

.. glossary::
    :sorted:

    blend
        A fillet or a chamfer (:doc:`../blends`).

    chart
        The plane domain :math:`(u, v)` of a surface (:doc:`03_geometry`).

    degenerate topology
        A shape whose faces fit together only for the current values of the parameters. The derivatives with respect to them do not exist (:ref:`degenerate-topology`).

    edge
        A piece of a curve between two vertices of a shape. A side of an element is called an *element edge*.

    expression
        A number that knows how it depends on the parameters (:class:`.Expr`, :doc:`02_parameters`).

    face
        A piece of a surface inside closed loops of edges.

    morph
        Moving the nodes of a mesh to other parameter values, with the same elements (:meth:`.FEMesh.morph`).

    parameter
        A named number of a :class:`.Model` with respect to which derivatives are given. A place on a curve is called its *curve parameter*, :math:`t`.

    place
        Coordinates in a message or a result, in the unit of the model.

    rebuild
        Repeating the recipe with other parameter values; faces can appear or vanish (:meth:`.Shape.rebuild`).

    recipe
        The operations and arguments from which a shape was made.

    refused
        The call stops with an error, a ``ValueError`` in most cases, and no shape is returned.

    rule
        A function that is given a face or an edge and returns True for those meant, for example ``lambda f: f.type == 'cylinder'``. It is evaluated again at every rebuild.

    seam
        An edge that divides one surface and means nothing for the part.

    sheet
        Faces without a volume, joined at common edges.

    size
        For a mesh, the largest wanted length of element edges; single ones are longer (:func:`structcad.mesh.mesh_shape`). For tolerances, the diagonal of the box around the shape.

    solid
        A volume bounded by faces.

    tag
        A name on faces or edges that later operations keep; in a mesh it is a set of nodes (:meth:`.Shape.tag`).

    tolerance
        :math:`10^{-7}` of the size: what is closer counts as touching. On a drawing, the deviation that is allowed.

    topology
        Which faces, edges and vertices there are, and how they are joined.

    wire
        Edges in a row, open or closed.
