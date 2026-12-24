"""Why structCAD is slower than OCCT in a case, found with where.py. page.py prints a reason only for the cases that are slower in the measurements;
when the kernel changes, run where.py again and correct the text. No numbers here: they belong to the measurements."""
CHECKS = "checking that the outline does not cross itself, and laying it out in the charts of the new faces; OCCT makes primitives without these checks"
FACETS = "triangulating the new faces, which structCAD does at once to check them and to search intersections later; OCCT builds only the faces, and triangulates when asked"
PLATE = "intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces"
WRITER = "writing the text of the entities, in Python; the edges are lines and circles in both kernels"
CURVES = "fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean"
SEARCH = "preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result"
FINISHED = "more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges"
SWEPT = "triangulating the new faces to check that they do not cross, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors"
MEASURED = "triangulating the faces, to check the volume in a second way; the integral itself is the smaller part"
SIGN = "the volume inside the coarse facets is too uncertain to orient the solid, so the exact volume is integrated for that; evaluating the spline surfaces takes most of it"
REASONS = {
    "box": "the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers",
    "cylinder": CHECKS, "cone": CHECKS, "sphere": CHECKS, "torus": CHECKS,
    "block - cylinder": PLATE, "plate, holes one by one": PLATE + ". In both kernels every cut goes through all faces again", "plate, holes together": PLATE,
    "equal cylinders, crossing": "following the two intersection curves point by point through the places where the cylinders are tangent",
    "cylinder + cylinder, stacked": "comparing the coincident circles by closest points along both of them, as for general curves",
    "cylinder + sphere as its cap": "comparing the coincident circles by closest points along both of them, as for general curves",
    "wing - 3 holes": "signed distances of facet corners from the spline surface, each one a search for the closest point, before the intersection is followed",
    "crossing cylinders, joint rounded": "solving for the path of the rolling ball at the stations of a spline that is accurate to 1e-9 of the size, and projecting its outline; the fillet of OCCT is approximated more coarsely, see the errors",
    "cylinder, wall drafted": "the check that the drafted walls do not run into each other, which counts the turns of all facets around sample points on both sides of the walls",
    "wing, loft of n sections": SIGN, "tube along a spline": SWEPT,
    "spring, 5 turns": SWEPT,
    "cylinder, open at the top": "checking that the moved walls do not run into each other, with triangles of all faces", "frustum, ruled loft": FACETS, "pipe with a bend": FACETS, "star with n corners, revolved": FACETS + ". For many small faces the exact volume is integrated as well",
    "spline through n points": "the equations are solved with expressions, which carry the derivatives",
    "mass properties, torus with a skew hole": FINISHED, "mass properties, wing": FINISHED, "mass properties, wing with 3 holes": FINISHED,
    "mass properties, joint rounded": MEASURED, "mass properties, block rounded": MEASURED,
    "skew cylinders, distance": SEARCH, "torus and sphere, distance": SEARCH, "plate with 100 holes and sphere, distance": SEARCH, "points to a torus, distances": SEARCH + ". For many points this is done once, and structCAD is faster",
    "wing and sphere, distance": "dividing pairs of triangles until the lower bound proves that no nearer points exist; OCCT gives no bound",
    "points in a plate with 100 holes": "the solid angle of all facets is summed for every point; OCCT follows one line through a tree of boxes",
    "torus cut by a plane": "triangulating the torus, with which the intersection curves are searched; OCCT has a formula for the circles", "plate cut by a plane": PLATE,
    "STEP, write": WRITER, "IGES, write": WRITER, "STEP, write, wing with 3 holes": CURVES, "IGES, write, wing with 3 holes": CURVES,
    "STEP, read": "building the entities in Python, and the general checks of the kernel: edges against faces, regular charts", "IGES, read": "reading the text and building the entities in Python, and the general checks of the kernel",
    "STEP, read, wing with 3 holes": "projecting the edges on the spline surfaces, to measure how far they lie beside their faces",
    "IGES, read, wing with 3 holes": "projecting the edges on the spline surfaces, to measure how far they lie beside their faces",
    "triangles, torus": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept", "triangles, plate": "the finite element mesher, which aims at well-shaped triangles instead of few",
    "triangles, wing with 3 holes": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept",
    "triangles, block rounded": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept",
}
