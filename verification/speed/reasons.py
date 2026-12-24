"""Why structCAD is slower than OCCT in a case, found with where.py. page.py prints a reason only for the cases that are slower in the measurements;
when the kernel changes, run where.py again and correct the text. No numbers here: they belong to the measurements."""
FACETS = "triangulating the new faces, which structCAD does at once to orient the solid and to search intersections later; OCCT builds only the faces, and triangulates when asked"
PLATE = "intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces"
FIT = "circles that come from a Boolean are kept as the intersection of two surfaces, and the writer fits a spline to each of them in Python; OCCT stores and writes circles, so its files are also smaller"
CURVES = "the writer fits a spline to every intersection curve, in Python; OCCT stored such splines when it made the Boolean"
SEARCH = "preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result"
FINISHED = "more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges"
SIGN = "the volume inside the coarse facets is too uncertain to orient the solid, so the exact volume is integrated for that; evaluating the spline surfaces takes most of it"
REASONS = {
    "box": "the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers",
    "cylinder": FACETS, "cone": FACETS, "sphere": FACETS, "torus": FACETS,
    "block - cylinder": PLATE, "plate, holes one by one": PLATE + ". In both kernels every cut goes through all faces again", "plate, holes together": PLATE,
    "equal cylinders, crossing": "following the two intersection curves point by point through the places where the cylinders are tangent",
    "cylinder + cylinder, stacked": "comparing the coincident circles by closest points along both of them, as for general curves",
    "cylinder + sphere as its cap": "comparing the coincident circles by closest points along both of them, as for general curves",
    "wing - 3 holes": "signed distances of facet corners from the spline surface, each one a search for the closest point, before the intersection is followed",
    "crossing cylinders, joint rounded": "solving for the path of the rolling ball at the stations of a spline that is accurate to 1e-9 of the size, and projecting its outline; the fillet of OCCT is approximated more coarsely, see the errors",
    "cylinder, wall drafted": "the check that the drafted walls do not run into each other, which sums the solid angle of all facets at sample points on both sides of the walls",
    "wing, loft of n sections": SIGN, "tube along a spline": "the exact volume, integrated to orient the solid, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors",
    "spring, 5 turns": "the exact volume, integrated to orient the solid, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors",
    "frustum, ruled loft": FACETS, "pipe with a bend": FACETS, "star with n corners, revolved": FACETS + ". For many small faces the exact volume is integrated as well",
    "spline through n points": "the equations are solved with a full matrix, whose inverse is stored for the derivatives; OCCT uses that the matrix has a narrow band",
    "mass properties, torus with a skew hole": FINISHED, "mass properties, wing": FINISHED, "mass properties, wing with 3 holes": FINISHED, "mass properties, block rounded": FINISHED,
    "mass properties, joint rounded": FINISHED,
    "skew cylinders, distance": SEARCH, "torus and sphere, distance": SEARCH, "plate with 100 holes and sphere, distance": SEARCH, "points to a torus, distances": SEARCH + ". For many points this is done once, and structCAD is faster",
    "wing and sphere, distance": "dividing pairs of triangles until the lower bound proves that no nearer points exist; OCCT gives no bound",
    "points in a plate with 100 holes": "the solid angle of all facets is summed for every point; OCCT follows one line through a tree of boxes",
    "torus cut by a plane": "the intersection curves are searched and followed in general; OCCT has a formula for the circles", "plate cut by a plane": PLATE,
    "STEP, write": FIT, "IGES, write": FIT, "STEP, write, wing with 3 holes": CURVES, "IGES, write, wing with 3 holes": CURVES,
    "STEP, read": "the reader, which is written in Python; the kernel takes the smaller part", "IGES, read": "the reader, which is written in Python; the kernel takes the smaller part",
    "STEP, read, wing with 3 holes": SIGN + ". The reader in Python takes the smaller part",
    "IGES, read, wing with 3 holes": SIGN + ". The reader in Python takes the smaller part",
    "triangles, torus": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept", "triangles, plate": "the finite element mesher, which aims at well-shaped triangles instead of few",
    "triangles, wing with 3 holes": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept",
    "triangles, block rounded": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept",
}
