"""Why structCAD is slower than OCCT in a case, found with where.py. page.py prints a reason only for the cases that are slower in the measurements;
when the kernel changes, run where.py again and correct the text. No numbers here: they belong to the measurements."""
CHECKS = "the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers"
FACETS = "triangulating the new faces, which structCAD does at once to check them and to search intersections later; OCCT builds only the faces, and triangulates when asked"
PLATE = "intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces"
WRITER = "converting the numbers to text, and points inside the outlines; the edges are lines and circles in both kernels"
CURVES = "fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean"
SEARCH = "bounds of the deviation of the facets and trees of boxes, where the whole surfaces do not decide the distance; the bounds prove the result"
FINISHED = "more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges"
SWEPT = "interpolating the sections with expressions, which carry the derivatives, by spline surfaces that are halved until the error is below 1e-11 of the length of the path; OCCT approximates the tube more coarsely, see the errors"
MEASURED = "the integral itself, refined until it changes by less than the tolerance, and the triangles of all faces, to check the volume in a second way"
SIGN = "the volume inside the coarse facets is too uncertain to orient the solid, so the exact volume is integrated for that; evaluating the spline surfaces takes most of it"
PATCH = "the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds"
REASONS = {
    "pocket larger floor": PATCH, "corner three radii": PATCH, "corner six two radii": PATCH,
    "box": "the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers",
    "cylinder": CHECKS, "cone": CHECKS, "sphere": CHECKS, "torus": CHECKS,
    "block - cylinder": PLATE, "plate, holes one by one": PLATE + ". In both kernels every cut goes through all faces again", "plate, holes together": PLATE,
    "equal cylinders, crossing": "following the two intersection curves point by point through the places where the cylinders are tangent",
    "cylinder + cylinder, stacked": "triangulating the faces, with which contacts between them are searched and the parts inside the other body are found; the common circles themselves are recognised at once",
    "cylinder + sphere as its cap": "triangulating the faces, with which contacts between them are searched and the parts inside the other body are found; the common circles themselves are recognised at once",
    "wing - 3 holes": "signed distances of facet corners from the spline surface, each one a search for the closest point, before the intersection is followed",
    "crossing cylinders, joint rounded": "solving for the path of the rolling ball at the stations of a spline that is accurate to 1e-9 of the size, and projecting its outline; the fillet of OCCT is approximated more coarsely, see the errors",
    "cylinder, wall drafted": "general walls, made as sheets and cut with their neighbours for any draft, and the triangles for the check that they do not run into each other, which OCCT does not make (a convex solid needs no counting of turns)",
    "rib sloped end": "the mitres at the corners of the foot: the curve where two blends meet is solved for point by point on both surfaces, to rounding; the blend surfaces themselves take little",
    "boss inclined": "the blend along the curved foot, which is computed on spline surfaces, and the check that the outlines of the new faces are sound, which evaluates these surfaces again and takes about a third of the time",
    "casting boss": "the draft, not the fillets: the check that the drafted walls do not run into each other counts the turns of all facets around sample points on both sides of the walls, which OCCT does not do",
    "boss half in wall": "the general method: it evaluates the spline surfaces of the blends and searches closest points on them, for the chains of rolling balls, the corners where the foot meets the wall, and the checks of the new faces",
    "step convex concave": "the Booleans with one tool for each edge: crossings of all edges with all faces near them and the curves between the faces are searched in general, and the volume is checked with the triangles of the new faces",
    "wing, loft of n sections": SIGN, "tube along a spline": SWEPT,
    "spring, 5 turns": SWEPT,
    "cylinder, open at the top": "checking that the moved walls do not run into each other, with triangles of all faces", "frustum, ruled loft": FACETS, "pipe with a bend": FACETS, "star with n corners, revolved": FACETS + ". For many small faces the exact volume is integrated as well",
    "spline through n points": "the equations are solved with expressions, which carry the derivatives",
    "mass properties, torus with a skew hole": FINISHED, "mass properties, wing": FINISHED, "mass properties, wing with 3 holes": FINISHED,
    "mass properties, joint rounded": MEASURED, "mass properties, block rounded": MEASURED,
    "skew cylinders, distance": SEARCH, "torus and sphere, distance": SEARCH, "plate with 100 holes and sphere, distance": SEARCH, "points to a torus, distances": SEARCH + ". For many points this is done once, and structCAD is faster",
    "wing and sphere, distance": "triangulating the wing and bounding how far its triangles lie from the surface, to prove that no nearer points exist; OCCT gives no bound",
    "points in a plate with 100 holes": "the solid angle of all facets is summed for every point; OCCT follows one line through a tree of boxes",
    "torus cut by a plane": "triangulating the torus, with which the intersection curves are searched, and following them; OCCT has a formula for the circles", "plate cut by a plane": PLATE,
    "STEP, write": WRITER, "IGES, write": WRITER, "STEP, write, wing with 3 holes": CURVES, "IGES, write, wing with 3 holes": CURVES,
    "STEP, read": "the general checks of the kernel: edges against faces, regular charts, triangles of all faces", "IGES, read": "finding which edges of the trimmed surfaces are the same, and the general checks of the kernel",
    "STEP, read, wing with 3 holes": "triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces",
    "IGES, read, wing with 3 holes": "triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces",
    "triangles, torus": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept", "triangles, plate": "the finite element mesher, which aims at well-shaped triangles instead of few",
    "triangles, wing with 3 holes": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept",
    "triangles, block rounded": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept",
}
