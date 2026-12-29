"""Why structCAD is slower than OCCT in a case, found with where.py. page.py prints a reason only for the cases that are slower in the measurements;
when the kernel changes, run where.py again and correct the text. No numbers here: they belong to the measurements."""
CROSSING = "the search for faces that run through each other, which takes most of the time and which BRepCheck_Analyzer of OCCT does not make; the faces are triangulated for it"
FACETS = "triangulating the new faces, which structCAD does at once to check them and to search intersections later; OCCT builds only the faces, and triangulates when asked"
PLATE = "every circle is found by a formula and then tested against the outlines of both faces between its vertices; the rest is making vertices, edges and faces with expressions, which carry the derivatives"
WRITER = "converting the numbers to text, and points inside the outlines; the edges are lines and circles in both kernels"
CURVES = "fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean"
SEARCH = "bounds of the deviation of the facets and trees of boxes, where the whole surfaces do not decide the distance; the bounds prove the result"
FINISHED = "more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges"
SWEPT = "interpolating the sections with expressions, which carry the derivatives, by spline surfaces whose pieces are halved (first with plain numbers) until the error is below 1e-11 of the size; OCCT approximates the tube more coarsely, see the errors"
MEASURED = "the integral itself, refined until it changes by less than the tolerance, and the triangles of all faces, to check the volume in a second way"
LOFTED = "interpolating the sections with expressions, which carry the derivatives; a quarter to a third is the proof, from the control points, that the loft does not cross itself, which OCCT does not look for"
PATCH = "the corner patches: four tenths of the time make their control points as expressions, which carry the derivatives, a fifth checks that they are smooth and free of folds, and a seventh that no other face is in their way; OCCT makes neither derivatives nor these checks"
REASONS = {
    "pocket larger floor": PATCH, "corner three radii": PATCH, "corner six two radii": PATCH,
    "plate with n holes, checked": CROSSING, "panel with n stiffeners, checked": CROSSING,
    "block - cylinder": PLATE, "plate, holes one by one": PLATE + ". A cut of structCAD leaves the faces away from the tool aside, OCCT goes through all of them again", "plate, holes together": PLATE,
    "equal cylinders, crossing": "following the two intersection curves point by point through the places where the cylinders are tangent",
    "cylinder + cylinder, stacked": "triangulating the faces, with which contacts between them are searched and the parts inside the other body are found; the common circles themselves are recognised at once",
    "cylinder + sphere as its cap": "triangulating the faces, with which contacts between them are searched and the parts inside the other body are found; the common circles themselves are recognised at once",
    "wing - 3 holes": "signed distances of facet corners from the spline surface, each one a search for the closest point, before the intersection is followed",
    "crossing cylinders, joint rounded": "solving for the path of the rolling ball at the stations of a spline that is accurate to 1e-9 of the size, and projecting its outline; the fillet of OCCT is approximated more coarsely, see the errors",
    "cylinder, wall drafted": "the general way for any wall: vertices and edges are solved again on the new surfaces, outlines are tested for crossings, and pairs of faces are proved to stay apart, which OCCT does not do; no single step stands out",
    "rib sloped end": "the mitres at the corners of the foot: the curve where two blends meet is solved for point by point on both surfaces, to rounding",
    "boss inclined": "the blend along the curved foot, which is computed on spline surfaces, and the check that the outlines of the new faces are sound, which evaluates these surfaces again and takes about a third of the time",
    "casting boss": "the draft: outlines are tested for crossings and pairs of faces are proved to stay apart; only where that does not decide are the turns of all facets counted around sample points, which takes longer",
    "boss half in wall": "the general method: it evaluates the spline surfaces of the blends and searches closest points on them, for the chains of rolling balls, the corners where the foot meets the wall, and the checks of the new faces",
    "wing, loft of n sections": LOFTED, "tube along a spline": SWEPT,
    "spring, 5 turns": SWEPT,
    "cylinder, open at the top": "checking that the moved walls do not run into each other, with triangles of all faces", "frustum, ruled loft": "finding the places of the edges in the charts of the new spline faces, by projection", "pipe with a bend": FACETS, "star with n corners, revolved": FACETS + ". For many small faces the exact volume is integrated as well",
    "spline through n points": "the equations are solved with expressions, which carry the derivatives",
    "mass properties, torus with a skew hole": FINISHED, "mass properties, wing": FINISHED, "mass properties, wing with 3 holes": FINISHED,
    "mass properties, joint rounded": MEASURED, "mass properties, block rounded": MEASURED,
    "skew cylinders, distance": SEARCH, "torus and sphere, distance": SEARCH, "plate with 100 holes and sphere, distance": SEARCH, "points to a torus, distances": SEARCH + ". For many points this is done once, and structCAD is faster",
    "wing and sphere, distance": "triangulating the wing and bounding how far its triangles lie from the surface, to prove that no nearer points exist; OCCT gives no bound",
    "points in a plate with 100 holes": "the solid angle of all facets is summed for every point; OCCT follows one line through a tree of boxes",
    "torus cut by a plane": "circles across a common axis have formulas; a plane in another position needs the triangles of the torus, with which its curves are searched, and following them", "plate cut by a plane": PLATE,
    "STEP, write": WRITER, "IGES, write": WRITER, "STEP, write, wing with 3 holes": CURVES, "IGES, write, wing with 3 holes": CURVES,
    "STEP, read": "the general checks of the kernel: edges against faces, regular charts, triangles of all faces", "IGES, read": "finding which edges of the trimmed surfaces are the same, and the general checks of the kernel",
    "STEP, read, wing with 3 holes": "triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces",
    "IGES, read, wing with 3 holes": "triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces",
    "triangles, torus": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept", "triangles, plate": "the finite element mesher, which aims at well-shaped triangles instead of few",
    "triangles, wing with 3 holes": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept",
    "triangles, block rounded": "the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept",
}
