"""Limits of dimensions: fits, tolerance grades and general tolerances, for sizes in millimetres."""
import re

__all__ = ["grade", "fit", "general"]
_TO = (3, 6, 10, 18, 30, 50, 80, 120, 180, 250, 315, 400, 500)
_IT = {5: (4, 5, 6, 8, 9, 11, 13, 15, 18, 20, 23, 25, 27), 6: (6, 8, 9, 11, 13, 16, 19, 22, 25, 29, 32, 36, 40), 7: (10, 12, 15, 18, 21, 25, 30, 35, 40, 46, 52, 57, 63),
       8: (14, 18, 22, 27, 33, 39, 46, 54, 63, 72, 81, 89, 97), 9: (25, 30, 36, 43, 52, 62, 74, 87, 100, 115, 130, 140, 155), 10: (40, 48, 58, 70, 84, 100, 120, 140, 160, 185, 210, 230, 250),
       11: (60, 75, 90, 110, 130, 160, 190, 220, 250, 290, 320, 360, 400), 12: (100, 120, 150, 180, 210, 250, 300, 350, 400, 460, 520, 570, 630), 13: (140, 180, 220, 270, 330, 390, 460, 540, 630, 720, 810, 890, 970)}
# distance of the zone from the nominal size: 2.5 D^0.34 for g and 5.5 D^0.41 for f, rounded
_GAP = dict(h=(0,) * 13, g=(2, 4, 5, 6, 7, 9, 10, 12, 14, 15, 17, 18, 20), f=(6, 10, 13, 16, 20, 25, 30, 36, 43, 50, 56, 62, 68))
_LENGTH = (0.5, 3, 6, 30, 120, 400, 1000, 2000, 4000)
_LINEAR = dict(f=(.05, .05, .1, .15, .2, .3, .5, None), m=(.1, .1, .2, .3, .5, .8, 1.2, 2), c=(.2, .3, .5, .8, 1.2, 2, 3, 4), v=(None, .5, 1, 1.5, 2.5, 4, 6, 8))
_BROKEN = dict(f=(.2, .5, 1), m=(.2, .5, 1), c=(.4, 1, 2), v=(.4, 1, 2))
_ANGLE = dict(f=(60, 30, 20, 10, 5), m=(60, 30, 20, 10, 5), c=(90, 60, 30, 15, 10), v=(180, 120, 60, 30, 20))      # minutes of arc


def grade(size, number):
    """Width of a standard tolerance grade [1]_.

    Parameters
    ----------
    size : float
        Nominal size in mm, up to 500.
    number : int
        Grade, 5 to 13.

    Returns
    -------
    float
        Width of the tolerance zone in mm.

    Raises
    ------
    ValueError
        If the size or the grade is outside the table.

    References
    ----------
    .. [1] ISO 286-1:2010, Geometrical product specifications (GPS) - ISO code system for tolerances on linear sizes - Part 1.

    Examples
    --------
    >>> from structcad.tolerance import grade
    >>> grade(40, 7)
    0.025
    """
    if number not in _IT:
        raise ValueError(f"tolerance grade {number}: the table has the grades 5 to 13")
    if not 0 < size <= 500:
        raise ValueError(f"the table of tolerance grades is for sizes up to 500 mm, not {size:.6g}")
    return _IT[number][next(i for i, x in enumerate(_TO) if size <= x)] / 1000


def fit(size, code):
    """Limit deviations of a hole or shaft.

    Parameters
    ----------
    size : float
        Nominal size in mm, up to 500.
    code : str
        Letter and grade: ``"H7"``, capital letters for holes. The letters are H, G, F, JS and h, g, f, js.

    Returns
    -------
    tuple of float
        Upper and lower deviation in mm.

    Raises
    ------
    ValueError
        If the code or size is not in the tables.

    See Also
    --------
    grade

    Notes
    -----
    The letter says where the zone begins, the grade how wide it is, see :func:`grade`. H and h begin at the nominal size, holes extend to larger and shafts to smaller sizes. G, g, F and f
    leave the gaps 2.5 D^0.34 and 5.5 D^0.41 micrometres to it, rounded, with the geometric mean D of the limits of the range of sizes. JS and js lie on both sides.

    Examples
    --------
    >>> from structcad.tolerance import fit
    >>> fit(40, "H7"), fit(40, "g6")
    ((0.025, 0.0), (-0.009, -0.025))
    """
    q = re.fullmatch(r"(H|G|F|JS|h|g|f|js)(\d+)", code)
    if not q:
        raise ValueError(f"fit {code!r}: the tables have the letters H, G, F, JS, h, g, f and js with a grade from 5 to 13")
    w = grade(size, int(q[2]))
    if q[1].lower() == "js":
        return w / 2, -w / 2
    a = _GAP[q[1].lower()][next(i for i, x in enumerate(_TO) if size <= x)] / 1000
    return (round(a + w, 6), a) if q[1].isupper() else (-a, round(-a - w, 6))


def general(size, tolerance, kind="length"):
    """General tolerance of a dimension without an own one [1]_.

    Parameters
    ----------
    size : float
        Nominal size in mm. For an angle the length of its shorter side.
    tolerance : {"f", "m", "c", "v"}
        Class: fine, medium, coarse, very coarse.
    kind : {"length", "edge", "angle"}
        "edge" is for external radii and chamfers.

    Returns
    -------
    float or None
        Permissible deviation to either side in mm, or in degrees for an angle. None where the table has no value and the drawing must give one.

    Raises
    ------
    ValueError
        If the class or kind is unknown.

    References
    ----------
    .. [1] ISO 2768-1:1989, General tolerances - Part 1: Tolerances for linear and angular dimensions without individual tolerance indications.

    Examples
    --------
    >>> from structcad.tolerance import general
    >>> general(80, "m"), general(2, "m", "edge"), general(20, "m", "angle")
    (0.3, 0.2, 0.5)
    """
    if tolerance not in _LINEAR:
        raise ValueError(f"general tolerance class {tolerance!r}: use 'f', 'm', 'c' or 'v'")
    if kind == "angle":
        return _ANGLE[tolerance][sum(size > x for x in (10, 50, 120, 400))] / 60
    if kind not in ("length", "edge"):
        raise ValueError(f"kind={kind!r}: use 'length', 'edge' or 'angle'")
    if size < 0.5 or kind == "length" and size > 4000:
        return None
    return _BROKEN[tolerance][(size > 3) + (size > 6)] if kind == "edge" else _LINEAR[tolerance][next(i for i, x in enumerate(_LENGTH[1:]) if size <= x)]
