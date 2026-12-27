"""Still pictures: the silhouette, the depth, transparency, legends and labels, measured in the pixels."""
import numpy as np
import pytest
import structcad as sc
from structcad.render import Scene

RED, BLUE = "#d02020", "#2040d0"


def reddish(p):
    q = p.pixels.astype(int)
    return (q[..., 0] > q[..., 2] + 40) & (q[..., 0] > 60)


def bluish(p):
    q = p.pixels.astype(int)
    return (q[..., 2] > q[..., 0] + 40) & (q[..., 2] > 60)


def test_silhouette_of_a_sphere():
    """The transparent picture is opaque where the sphere is: a circle around the projected centre with the projected radius."""
    p = Scene(view=(0, -90), background=None).add(sc.Model().sphere(1.0), edges=False).render(300, 300)
    c, e = p.project(np.array([[0, 0, 0], [1.0, 0, 0]]))
    r = np.hypot(*(e - c))
    assert p.pixels.shape == (300, 300, 4)
    assert abs((p.pixels[..., 3] > 127).sum() / (np.pi * r**2) - 1) < 0.01
    y, x = np.nonzero(p.pixels[..., 3] > 127)
    assert np.abs(np.array([x.mean(), y.mean()]) + 0.5 - c).max() < 1


def test_front_hides_back():
    """Seen from the front only the near box; seen from the other side only the far one; a transparent one lets the colour behind through."""
    m = sc.Model()
    near, far = m.box(1, 0.2, 1), m.box(0.9, 0.2, 0.9, origin=(0.05, 2, 0.05))
    front = Scene(view=(0, -90)).add(near, RED).add(far, BLUE).render(200)
    assert reddish(front).sum() > 1000 and bluish(front).sum() == 0
    assert bluish(Scene(view=(0, 90)).add(near, RED).add(far, BLUE).render(200)).sum() > 1000
    glass = Scene(view=(0, -90)).add(near, RED, opacity=0.2, edges=False).add(far, BLUE, edges=False).render(200)
    assert bluish(glass).sum() > 1000


def test_field_of_a_mesh(tmp_path):
    """A field that grows with z is darker above, and the legend stands beside the part."""
    pytest.importorskip("matplotlib"), pytest.importorskip("PIL")
    mesh = sc.Model().box(1, 1, 1).mesh(0.4)
    z = mesh.nodes[:, 2]
    p = Scene(view=(0, -90)).add(mesh, field=z, limits=(0, 1), legend="z", edges=False).render(400, 300)
    x, y = p.project(np.array([[0.5, 0, 0.1], [0.5, 0, 0.9]])).round().astype(int).T
    low, high = p.pixels[y[0], x[0]].astype(int).sum(), p.pixels[y[1], x[1]].astype(int).sum()
    assert low > high + 150
    right = p.project(np.array([[1.0, 0, 0]]))[0, 0]
    assert (p.pixels[:, int(right) + 5:].min(2) < 128).any()
    p.export(tmp_path / "a.png")
    assert (tmp_path / "a.png").stat().st_size > 1000


def test_assembly_and_label():
    pytest.importorskip("matplotlib")
    m = sc.Model()
    a = sc.Assembly("a").add(m.box(1, 1, 1), "left").add(m.box(1, 1, 1), "right", at=(2, 0, 0))
    p = Scene(view=(0, -90)).add(a, colors={"left": RED, "right": BLUE}).label((0.5, 0, 0.5), "here").render(300)
    r, b = np.nonzero(reddish(p))[1], np.nonzero(bluish(p))[1]
    assert len(r) and len(b) and r.max() < b.min()


def test_refused():
    m = sc.Model()
    box = m.box(1, 1, 1)
    mesh = box.mesh(1.0)
    with pytest.raises(ValueError, match="belong to a mesh"):
        Scene().add(box, field=[1.0])
    with pytest.raises(ValueError, match="must have the shape"):
        Scene().add(mesh, field=[1.0])
    with pytest.raises(ValueError, match="not finite"):
        Scene().add(mesh, field=np.full(len(mesh.nodes), np.nan))
    with pytest.raises(ValueError, match="scene is empty"):
        Scene().render(60)
    pytest.importorskip("PIL")
    with pytest.raises(ValueError, match="cannot be transparent"):
        Scene(background=None).add(box).render(60).export("x.jpg")


@pytest.mark.parametrize("perspective", [2.5, 6])
def test_ground_in_perspective_stays_below_a_thin_plate(perspective):
    """The corners of the ground behind the eye have no picture; taken along, they lifted the ground over what stood on it."""
    plate = sc.Model().box(300, 190, 1.2)
    seen = [reddish(Scene(view=(35, -125), ground=g, perspective=perspective).add(plate, RED).render(300, 220, quality=0.3)).sum() for g in (False, True)]
    assert seen[0] > 10000 and abs(seen[1] / seen[0] - 1) < 0.01
