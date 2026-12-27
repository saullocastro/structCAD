"""Pictures of the gallery page, taken from the outputs that are stored in the showcase notebooks: python doc/gallery.py

Each notebook draws its pictures with structcad.render. After a change run the notebook again (notebooks/run_all.py), then this script. Needs Pillow.
"""
import base64
import io
import json
import os

from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
# notebook: number of the picture in it, and the part of it that is shown (left, top, right, bottom)
PICTURES = {"show_wing_box": (0, (0, 0.06, 1, 0.94)), "show_fan_blade": (0, (0, 0, 1, 1)), "show_bracket": (0, (0, 0, 1, 1)), "show_tank": (0, (0, 0, 1, 1)),
            "show_gearbox": (0, (0, 0, 1, 1)), "show_lattice": (0, (0, 0, 1, 1)), "show_import": (0, (0, 0, 1, 1)),
            "show_sheet_metal": (0, (0, 0, 1, 1)), "show_bolted_joint": (0, (0, 0, 1, 1)), "show_impeller": (0, (0, 0, 1, 1)), "show_design_loop": (2, (0, 0, 1, 1)),
            "show_welded_bracket": (0, (0, 0, 1, 1)), "show_gearbox_shaft": (1, (0, 0, 1, 1)), "show_cam": (0, (0, 0, 1, 1))}


def pictures(name):
    """Pictures stored in a notebook, in their order."""
    with open(os.path.join(HERE, "..", "notebooks", name + ".ipynb"), encoding="utf-8") as f:
        cells = json.load(f)["cells"]
    data = [o.get("data", {}) for c in cells for o in c.get("outputs", [])]
    return [Image.open(io.BytesIO(base64.b64decode(d[k]))).convert("RGB") for d in data for k in ("image/png", "image/jpeg") if k in d]


def main(width=1200):
    folder = os.path.join(HERE, "source", "gallery")
    os.makedirs(folder, exist_ok=True)
    for name, (i, (a, b, c, d)) in PICTURES.items():
        p = pictures(name)[i]
        w, h = p.size
        p = p.crop((round(a*w), round(b*h), round(c*w), round(d*h)))
        p = p.resize((width, round(width*p.height/p.width)), Image.LANCZOS)
        path = os.path.join(folder, name + ".webp")
        p.save(path, quality=82, method=6)
        print("%-16s %4d x %4d  %3d kB" % (name, *p.size, os.path.getsize(path)/1e3))


if __name__ == "__main__":
    main()
