"""Writes the shapes of shapes.py as STEP files for occt.py. write.py"""
import re
from tess_shapes import SHAPES, here
for k, f in SHAPES.items():
    f().export(f"{here}/out/{re.sub('[^a-z0-9]+', '_', k)}.step")
