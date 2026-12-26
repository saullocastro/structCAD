"""A union that hangs together by a line or a point says so, and nothing else does."""
import os
import sys
import warnings
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc


@pytest.mark.parametrize("make, words", [
    (lambda m, b: b + m.box(1, 1, 1, origin=(1, 1, 0)), r"along a line at \(1, 1, 0.5\)"),
    (lambda m, b: b + m.box(1, 1, 1, origin=(1, 1, 1)), r"in a point at \(1, 1, 1\)"),
    (lambda m, b: b + m.cylinder(.5, 1, origin=(1.5, .5, 0)), "along a line"),
    (lambda m, b: b + m.sphere(.5, (.5, .5, 1.5)), "in a point"),
    (lambda m, b: m.box(3, 1, 1).fuse(m.box(1, 1, 1, origin=(0, 0, 1)), m.box(1, 1, 1, origin=(1, 1, 1)), m.box(1, 2, 1, origin=(2, 0, 1))), "along a line"),
])
def test_line_and_point_contacts_are_told(make, words):
    m = sc.Model()
    with pytest.warns(UserWarning, match=words):
        make(m, m.box(1, 1, 1))


def test_no_word_where_it_is_meant_or_sound():
    m = sc.Model()
    b = m.box(1, 1, 1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        s = b | m.box(1, 1, 1, origin=(1, 1, 0))
        b + m.box(1, 1, 1, origin=(3, 0, 0))
        b + m.box(1, 1, 1, origin=(1, 0, 0))
        b + m.box(2, 2, 1, origin=(0, 0, 1))
        b - m.box(.5, .5, 1)
        (b | m.box(1, 1, 1, origin=(1, 0, 0))) .fuse(m.box(2, 1, 1, origin=(0, 0, -1)), into=0)
        b + m.cone(.5, 0, 1, origin=(.5, .5, 1))
        m.box(2, 2, 1).hole(.3, (1, 1, 1)) + m.cylinder(.6, 1, origin=(1, 1, 1))
        m.rect(1, 1) + m.rect(1, 1, origin=(1, 1, 0))
        sc.Assembly("a").add(b, "b").add(m.box(1, 1, 1, origin=(1, 1, 0)), "c").interference()
        assert len(s.solids) == 2


def test_an_old_contact_is_not_told_again():
    m = sc.Model()
    with pytest.warns(UserWarning):
        s = m.box(1, 1, 1) + m.box(1, 1, 1, origin=(1, 1, 0))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        s + m.box(1, 1, 1, origin=(5, 0, 0))
