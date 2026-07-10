"""Compileless stand-in for openMotor's ``mathlib._find_perimeter_cy``.

openMotor ships ``mathlib/_find_perimeter_cy.pyx``, a Cython extension that
``motorlib.grains.bates`` imports at module scope -- so ``import motorlib``
fails outright unless it has been built.  Building it needs Cython plus an MSVC
toolchain, neither of which this project has (or wants: the clone is a
black-box reference, MASTER_PLAN D8).  clone.ps1 copies this file into
``openMotor/mathlib/`` where it shadows the missing extension.

This is a transliteration of the .pyx, NOT a call into scikit-image.  The two
look alike -- both are marching squares -- but ``_get_perimeter`` differs from
``skimage.measure._find_contours._get_contour_segments`` in two ways that
change the answer by a factor of four:

  * it skips every square whose center lies more than ``shape/2 - 3`` pixels
    from the map center, so the grain's outer-diameter mask boundary does not
    get counted as burning core perimeter (only when not returning contours);
  * it walks ``range(3, shape - 4)``, ignoring a few border pixels.

Delegating to scikit-image and masking by hand reproduces neither, so the loop
below is copied structurally: same bit order in ``square_case``, same strict
``>`` comparison, same case table, same ``sqrt(x*x + y*y)`` (the .pyx's own
``hypot``, not ``math.hypot``, which is correctly rounded and would differ in
the last bit).

Only the squares that actually carry a contour are visited in Python, and they
are visited in the .pyx's row-major order, so the accumulated ``perimeter`` is
the same float64 down to the last bit -- summation order included.
"""

from math import sqrt

import numpy as np


def _hypot(x, y):
    return sqrt((x * x) + (y * y))


def _get_fraction(from_value, to_value, level):
    if to_value == from_value:
        return 0.0
    return (level - from_value) / (to_value - from_value)


def _get_perimeter(array, level, vertex_connect_high, returning_contours):
    """(perimeter, segments), matching the .pyx signature and return shape.

    `array` may be a masked array: the Cython memoryview reads its raw data
    buffer, so we take ``np.asarray`` rather than filling the mask.  The radius
    cull is what keeps the masked exterior (left at 0.0 by skfmm) out of the
    total, exactly as in the extension.
    """
    data = np.ascontiguousarray(np.asarray(array), dtype=np.float64)
    level = float(level)
    rows, cols = data.shape

    # The .pyx never touches the outermost few pixels.
    r_lo, r_hi = 3, rows - 4
    c_lo, c_hi = 3, cols - 4
    if r_hi <= r_lo or c_hi <= c_lo:
        return 0.0, []

    upper_left = data[r_lo:r_hi, c_lo:c_hi]
    upper_right = data[r_lo:r_hi, c_lo + 1:c_hi + 1]
    lower_left = data[r_lo + 1:r_hi + 1, c_lo:c_hi]
    lower_right = data[r_lo + 1:r_hi + 1, c_lo + 1:c_hi + 1]

    square_case = ((upper_left > level).astype(np.uint8)
                   + (upper_right > level) * 2
                   + (lower_left > level) * 4
                   + (lower_right > level) * 8)

    interesting = (square_case != 0) & (square_case != 15)

    if not returning_contours:
        # Cython's cdivision makes `array.shape[0] / 2` an integer division.
        center_row, center_col = rows // 2, cols // 2
        r0 = np.arange(r_lo, r_hi)[:, None]
        c0 = np.arange(c_lo, c_hi)[None, :]
        radius = np.sqrt((r0 + 0.5 - center_row) ** 2 + (c0 + 0.5 - center_col) ** 2)
        interesting &= ~((center_row - 3) < radius)

    perimeter = 0.0
    segments = []
    # np.nonzero yields row-major order, which is the .pyx's iteration order.
    for i, j in zip(*np.nonzero(interesting)):
        case = int(square_case[i, j])
        r0, c0 = r_lo + int(i), c_lo + int(j)
        r1, c1 = r0 + 1, c0 + 1
        upper_l = data[r0, c0]
        upper_r = data[r0, c1]
        lower_l = data[r1, c0]
        lower_r = data[r1, c1]

        top = _get_fraction(upper_l, upper_r, level)
        bottom = _get_fraction(lower_l, lower_r, level)
        left = _get_fraction(lower_l, upper_l, level)
        right = _get_fraction(lower_r, upper_r, level)

        if returning_contours:
            top_tuple = (r0, c0 + _get_fraction(upper_l, upper_r, level))
            bottom_tuple = (r1, c0 + _get_fraction(lower_l, lower_r, level))
            left_tuple = (r0 + _get_fraction(upper_l, lower_l, level), c0)
            right_tuple = (r0 + _get_fraction(upper_r, lower_r, level), c1)

        add_var = 0.0
        if case == 1:
            if returning_contours:
                segments.append((top_tuple, left_tuple))
            add_var = _hypot(top, 1 - left)
        elif case == 2:
            if returning_contours:
                segments.append((right_tuple, top_tuple))
            add_var = _hypot(1 - top, 1 - right)
        elif case == 3:
            if returning_contours:
                segments.append((right_tuple, left_tuple))
            add_var = _hypot(right - left, 1)
        elif case == 4:
            if returning_contours:
                segments.append((left_tuple, bottom_tuple))
            add_var = _hypot(left, bottom)
        elif case == 5:
            if returning_contours:
                segments.append((top_tuple, bottom_tuple))
            add_var = _hypot(top - bottom, 1)
        elif case == 6:
            if returning_contours:
                if vertex_connect_high:
                    segments.append((left_tuple, top_tuple))
                    segments.append((right_tuple, bottom_tuple))
                else:
                    segments.append((right_tuple, top_tuple))
                    segments.append((left_tuple, bottom_tuple))
            add_var = _hypot(1 - top, 1 - right) + _hypot(left, bottom)
        elif case == 7:
            if returning_contours:
                segments.append((right_tuple, bottom_tuple))
            add_var = _hypot(1 - bottom, right)
        elif case == 8:
            if returning_contours:
                segments.append((bottom_tuple, right_tuple))
            add_var = _hypot(1 - bottom, right)
        elif case == 9:
            if returning_contours:
                if vertex_connect_high:
                    segments.append((top_tuple, right_tuple))
                    segments.append((bottom_tuple, left_tuple))
                else:
                    segments.append((top_tuple, left_tuple))
                    segments.append((bottom_tuple, right_tuple))
            add_var = _hypot(top, 1 - left) + _hypot(1 - bottom, right)
        elif case == 10:
            if returning_contours:
                segments.append((bottom_tuple, top_tuple))
            add_var = _hypot(top - bottom, 1)
        elif case == 11:
            if returning_contours:
                segments.append((bottom_tuple, left_tuple))
            add_var = _hypot(left, bottom)
        elif case == 12:
            if returning_contours:
                segments.append((left_tuple, right_tuple))
            add_var = _hypot(right - left, 1)
        elif case == 13:
            if returning_contours:
                segments.append((top_tuple, right_tuple))
            add_var = _hypot(1 - top, 1 - right)
        elif case == 14:
            if returning_contours:
                segments.append((left_tuple, top_tuple))
            add_var = _hypot(top, 1 - left)
        perimeter += add_var

    return perimeter, segments
