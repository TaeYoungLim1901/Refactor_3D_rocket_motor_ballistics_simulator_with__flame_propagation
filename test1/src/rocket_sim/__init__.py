"""rocket_sim -- solid rocket motor internal ballistics.

The single source of truth for the version. Read by the GUI's About dialog and
by packaging/version_info.py, which stamps it into the Windows exe resource --
so Help > About and the file's Properties tab cannot disagree.
"""

__version__ = "1.0.0"
VERSION_TUPLE = tuple(int(part) for part in __version__.split("."))
