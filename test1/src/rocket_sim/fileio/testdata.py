"""Test-stand data files (Step 6.1): a plain delimited table in, SI out.

Static-test loggers write CSV-ish files with arbitrary column names, units
and delimiters, so loading is split in two: `load_table` only parses the
file into named float columns; the COLUMN MAPPING (which column is time,
which is pressure, in what unit) is the user's call, made in the GUI dialog,
which then builds a `TestData` in SI. Nothing here knows about Qt or about
the simulator.

`burn_window` is the shared burn-time convention for characterization: the
burn spans the first to the last sample at or above `threshold` of the peak
(5% default). It brackets the ignition spike and cuts the blowdown tail --
the same idea openMotor's burnTime threshold serves.
"""

import csv
from dataclasses import dataclass
from pathlib import Path

_COMMENT_PREFIXES = ("#", ";", "//")


@dataclass
class Table:
    headers: list           # column names; synthesized when the file has none
    columns: list           # one list of floats per header, equal lengths

    def column(self, name):
        return self.columns[self.headers.index(name)]


@dataclass
class TestData:
    """One test's series, already in SI (the GUI applies the unit mapping)."""
    __test__ = False               # "Test..." name; keep pytest's hands off
    name: str
    time: list                     # s
    pressure: list = None          # Pa
    force: list = None             # N


def _split_rows(text):
    lines = [line for line in text.splitlines()
             if line.strip() and not line.lstrip().startswith(_COMMENT_PREFIXES)]
    if not lines:
        raise ValueError("the file has no data rows")
    try:
        dialect = csv.Sniffer().sniff("\n".join(lines[:10]), ",;\t ")
        rows = list(csv.reader(lines, dialect))
    except csv.Error:
        rows = [line.replace(",", " ").split() for line in lines]
    return [row for row in rows if any(cell.strip() for cell in row)]


def _to_float(cell):
    try:
        return float(cell.strip())
    except ValueError:
        return None


def load_table(path):
    """Parse a delimited text file into float columns. The first row names
    the columns when it is not numeric; ragged or non-numeric rows raise --
    a characterization must not silently skip samples."""
    rows = _split_rows(Path(path).read_text(encoding="utf-8-sig"))
    first = [_to_float(cell) for cell in rows[0]]
    if any(value is None for value in first):
        headers = [cell.strip() for cell in rows[0]]
        rows = rows[1:]
        if not rows:
            raise ValueError("the file has a header but no data rows")
    else:
        headers = [f"column {i + 1}" for i in range(len(rows[0]))]
    width = len(headers)
    columns = [[] for _ in range(width)]
    for i, row in enumerate(rows):
        if len(row) != width:
            raise ValueError(f"row {i + 1} has {len(row)} cells, expected {width}")
        for j, cell in enumerate(row):
            value = _to_float(cell)
            if value is None:
                raise ValueError(f"row {i + 1}, column {headers[j]!r}: "
                                 f"{cell!r} is not a number")
            columns[j].append(value)
    return Table(headers=headers, columns=columns)


def burn_window(time, values, threshold=0.05):
    """(i0, i1) inclusive indices of the burn: first and last sample at or
    above `threshold` of the peak. Raises when the series never rises."""
    peak = max(values)
    if peak <= 0.0:
        raise ValueError("the series never rises above zero")
    cut = threshold * peak
    above = [i for i, v in enumerate(values) if v >= cut]
    return above[0], above[-1]


def trapezoid(time, values, i0=None, i1=None):
    """Plain trapezoidal integral of values(t) over [i0, i1] (inclusive)."""
    lo = 0 if i0 is None else i0
    hi = len(time) - 1 if i1 is None else i1
    total = 0.0
    for k in range(lo, hi):
        total += 0.5 * (values[k] + values[k + 1]) * (time[k + 1] - time[k])
    return total
