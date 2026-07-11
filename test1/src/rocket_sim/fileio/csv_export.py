"""Simulation channel table as CSV (Step 5.5), with channel/grain selection.

Input is the SI channel dict both engines already speak (sim0d's channels;
the 3D history is adapted to the same shape by the GUI): scalar channels are
lists of floats, per-grain channels are lists of per-sample lists. Output is
SI on purpose -- "SI ends at the glass", and a CSV is a data file, not the
glass. Column headers carry the SI unit; per-grain channels get one column
per grain, openMotor-style G1..Gn suffixes (forward to aft).

`stats_panel.write_csv` (the Statistics tab's summary export) is untouched;
this module is the full-table export behind File > Export results CSV.
"""

from pathlib import Path

# SI unit shown in each column header. Channels absent here export unitless.
CHANNEL_UNITS = {
    "time": "s",
    "pressure": "Pa",
    "force": "N",
    "ab": "m^2",
    "kn": "-",
    "exitPressure": "Pa",
    "dThroat": "m",
    "mass": "kg",
    "massFlow": "kg/s",
    "massFlux": "kg/(m^2 s)",
    "regression": "m",
    "web": "m",
}


def grain_count(channels):
    """Number of grains the per-grain channels carry (0 if none present)."""
    for values in channels.values():
        if values and isinstance(values[0], (list, tuple)):
            return len(values[0])
    return 0


def channels_csv(channels, include=None, grains=None):
    """The CSV text. `include` lists the channel names to export in order
    ('time' is always exported first, asked for or not); None means all.
    `grains` lists 0-based grain indices for the per-grain columns; None
    means all."""
    names = [n for n in (include if include is not None else channels)
             if n in channels and n != "time"]
    names = ["time"] + names
    n_grains = grain_count(channels)
    wanted = list(range(n_grains)) if grains is None else [
        g for g in grains if 0 <= g < n_grains]

    header, columns = [], []
    for name in names:
        values = channels[name]
        unit = CHANNEL_UNITS.get(name)
        label = f"{name}({unit})" if unit else name
        if values and isinstance(values[0], (list, tuple)):
            for g in wanted:
                header.append(f"{label}(G{g + 1})")
                columns.append([row[g] for row in values])
        else:
            header.append(label)
            columns.append(list(values))

    lines = [",".join(header)]
    for row in zip(*columns):
        lines.append(",".join(repr(v) for v in row))
    return "\n".join(lines) + "\n"


def save(path, channels, include=None, grains=None):
    Path(path).write_text(channels_csv(channels, include, grains),
                          encoding="utf-8")
