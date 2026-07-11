"""RASP .eng export (Step 5.5): the thrust curve flight simulators eat.

Format and semantics follow openMotor's EngExporter (pinned clone,
uilib/converters/engExporter.py), read off the source:

  * header line: `designation diameter_mm length_mm P prop_kg total_kg maker`
    ('P' is the delay field -- plugged, no ejection charge);
  * one `time force` pair per line, seconds and newtons;
  * a zero-thrust point 10 ms after the burn if the curve does not end on 0
    (RAS Aero requires it);
  * a t=0 sample gets +0.01 N so the curve never starts at exactly zero;
  * the motor ends with two `;` comment lines. Appending to an existing file
    is legal -- .eng files hold many motors.

One deliberate departure (MASTER_PLAN 5.5): the curve is DECIMATED to at most
`max_points` pairs (default 32, the traditional RASP reader limit) by index
subsampling that always keeps the first sample, the peak-thrust sample and
the last sample. openMotor writes every sample; several old readers truncate
or refuse those files.

The designation ("J450") is openMotor's convention exactly: the impulse class
is the letter(s) for ceil(log2(impulse / 1.25)) counted from A, the number is
the average thrust over the samples.
"""

import math
from pathlib import Path


def impulse_letters(total_impulse):
    """The impulse class letter(s) for a total impulse in N*s: A covers
    (1.25, 2.5], each class doubles, Z overflows into AA etc. (openMotor's
    base-26 walk, transcribed). Below 1.25 N*s there is no class."""
    if total_impulse < 1.25:
        return "N/A"
    letters = ""
    order = int(math.log(total_impulse / 1.25, 2)) + 1
    for _ in range(int(math.log(order, 26)) + 1):
        remainder = order % 26
        letters = chr(remainder + 64) + letters
        order = (order - remainder) // 26
    return letters


def designation(total_impulse, average_force):
    """The amateur-rocketry designation string, e.g. 'J450'."""
    letters = impulse_letters(total_impulse)
    if letters == "N/A":
        return "N/A"
    return f"{letters}{average_force:.0f}"


def decimate_thrust_curve(time, force, max_points=32):
    """At most `max_points` (t, F) pairs, always REAL samples: uniformly
    spaced indices, with the first, the peak-force and the last sample forced
    in (dropping the peak flattens the motor a flight simulator sees)."""
    n = len(time)
    if n <= max_points:
        return list(time), list(force)
    keep = {round(i * (n - 1) / (max_points - 1)) for i in range(max_points)}
    keep.add(max(range(n), key=lambda i: force[i]))
    while len(keep) > max_points:
        # forcing the peak in may have pushed us one over; drop its nearest
        # interior neighbour (never the endpoints)
        peak = max(range(n), key=lambda i: force[i])
        candidates = sorted(keep - {0, n - 1, peak},
                            key=lambda i: abs(i - peak))
        if not candidates:
            break
        keep.discard(candidates[0])
    indices = sorted(keep)
    return [time[i] for i in indices], [force[i] for i in indices]


def eng_text(name, diameter_m, length_m, prop_mass_kg, hardware_mass_kg,
             manufacturer, time, force, max_points=32):
    """The complete .eng block for one motor, SI in, RASP units out."""
    time, force = decimate_thrust_curve(time, force, max_points)
    if force[-1] != 0.0:
        time = time + [time[-1] + 0.01]
        force = force + [0.0]
    header = " ".join([
        name,
        str(round(diameter_m * 1000.0, 6)),
        str(round(length_m * 1000.0, 6)),
        "P",
        str(round(prop_mass_kg, 6)),
        str(round(prop_mass_kg + hardware_mass_kg, 6)),
        manufacturer,
    ])
    lines = [header]
    for t, f in zip(time, force):
        if t == 0.0:
            f += 0.01           # openMotor: never start at exactly zero thrust
        lines.append(f"{round(t, 4)} {round(f, 4)}")
    lines += [";", ";"]
    return "\n".join(lines) + "\n"


def save(path, *, name, diameter_m, length_m, prop_mass_kg,
         hardware_mass_kg, manufacturer, time, force,
         append=False, max_points=32):
    """Write (or append) one motor's .eng block."""
    text = eng_text(name, diameter_m, length_m, prop_mass_kg,
                    hardware_mass_kg, manufacturer, time, force, max_points)
    mode = "a" if append else "w"
    with Path(path).open(mode, encoding="ascii") as handle:
        handle.write(text)
