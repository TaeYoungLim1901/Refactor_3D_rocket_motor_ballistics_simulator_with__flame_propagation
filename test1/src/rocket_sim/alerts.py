"""Design-check findings, reported rather than raised.

A motor can be geometrically impossible (a core wider than the grain), or
merely inadvisable (a port-to-throat ratio that will choke and erode). The
first must stop a simulation; the second must not. Both are SimAlerts, and the
caller decides by level.

Modelled on openMotor's SimAlert so the two tools' warnings line up.
"""

from dataclasses import dataclass
from enum import Enum


class AlertLevel(Enum):
    ERROR = "error"        # the motor cannot be simulated as specified
    WARNING = "warning"    # it can, but the result is suspect
    MESSAGE = "message"    # informational


class AlertKind(Enum):
    GEOMETRY = "geometry"      # shapes that cannot exist
    CONSTRAINT = "constraint"  # design limits (pressure, mass flux, Kn)
    VALUE = "value"            # a quantity outside a model's valid range


@dataclass(frozen=True)
class SimAlert:
    level: AlertLevel
    kind: AlertKind
    message: str
    location: str = ""     # e.g. "grain 2", "nozzle"

    def __str__(self):
        where = f"{self.location}: " if self.location else ""
        return f"[{self.level.value}] {where}{self.message}"


def errors(alerts):
    return [a for a in alerts if a.level is AlertLevel.ERROR]


def has_errors(alerts):
    return any(a.level is AlertLevel.ERROR for a in alerts)
