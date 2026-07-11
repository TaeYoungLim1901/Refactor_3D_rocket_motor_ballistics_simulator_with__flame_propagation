"""The user's propellant library (Step 5.4): a YAML list beside preferences.

Built-ins live in code (`propellant.BUILTIN_PROPELLANTS`, transcribed from the
pinned openMotor clone) and are read-only; what the user characterizes or
tweaks lands here. A motor DOCUMENT always embeds its propellant in full, so a
.rsim opens identically on a machine without this library -- the library only
feeds the GUI's combo and editor.
"""

from pathlib import Path

import platformdirs
import yaml

from rocket_sim.motor import propellant_from_dict, propellant_to_dict

LIBRARY_VERSION = (1, 0)


def library_path():
    return Path(platformdirs.user_config_dir("rocket_sim")) / "propellants.yaml"


def load_user_propellants(path=None):
    """The saved library as a list of Propellant, oldest first. A missing file
    is an empty library (first launch); an unreadable one raises ValueError so
    the GUI can say which file is broken instead of silently dropping it."""
    path = Path(path) if path is not None else library_path()
    if not path.exists():
        return []
    try:
        doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise ValueError(f"unreadable propellant library {path}: {exc}") from exc
    if not isinstance(doc, dict) or doc.get("type") != "propellants":
        raise ValueError(f"{path} is not a propellant library")
    try:
        return [propellant_from_dict(entry) for entry in doc.get("data", [])]
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"invalid propellant in {path}: {exc}") from exc


def save_user_propellants(propellants, path=None):
    path = Path(path) if path is not None else library_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    doc = {
        "version": list(LIBRARY_VERSION),
        "type": "propellants",
        "data": [propellant_to_dict(p) for p in propellants],
    }
    path.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")
