"""`.rsim` -- this project's motor document, as YAML.

A superset of openMotor's `.ric`: same four data blocks, plus an `rsim` block
for what openMotor has no field for (engine choice, 3D grid settings, igniter,
erosive flag, c* efficiency). See fileio/ric.py for the interop layer.

Versioned. `_MIGRATIONS` upgrades older documents on load; a document from a
newer major version is refused rather than silently misread.
"""

import yaml

from rocket_sim.motor import DOCUMENT_VERSION, MotorConfig

# (major, minor) of the document read -> function(doc) -> doc, applied in order
# until the document reaches DOCUMENT_VERSION. Empty while 1.0 is the only
# version that has ever shipped.
_MIGRATIONS = {}


def _migrate(doc):
    version = tuple(doc.get("version", DOCUMENT_VERSION))
    while version in _MIGRATIONS:
        doc = _MIGRATIONS[version](doc)
        version = tuple(doc["version"])
    return doc


def dumps(config):
    return yaml.safe_dump(config.to_dict(), sort_keys=False, default_flow_style=False)


def loads(text):
    try:
        doc = yaml.safe_load(text)
    except yaml.YAMLError as exc:
        # pyyaml's parse errors do not derive from ValueError; normalize so
        # callers can treat "bad file" uniformly (gui/document.py catches this).
        raise ValueError(f"not a readable .rsim file: {exc}") from exc
    if not isinstance(doc, dict) or doc.get("type") != "motor":
        raise ValueError("not a rocket_sim motor document")
    return MotorConfig.from_dict(_migrate(doc))


def save(config, path):
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(dumps(config))


def load(path):
    with open(path, encoding="utf-8") as handle:
        return loads(handle.read())
