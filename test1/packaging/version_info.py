"""Windows VERSIONINFO resource for RocketSim.exe (MASTER_PLAN Step 8.2).

Imported BY THE SPEC (which is ordinary Python, executed in the build process),
which then hands `VERSION_INFO` to `EXE(version=...)`. PyInstaller accepts a
`VSVersionInfo` object directly (building/api.py: `isinstance(self.versrsrc,
versioninfo.VSVersionInfo)`).

Do NOT pass this file's PATH to `EXE(version=...)` instead. That code path
`eval()`s the file as a single bare expression, so a module with imports in it
fails with "Failed to deserialize VSVersionInfo from text-based representation!".

The version comes from `rocket_sim.__version__`, so the exe's Properties tab and
the GUI's Help > About cannot drift apart.
"""

import sys
from pathlib import Path

from PyInstaller.utils.win32.versioninfo import (
    FixedFileInfo, StringFileInfo, StringStruct, StringTable, VarFileInfo,
    VarStruct, VSVersionInfo,
)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from rocket_sim import VERSION_TUPLE, __version__  # noqa: E402

_v = tuple(VERSION_TUPLE) + (0,) * (4 - len(VERSION_TUPLE))     # -> (M, m, p, 0)

VERSION_INFO = VSVersionInfo(
    ffi=FixedFileInfo(filevers=_v, prodvers=_v, mask=0x3F, flags=0x0,
                      OS=0x40004, fileType=0x1, subtype=0x0, date=(0, 0)),
    kids=[
        StringFileInfo([
            StringTable("040904B0", [       # US English, Unicode
                StringStruct("FileDescription",
                             "Solid Rocket Motor Internal Ballistics Simulator"),
                StringStruct("FileVersion", __version__),
                StringStruct("InternalName", "RocketDuck"),
                StringStruct("LegalCopyright",
                             "Propellant data after R. Nakka. Verified against "
                             "openMotor (GPLv3, A. Reilley) -- see README."),
                StringStruct("OriginalFilename", "RocketDuck.exe"),
                StringStruct("ProductName", "RocketDuck"),
                StringStruct("ProductVersion", __version__),
            ]),
        ]),
        VarFileInfo([VarStruct("Translation", [0x0409, 1200])]),
    ],
)
