"""Generate the application icon (MASTER_PLAN Step 8.2).

Two modes:

    python tools/make_icon.py                      # default star-grain icon
    python tools/make_icon.py --from my_image.png  # any image you like

The default icon is a star-grain cross-section drawn from `grain_shapes.
core_boundary_radius` -- the SAME r(theta) the simulator seeds its level set
from, so the taskbar picture is literally the geometry the program burns.
`--from` accepts anything Pillow reads (PNG/JPG/...); a non-square image is
padded to square with transparency, never cropped, and a source >= 256 px
looks sharpest.

Both modes write BOTH outputs:

    packaging/rocket_sim.ico       the exe resource (multi-size, 256..16),
                                   consumed by rocket_sim.spec
    src/rocket_sim/data/icon.png   the runtime window icon -- ships inside the
                                   bundle via the spec's rocket_sim/data
                                   mapping; gui/app.py puts it on the
                                   QApplication (title bar / Alt-Tab / running
                                   taskbar entry, and source-tree runs, none of
                                   which read the exe resource)

Rebuild (packaging/build.ps1) after changing the icon. Windows Explorer caches
exe icons aggressively: if the OLD icon lingers on the new exe, rename the exe
or restart Explorer -- the file itself is correct.

The star render is supersampled 8x and box-filtered down, because the whole
thing has to survive being 16 px wide.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rocket_sim.grain_shapes import StarGrainParams, core_boundary_radius  # noqa: E402

ICO_OUT = ROOT / "packaging" / "rocket_sim.ico"
PNG_OUT = ROOT / "src" / "rocket_sim" / "data" / "icon.png"
SIZES = [256, 128, 64, 48, 32, 16]
SS = 8                      # supersampling factor

# Deliberately chunky: a delicate star vanishes at 16 px. Wide points, a fat
# web, and only 5 of them.
GRAIN = StarGrainParams(outer_radius=1.0, core_radius=0.30, point_radius=0.66,
                        star_points=5, fillet_radius=0.06, length=1.0)

CASE = (38, 44, 56, 255)        # gunmetal casing ring
PROPELLANT = (196, 158, 106, 255)   # the tan the 3D view renders the grain in
PORT_HOT = (255, 196, 74, 255)      # flame core
PORT_EDGE = (232, 116, 40, 255)     # cooler at the burning surface
CLEAR = (0, 0, 0, 0)

R_CASE_OUTER = 0.99
R_CASE_INNER = 0.86             # propellant OD


def render(px):
    n = px * SS
    ax = (np.arange(n) + 0.5) / n * 2.0 - 1.0       # -1..1, pixel centers
    x, y = np.meshgrid(ax, ax, indexing="xy")
    r = np.hypot(x, y)
    theta = np.arctan2(y, x)

    # The port wall, straight out of the simulator.
    r_core = core_boundary_radius("star", GRAIN, theta) * R_CASE_INNER

    img = np.zeros((n, n, 4), dtype=np.float64)
    img[r <= R_CASE_OUTER] = CASE
    img[r <= R_CASE_INNER] = PROPELLANT

    # Port, with a radial hot-to-cool ramp so it reads as burning rather than
    # as a hole.
    port = r < r_core
    t = np.clip(np.where(r_core > 0, r / np.maximum(r_core, 1e-9), 0.0), 0.0, 1.0)
    for c in range(4):
        img[..., c] = np.where(
            port, PORT_HOT[c] + (PORT_EDGE[c] - PORT_HOT[c]) * t, img[..., c])

    img[r > R_CASE_OUTER] = CLEAR

    # Box-filter down: premultiply so transparent pixels do not bleed dark
    # fringes into the rim.
    a = img[..., 3:4] / 255.0
    img[..., :3] *= a
    small = img.reshape(px, SS, px, SS, 4).mean(axis=(1, 3))
    a_small = small[..., 3:4] / 255.0
    small[..., :3] = np.divide(small[..., :3], a_small,
                               out=np.zeros_like(small[..., :3]), where=a_small > 0)
    return Image.fromarray(np.clip(small, 0, 255).astype(np.uint8), "RGBA")


def _resize_rgba(img, size):
    """LANCZOS resize that premultiplies alpha first. A plain RGBA resize
    averages the RGB values hidden UNDER transparent pixels into the edge
    pixels -- a halo in whatever color the invisible background happens to
    be. Same premultiply/unpremultiply the star render() below does."""
    arr = np.asarray(img, dtype=np.float64)
    a = arr[..., 3:4] / 255.0
    pre = arr.copy()
    pre[..., :3] *= a
    small = np.asarray(
        Image.fromarray(np.clip(pre, 0, 255).astype(np.uint8), "RGBA")
        .resize(size, Image.LANCZOS), dtype=np.float64)
    sa = small[..., 3:4] / 255.0
    small[..., :3] = np.divide(small[..., :3], sa,
                               out=np.zeros_like(small[..., :3]), where=sa > 0)
    return Image.fromarray(np.clip(small, 0, 255).astype(np.uint8), "RGBA")


def frames_from_image(path):
    """One frame per icon size from a user-supplied raster image. Non-square
    input is padded to square with transparency -- padding cannot destroy a
    logo, cropping can."""
    img = Image.open(path).convert("RGBA")
    side = max(img.size)
    square = Image.new("RGBA", (side, side), (0, 0, 0, 0))
    square.paste(img, ((side - img.width) // 2, (side - img.height) // 2))
    if side < SIZES[0]:
        print(f"note: {Path(path).name} is {img.width}x{img.height} px; "
              f"upscaling to {SIZES[0]} -- a >= {SIZES[0]} px source is sharper")
    return [_resize_rgba(square, (s, s)) for s in SIZES]


def main():
    parser = argparse.ArgumentParser(
        description="Write packaging/rocket_sim.ico + src/rocket_sim/data/icon.png")
    parser.add_argument(
        "--from", dest="source", metavar="IMAGE",
        help="use this image instead of the generated star-grain cross-section")
    args = parser.parse_args()

    if args.source:
        frames = frames_from_image(Path(args.source))
    else:
        frames = [render(s) for s in SIZES]

    ICO_OUT.parent.mkdir(parents=True, exist_ok=True)
    frames[0].save(ICO_OUT, format="ICO",
                   sizes=[(s, s) for s in SIZES],
                   append_images=frames[1:])
    print(f"wrote {ICO_OUT}  ({ICO_OUT.stat().st_size:,} bytes, sizes {SIZES})")
    PNG_OUT.parent.mkdir(parents=True, exist_ok=True)
    frames[0].save(PNG_OUT)
    print(f"wrote {PNG_OUT}  (256 px, runtime window icon)")
    print("rebuild the exe (packaging/build.ps1) to apply")


if __name__ == "__main__":
    main()
