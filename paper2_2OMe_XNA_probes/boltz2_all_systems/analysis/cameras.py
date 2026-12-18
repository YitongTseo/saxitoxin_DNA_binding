"""
Registration of the PyMOL renders: where world coordinates fall in each image.

pymol/render.py draws two marker spheres (red, blue) at known world positions for each camera.
Finding their centres in the calibration image gives the true scale (pixels per Angstrom) and
the pixel that world (0, 0) lands on, so an image can be placed in a matplotlib axes whose
units are Angstroms and everything drawn there -- structures, scale bars, height arrows -- is
to scale. Nothing here trusts PyMOL's projection arithmetic.

    cam = cameras()["row25"]
    cam["extent"]   # (left, right, bottom, top) in Angstrom, for imshow(extent=...)
    cam["s"]        # pixels per Angstrom
"""
import os, json
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.normpath(os.path.join(HERE, "..", "figures"))


def _centroid(mask):
    ys, xs = np.nonzero(mask)
    if not len(xs):
        raise RuntimeError("marker not found in calibration image")
    return xs.mean(), ys.mean()


def cameras():
    spec = json.load(open(os.path.join(FIG, "_cameras.json")))
    out = {}
    for name, c in spec.items():
        im = np.asarray(Image.open(os.path.join(FIG, f"_cal_{name}.png")).convert("RGBA")).astype(int)
        opaque = im[..., 3] > 128
        R, G, B = im[..., 0], im[..., 1], im[..., 2]
        red = opaque & (R > 90) & (R > 2 * (G + B))
        blue = opaque & (B > 90) & (B > 2 * (R + G))
        (rx, ry), (bx, by) = _centroid(red), _centroid(blue)
        A, Bw = c["markers"]["A"], c["markers"]["B"]
        sx = (bx - rx) / (Bw[0] - A[0])
        sy = (ry - by) / (Bw[1] - A[1])
        s = 0.5 * (sx + sy)
        if abs(sx - sy) / s > 0.01:
            raise RuntimeError(f"{name}: anisotropic scale {sx:.3f} vs {sy:.3f} px/A")
        x0 = rx - A[0] * s                       # pixel column of world x = 0
        y0 = ry + A[1] * s                       # pixel row of world y = 0 (rows grow downward)
        w_px, h_px = im.shape[1], im.shape[0]
        out[name] = dict(
            s=s, x0=x0, y0=y0, w_px=w_px, h_px=h_px,
            extent=((0 - x0) / s, (w_px - x0) / s, -(h_px - y0) / s, y0 / s),
            nominal=c["px_per_A"])
    return out


if __name__ == "__main__":
    for k, v in cameras().items():
        l, r, b, t = v["extent"]
        print(f"{k}: {v['s']:.3f} px/A (nominal {v['nominal']}),  window x {l:.1f}..{r:.1f} A, "
              f"y {b:.1f}..{t:.1f} A")
