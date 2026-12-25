"""Sternenhimmel (Astro-Agent): prozedurale 3D-equirect-Sky-Textur + Punktfeld.

Verbesserungen (siehe BEWERTUNG.md):
- Echt 3D-sphaerisches Milchstrassenband (kein x/y-Korrelationsbug, keine Naht
  bei u=0/1, keine Pol-Stauchung).
- Isotrop verteilte Hintergrundsterne (gleichverteilt in cos(theta) statt y).
- Realistische Planck-Farbtemperaturen (O/B blau-weiss bis K/M orange-rot),
  galaktischer Kern-Bulge, 3D-Staubbaender und schwache Nebel/Galaxien.
- Deterministisch aus Seed, gecacht in assets/sky_2048x1024.png.
"""
from __future__ import annotations
import os
import numpy as np

CACHE = os.path.join(os.path.dirname(__file__), "..", "assets", "sky_2048x1024.png")
_SKY_VERSION_TAG = "v3_3d_zup_sharp"
_CACHE_META = CACHE + ".ver"


def _star_colors_batch(rng, n: int) -> np.ndarray:
    """Realistische stellare Farbtemperaturen (O/B -> A -> F/G -> K -> M)."""
    t = rng.random(n)
    cols = np.empty((n, 3), dtype=np.float32)
    m0 = t < 0.14                       # O/B: heiss, blau-weiss
    m1 = (t >= 0.14) & (t < 0.38)       # A: weiss-blaeulich
    m2 = (t >= 0.38) & (t < 0.68)       # F/G: warm-weiss / sonnengelb
    m3 = (t >= 0.68) & (t < 0.88)       # K: gold-orange
    m4 = t >= 0.88                      # M: kuehl, orange-rot
    cols[m0] = (0.62, 0.78, 1.00)
    cols[m1] = (0.90, 0.94, 1.00)
    cols[m2] = (1.00, 0.96, 0.86)
    cols[m3] = (1.00, 0.82, 0.56)
    cols[m4] = (1.00, 0.58, 0.36)
    return cols


def _dir_to_pixel(dirs: np.ndarray, w: int, h: int):
    """3D-Richtung (Z-up) -> equirectangular Pixel (x, y), Zeile 0 = +Z."""
    lon = np.arctan2(dirs[:, 1], dirs[:, 0])          # [-pi, pi]
    theta = np.arccos(np.clip(dirs[:, 2], -1.0, 1.0))  # [0, pi], 0=+Z
    x = (lon / (2.0 * np.pi) + 0.5) * w
    y = (theta / np.pi) * (h - 1)
    return x, y


def _galactic_basis():
    """Orthonormale galaktische Basis (g_x, g_y, g_n) in Z-up-Weltkoordinaten.
    So ausgerichtet, dass das Milchstrassenband samt Kern diagonal durch die
    Standard-Blickrichtung (-0.60, +0.64, -0.49) verlaeuft."""
    gn = np.array([0.46, 0.56, 0.69], dtype=np.float64)
    gn /= np.linalg.norm(gn)
    ref = np.array([-0.60, 0.64, -0.49], dtype=np.float64)
    gx = ref - np.dot(ref, gn) * gn
    gx /= np.linalg.norm(gx)
    gy = np.cross(gn, gx)
    return gx, gy, gn


def _trig_noise_3d(dx, dy, dz) -> np.ndarray:
    """Schnelles, deterministisches, absolut nahtfreies 3D-Rauschen auf S^2."""
    n1 = np.sin(3.7 * dx + 2.3 * dy - 1.9 * dz) * np.cos(2.9 * dy + 3.1 * dz + 0.7)
    n2 = np.sin(7.3 * dx - 5.1 * dy + 6.4 * dz + 1.2) * np.cos(6.1 * dx + 7.9 * dz - 0.5)
    n3 = np.sin(14.7 * dx + 11.3 * dy - 13.1 * dz - 0.9) * np.cos(13.3 * dy - 12.7 * dz + 2.1)
    return 0.55 * n1 + 0.30 * n2 + 0.15 * n3


def make_sky_texture(w: int = 4096, h: int = 2048, seed: int = 7) -> np.ndarray:
    """-> (H, W, 3) uint8 equirect-Textur (Z-up: Zeile 0 = +Z, u=0.5 -> +X)."""
    rng = np.random.default_rng(seed)
    img = np.full((h, w, 3), 2.5, dtype=np.float32)

    # 3D-Richtungsgitter fuer jedes Pixel (nahtfrei ueber u=0/1 und Pole)
    theta = (np.arange(h, dtype=np.float32) + 0.5) / h * np.pi          # [0, pi]
    lon = ((np.arange(w, dtype=np.float32) + 0.5) / w - 0.5) * 2.0 * np.pi
    st = np.sin(theta)[:, None]
    dx = st * np.cos(lon)[None, :]
    dy = st * np.sin(lon)[None, :]
    dz = np.broadcast_to(np.cos(theta)[:, None], (h, w))

    gx, gy, gn = _galactic_basis()
    # Galaktische Koordinaten: sin(b) = d . gn, Kernrichtung = gx
    sin_b = dx * gn[0] + dy * gn[1] + dz * gn[2]
    cos_l = dx * gx[0] + dy * gx[1] + dz * gx[2]

    # Milchstrassen-Band + warmer galaktischer Bulge + 3D-Staubbaender
    noise = _trig_noise_3d(dx, dy, dz)
    band = np.exp(-0.5 * (sin_b / 0.16) ** 2)
    core = np.exp(-0.5 * (sin_b / 0.22) ** 2) * np.clip(cos_l, 0.0, 1.0) ** 2.6
    filament = 0.70 + 0.30 * noise
    # Kuehler blaeulicher Aussenarm + goldener Kern-Bulge
    img += (band * filament * 56.0)[..., None] * np.array([0.68, 0.78, 1.00], dtype=np.float32)
    img += (core * 72.0)[..., None] * np.array([1.00, 0.86, 0.66], dtype=np.float32)

    # Dunkle Staubbaender entlang des galaktischen Aequators
    dust_wave = 0.045 * np.sin(4.0 * (dx * gy[0] + dy * gy[1] + dz * gy[2]) + 2.2 * noise)
    dust = np.exp(-0.5 * ((sin_b - dust_wave) / 0.048) ** 2) * np.clip(0.55 + 0.45 * noise, 0.0, 1.0)
    img *= (1.0 - 0.68 * dust)[..., None]

    # 22.000 scharfe Sterne: 64% im 3D-Milchstrassenband, 36% streng isotrop auf S^2
    n_stars = 22000
    n_band = int(n_stars * 0.64)
    n_iso = n_stars - n_band

    # Band-Sterne (echte 3D-Sampling entlang galaktischer Ebene -> keine Pol-Verzerrung)
    az = rng.uniform(0.0, 2.0 * np.pi, n_band)
    lat_b = np.clip(rng.normal(0.0, 0.145, n_band), -0.49 * np.pi, 0.49 * np.pi)
    cb, sb = np.cos(lat_b), np.sin(lat_b)
    dirs_band = (
        (cb * np.cos(az))[:, None] * gx
        + (cb * np.sin(az))[:, None] * gy
        + sb[:, None] * gn
    )

    # Isotrope Hintergrundsterne (cos(theta) gleichverteilt!)
    z_iso = rng.uniform(-1.0, 1.0, n_iso)
    az_iso = rng.uniform(0.0, 2.0 * np.pi, n_iso)
    r_xy = np.sqrt(np.maximum(0.0, 1.0 - z_iso * z_iso))
    dirs_iso = np.column_stack([r_xy * np.cos(az_iso), r_xy * np.sin(az_iso), z_iso])

    dirs = np.vstack([dirs_band, dirs_iso])
    xs, ys = _dir_to_pixel(dirs, w, h)
    # Magnituden-Power-Law: viele schwache, wenige sehr helle Leitsterne
    bright = (rng.random(n_stars) ** 2.6) * 1.35 + 0.10
    colors = _star_colors_batch(rng, n_stars)

    # Schnelles Zeichnen: schwaechere Sterne direkt (1-2 px), hellere mit weichem PSF-Halo
    ix = np.mod(np.round(xs).astype(np.int32), w)
    iy = np.clip(np.round(ys).astype(np.int32), 0, h - 1)

    faint = bright < 0.55
    np.add.at(img, (iy[faint], ix[faint]), (bright[faint, None] * 255.0) * colors[faint])

    # Helle Sterne mit scharfer Gauss-PSF (einschl. wrap-around bei x=0/w)
    bright_idx = np.flatnonzero(~faint)
    for k in bright_idx:
        b = float(bright[k])
        col = colors[k]
        cx, cy = int(ix[k]), int(iy[k])
        rad = int(1 + b * 1.45)
        sigma2 = max(0.42, (0.36 * rad) ** 2)
        y0, y1 = max(0, cy - rad), min(h, cy + rad + 1)
        yy = np.arange(y0, y1, dtype=np.float32) - cy
        xx_off = np.arange(-rad, rad + 1, dtype=np.float32)
        xx = (cx + xx_off.astype(np.int32)) % w
        r2 = yy[:, None] ** 2 + xx_off[None, :] ** 2
        psf = b * np.exp(-0.5 * r2 / sigma2)
        img[y0:y1, xx] += (psf * 255.0)[..., None] * col

    # Wenige schwache Hintergrund-Galaxien / Nebel
    for _ in range(14):
        gx0 = float(rng.uniform(0, w))
        gy0 = float(rng.uniform(h * 0.12, h * 0.88))
        rad = float(rng.uniform(7, 16))
        ang = float(rng.uniform(0, np.pi))
        ca, sa = np.cos(ang), np.sin(ang)
        tint = np.array([1.0, 0.90, 0.78], dtype=np.float32) if rng.random() < 0.6 else np.array([0.75, 0.86, 1.0], dtype=np.float32)
        ir = int(np.ceil(rad))
        y0, y1 = max(0, int(gy0 - ir)), min(h, int(gy0 + ir + 1))
        x_offs = np.arange(-ir, ir + 1)
        xx = (int(gx0) + x_offs) % w
        yy = np.arange(y0, y1)
        du = x_offs[None, :] * ca - (yy[:, None] - gy0) * sa
        dv = x_offs[None, :] * sa + (yy[:, None] - gy0) * ca
        ell = (du / rad) ** 2 + (dv / (rad * 0.42)) ** 2
        glow = np.exp(-2.2 * ell) * (ell < 1.2) * 30.0
        img[y0:y1, xx] += glow[..., None] * tint

    return np.clip(img, 0, 255).astype(np.uint8)


def load_sky_texture(force_rebuild: bool = False) -> np.ndarray:
    from PIL import Image
    tag_ok = False
    if os.path.exists(CACHE) and os.path.exists(_CACHE_META) and not force_rebuild:
        try:
            with open(_CACHE_META, "r", encoding="utf-8") as f:
                tag_ok = (f.read().strip() == _SKY_VERSION_TAG)
        except OSError:
            tag_ok = False
    if tag_ok:
        return np.asarray(Image.open(CACHE).convert("RGB"))
    tex = make_sky_texture()
    os.makedirs(os.path.dirname(os.path.abspath(CACHE)), exist_ok=True)
    Image.fromarray(tex).save(CACHE)
    with open(_CACHE_META, "w", encoding="utf-8") as f:
        f.write(_SKY_VERSION_TAG)
    return tex


def generate_starfield(n_stars: int = 4000, radius: float = 900.0, seed: int = 7):
    """Punktfeld-Fallback (persistente float32-Arrays, Z-up, galaktische Ebene)."""
    rng = np.random.default_rng(seed + 1)
    gx, gy, gn = _galactic_basis()
    n_band = int(n_stars * 0.55)
    n_iso = n_stars - n_band

    az = rng.uniform(0.0, 2.0 * np.pi, n_band)
    lat = np.clip(rng.normal(0.0, 0.16, n_band), -0.49 * np.pi, 0.49 * np.pi)
    dirs_band = (
        (np.cos(lat) * np.cos(az))[:, None] * gx
        + (np.cos(lat) * np.sin(az))[:, None] * gy
        + np.sin(lat)[:, None] * gn
    )
    z_iso = rng.uniform(-1.0, 1.0, n_iso)
    az_iso = rng.uniform(0.0, 2.0 * np.pi, n_iso)
    r_xy = np.sqrt(np.maximum(0.0, 1.0 - z_iso * z_iso))
    dirs_iso = np.column_stack([r_xy * np.cos(az_iso), r_xy * np.sin(az_iso), z_iso])
    dirs = np.vstack([dirs_band, dirs_iso])

    pos = (dirs * radius).astype(np.float32)
    colors = _star_colors_batch(rng, n_stars)
    sizes = (rng.random(n_stars) ** 2.2 * 3.2 + 0.7).astype(np.float32)
    return pos, colors, sizes
