"""Drei Schwarze Löcher — PyQt6 + PyOpenGL, Z-up CAD-Kamera, 3-Körper-GR-Geodäten-Raymarcher.

Physik & Optik:
- Bahndynamik: adaptiver symplektischer Velocity-Verlet (physics.py), analytische
  Quadrupol-Gravitationswellen + Schwarzschild-QNM-Ringdown (waves.py).
- Optik: Echte Schwarzschild-Nullgeodäten-Integration im Fragment-Shader
  (d²r/dλ² = -3/2 · Σ r_s · |d × v|² / |d|⁵ · d) fuer alle 3 BHs gleichzeitig:
  exakter Schatten (b_crit = 2.598 r_s), Einstein-Ring, invertiertes Sekundärbild
  des Hintergrunds (Sterne, Milchstraße, 3D-Gitter, Bahnen), Luminet-Rückseitenbögen
  von Akkretionsscheiben und gegenseitige Mehrkörper-Linsung (NASA-2021-Effekt).
- 3D-Raumgitter mit exakter Fixpunkt-Zentrierung auf jedem Schwarzen Loch (auch bei
  engen Begegnungen kein Versatz zwischen Krümmungszentrum und Schatten).

Start: ./run.sh   Headless: ./run.sh --smoke
Steuerung: Linke Maustaste=Orbit, Rechte/Mittlere=Pan, Mausrad=Zoom,
1=Front, 2=Oben, 3=Seite, F=Fokussieren (zyklisch), Leertaste=Pause, R=Reset.
"""
from __future__ import annotations
import ctypes, math, os, sys, time as _time
import numpy as np
from PyQt6.QtCore import Qt, QPointF
from PyQt6.QtGui import QSurfaceFormat, QColor, QPainter, QPen
from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QLabel,
    QSlider, QPushButton, QComboBox, QCheckBox, QDoubleSpinBox, QDockWidget,
    QPlainTextEdit, QScrollArea,
)
from PyQt6.QtOpenGL import QOpenGLWindow
from OpenGL.GL import *
from OpenGL.GLU import gluPerspective, gluLookAt
from .physics import (
    Body, adaptive_leapfrog_step, merge_colliding_bodies, predict_trajectories,
    total_energy, total_momentum, total_angular_momentum, center_of_mass,
    initial_conditions, schwarzschild_radius_km, photon_sphere_radius_km,
    shadow_radius_km, isco_radius_km, visual_radius, time_scale_factor,
)
from .starfield import generate_starfield, load_sky_texture
from .waves import WaveField, C_VIS
from .analysis import AnalysisRecorder

TRAIL_COLORS = [
    (0.20, 0.90, 1.00),  # BH1: Elektrisches Cyan
    (1.00, 0.78, 0.22),  # BH2: Leuchtendes Gold
    (0.95, 0.40, 1.00),  # BH3: Helles Magenta-Violett
]

NEAR_PLANE = 0.1
FAR_PLANE = 3000.0
FOV_DEG = 55.0
SHADOW_RATIO = 1.5 * math.sqrt(3.0)  # b_crit / r_s = 2.598076...


def _ptr(arr):
    return arr


# ---------- Fullscreen-Quad für GR-Geodäten-Pass ----------
QUAD_VX = np.array([
    [-1.0, -1.0], [1.0, -1.0], [1.0, 1.0],
    [-1.0, -1.0], [1.0,  1.0], [-1.0, 1.0],
], dtype=np.float32)


# ---------- Statisches 3D-Raumgitter (X, Y, Z) ----------
def _grid3d_template(nx: int = 7, ny: int = 7, nz: int = 5,
                     extent_xy: float = 44.0, extent_z: float = 30.0,
                     sub_xy: int = 44, sub_z: int = 32):
    """Luftiges, fein unterteiltes 3D-Raumgitter in X, Y und Z."""
    xs = np.linspace(-extent_xy, extent_xy, nx, dtype=np.float32)
    ys = np.linspace(-extent_xy, extent_xy, ny, dtype=np.float32)
    zs = np.linspace(-extent_z, extent_z, nz, dtype=np.float32)
    sx = np.linspace(-extent_xy, extent_xy, sub_xy + 1, dtype=np.float32)
    sy = np.linspace(-extent_xy, extent_xy, sub_xy + 1, dtype=np.float32)
    sz = np.linspace(-extent_z, extent_z, sub_z + 1, dtype=np.float32)

    pts_list, idx_list = [], []
    offset = 0

    def _add_polyline(coords):
        nonlocal offset
        n = len(coords)
        pts_list.append(coords)
        a = np.arange(offset, offset + n - 1, dtype=np.int32)
        seg = np.empty(2 * (n - 1), dtype=np.int32)
        seg[0::2] = a
        seg[1::2] = a + 1
        idx_list.append(seg)
        offset += n

    for y in ys:
        for z in zs:
            c = np.empty((len(sx), 3), dtype=np.float32)
            c[:, 0] = sx; c[:, 1] = y; c[:, 2] = z
            _add_polyline(c)
    for x in xs:
        for z in zs:
            c = np.empty((len(sy), 3), dtype=np.float32)
            c[:, 0] = x; c[:, 1] = sy; c[:, 2] = z
            _add_polyline(c)
    for x in xs:
        for y in ys:
            c = np.empty((len(sz), 3), dtype=np.float32)
            c[:, 0] = x; c[:, 1] = y; c[:, 2] = sz
            _add_polyline(c)

    pts = np.vstack(pts_list).astype(np.float32)
    line_idx = np.concatenate(idx_list).astype(np.int32)

    r_ell = np.sqrt((pts[:, 0] / extent_xy) ** 2 + (pts[:, 1] / extent_xy) ** 2 + (pts[:, 2] / extent_z) ** 2)
    edge_fade = np.clip(1.0 - np.clip((r_ell - 0.72) / 0.55, 0.0, 1.0), 0.0, 1.0).astype(np.float32)

    r_3d = np.linalg.norm(pts, axis=1).astype(np.float32)
    r_xy = np.hypot(pts[:, 0], pts[:, 1]).astype(np.float32)
    phi = np.arctan2(pts[:, 1], pts[:, 0]).astype(np.float32)
    r_safe = np.maximum(r_3d, 1e-4)
    rxy_safe = np.maximum(r_xy, 1e-4)
    cos_t = pts[:, 2] / r_safe
    sin_t = r_xy / r_safe
    cos_p = pts[:, 0] / rxy_safe
    sin_p = pts[:, 1] / rxy_safe
    e_r = (pts / r_safe[:, None]).astype(np.float32)
    e_theta = np.stack([cos_t * cos_p, cos_t * sin_p, -sin_t], axis=-1).astype(np.float32)
    e_phi = np.stack([-sin_p, cos_p, np.zeros_like(sin_p)], axis=-1).astype(np.float32)

    return pts, line_idx, edge_fade, r_3d, phi, e_r, e_theta, e_phi


def deform_3d_grid(pts: np.ndarray, bodies, soft_r: float = 9.0, pull_strength: float = 0.80):
    """Verformt das 3D-Raumgitter isotrop in Richtung jedes Schwarzen Lochs
    mit EXAKTER Fixpunkt-Eigenschaft p'(r_k) == r_k fuer jedes BH k.

    Durch die glatte Null-Maske m_i(p) = Prod_{j!=i} r_j^2 / (r_j^2 + r_mask^2)
    zieht kein anderes BH den Konvergenzpunkt von BH k weg — auch wenn zwei
    Schwarze Loecher sehr dicht beieinander stehen, liegen Gitter-Senke und
    Schwarzes Loch immer exakt uebereinander!
    """
    n_pts = len(pts)
    if not bodies:
        return pts.copy(), np.zeros(n_pts, dtype=np.float32)

    n_b = len(bodies)
    mt = max(sum(b.mass for b in bodies), 1e-6)
    b_pos = [b.pos.astype(np.float32) for b in bodies]
    d_list = [pts - p for p in b_pos]
    r2_list = [np.sum(d * d, axis=1) for d in d_list]

    # Paarweise Abstaende fuer adaptive Kernweichung & Maskenradius
    pair_d = np.full((n_b, n_b), np.inf, dtype=np.float32)
    for i in range(n_b):
        for j in range(i + 1, n_b):
            dist_ij = float(np.linalg.norm(b_pos[i] - b_pos[j]))
            pair_d[i, j] = pair_d[j, i] = dist_ij

    disp = np.zeros_like(pts, dtype=np.float32)
    curv = np.zeros(n_pts, dtype=np.float32)
    nearest_d = np.full(n_pts, np.inf, dtype=np.float32)

    for i, b in enumerate(bodies):
        r2_i = r2_list[i]
        nearest_d = np.minimum(nearest_d, np.sqrt(r2_i))
        min_sep = float(np.min(pair_d[i])) if n_b > 1 else np.inf
        s_i = min(soft_r, max(2.2, 0.52 * min_sep))
        s2_i = np.float32(s_i * s_i)

        # Glatte Null-Maske an allen anderen BH-Positionen -> Fixpunkt p'(r_k) = r_k!
        mask = np.ones(n_pts, dtype=np.float32)
        for j in range(n_b):
            if j == i:
                continue
            r_m = min(0.65 * float(pair_d[i, j]), 6.5)
            rm2 = np.float32(max(r_m * r_m, 0.25))
            mask *= r2_list[j] / (r2_list[j] + rm2)

        w_eff = float(b.mass / (b.mass + 0.25 * mt))
        A_i = np.float32(pull_strength * w_eff * s2_i)
        factor = (A_i / (r2_i + s2_i)) * mask
        disp -= factor[:, None] * d_list[i]
        curv += np.float32(w_eff) * (s2_i / (r2_i + s2_i))

    disp_norm = np.linalg.norm(disp, axis=1)
    max_allowed = np.maximum(0.84 * nearest_d, 1e-4)
    scale = np.minimum(1.0, max_allowed / np.maximum(disp_norm, 1e-6))
    disp *= scale[:, None]
    deformed = pts + disp
    strain_mag = np.clip(curv * 1.15, 0.0, 1.0).astype(np.float32)
    return deformed, strain_mag


GRID3D_PTS, GRID3D_LINE_IDX, GRID3D_FADE, GRID3D_R, GRID3D_PHI, GRID3D_ER, GRID3D_ETH, GRID3D_EPH = _grid3d_template()


# ---------- Exakter 3-Körper-Schwarzschild-GR-Geodäten-Raymarcher ----------
GR_VS = """#version 120
attribute vec2 aPos;
varying vec2 vUv;
void main() {
    vUv = aPos * 0.5 + 0.5;
    gl_Position = vec4(aPos, 0.0, 1.0);
}
"""

GR_FS = """#version 120
varying vec2 vUv;

uniform sampler2D uSky;
uniform sampler2D uOverlayColor;
uniform sampler2D uOverlayDepth;

uniform vec3 uEye, uRight, uUp, uFwd;
uniform float uTanHalfFovX, uTanHalfFovY;
uniform float uNear, uFar;
uniform float uMaxStep, uMaxTravel, uEscapeR;
uniform float uTime;
uniform float uShowStars;

uniform int uNBH;
uniform vec3 uBHPos[3];
uniform float uBHRs[3];        // optischer Schwarzschild-Radius r_s = r_shadow / 2.598
uniform float uBHEat[3];       // 1.0 wenn Akkretionsscheibe aktiv, sonst 0.0
uniform vec3 uDiskRight[3];
uniform vec3 uDiskFwd[3];
uniform vec3 uDiskNorm[3];
uniform float uSpinDir[3];

uniform int uNBurst;
uniform vec3 uBurst[4];
uniform float uBurstAge[4];
uniform float uBurstAmp[4];
uniform float uCVis;

const float PI = 3.14159265359;

vec2 dirToUv(vec3 d) {
    float u = atan(d.y, d.x) / (2.0 * PI) + 0.5;
    float v = 1.0 - acos(clamp(d.z, -1.0, 1.0)) / PI;
    return vec2(u, v);
}

float linearEyeZ(float zBuf) {
    float zNdc = zBuf * 2.0 - 1.0;
    return (2.0 * uNear * uFar) / max(uFar + uNear - zNdc * (uFar - uNear), 1e-5);
}

// Exakte Schwarzschild-Nullgeodäten-Beschleunigung in kartesischen Koordinaten:
// d^2r / dlambda^2 = -3/2 * Sum_i [ r_{s,i} * |d_i x v|^2 / |d_i|^5 * d_i ]
vec3 geodesicAccel(vec3 p, vec3 v) {
    vec3 acc = vec3(0.0);
    for (int i = 0; i < 3; i++) {
        if (i >= uNBH) break;
        vec3 d = p - uBHPos[i];
        float r2 = dot(d, d);
        float r = sqrt(max(r2, 1e-8));
        float dv = dot(d, v);
        float h2 = max(r2 - dv * dv, 0.0); // |d x v|^2 (|v| == 1)
        float invR5 = 1.0 / max(r2 * r2 * r, 1e-6);
        acc -= (1.5 * uBHRs[i] * h2 * invR5) * d;
    }
    return acc;
}

vec3 blackbody(float temp) {
    float t = clamp(temp, 0.0, 1.8);
    vec3 c1 = vec3(0.58, 0.08, 0.02);   // tiefes Glut-Rot
    vec3 c2 = vec3(1.00, 0.38, 0.10);   // feuriges Orange-Amber
    vec3 c3 = vec3(1.00, 0.74, 0.48);   // warmes Pfirsich-Gold
    vec3 c4 = vec3(1.00, 0.95, 0.88);   // gleissendes Weiss-Gold
    vec3 c5 = vec3(0.92, 0.96, 1.00);   // heisses Blau-Weiss
    vec3 col = mix(c1, c2, smoothstep(0.0, 0.32, t));
    col = mix(col, c3, smoothstep(0.28, 0.70, t));
    col = mix(col, c4, smoothstep(0.65, 1.15, t));
    col = mix(col, c5, smoothstep(1.12, 1.75, t));
    return col;
}

// ACES-Filmic HDR Tone-Mapping: verhindert hartes Clipping, laesst helle
// Plasmakerne gleissend weiss-gold mit warmem Pfirsich-/Glut-Rand leuchten.
vec3 acesToneMap(vec3 x) {
    return clamp((x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14), 0.0, 1.0);
}

// Volumetrische Shakura-Sunyaev-Akkretionsscheibe mit endlicher Dicke H(r):
// erzeugt bei flachem Blickwinkel die helle horizontale Vorderbruecke vor dem
// Schatten, den riesigen oberen/unteren Luminet-Rueckseitenbogen und den
// messerscharfen relativistischen Photonenring direkt aus der Geodaete!
void sampleVolumetricDisk(int idx, vec3 pMid, vec3 rayDir, float stepLen,
                          inout vec3 accCol, inout float trans) {
    vec3 rel = pMid - uBHPos[idx];
    float rs = uBHRs[idx];
    float z = dot(rel, uDiskNorm[idx]);
    vec3 proj = rel - z * uDiskNorm[idx];
    float r = length(proj);
    float rIn = 2.35 * rs;
    float rOut = 15.8 * rs;
    if (r < 1.80 * rs || r > rOut) return;

    // Physikalisch leicht aufgeweitete Scheibendicke H(r)
    float H = (0.14 + 0.026 * max(r / rs - 2.35, 0.0)) * rs;
    if (abs(z) > 3.2 * H) return;

    float vProf = exp(-0.5 * (z / H) * (z / H));
    float rNorm = clamp((r - rIn) / (rOut - rIn), 0.0, 1.0);
    float innerFade = smoothstep(1.85 * rs, 2.55 * rs, r);
    float outerFade = pow(1.0 - rNorm, 1.55);
    float radProf = innerFade * outerFade;
    if (radProf < 1e-4) return;

    float lx = dot(proj, uDiskRight[idx]);
    float ly = dot(proj, uDiskFwd[idx]);
    float ang = atan(ly, lx);

    // Feine, langgezogene Kepler-Spiralfilamente (Omega ~ r^(-3/2))
    float omega = 2.2 * pow(rIn / max(r, rIn), 1.5);
    float spin = uSpinDir[idx];
    float ph = ang - spin * (uTime + 1.7 * float(idx)) * omega;
    float lr = log(max(r / rs, 1.0));
    float f1 = sin(2.0 * ph + 13.0 * lr);
    float f2 = sin(5.0 * ph + 25.0 * lr + 1.1);
    float f3 = sin(9.0 * ph - 36.0 * lr + 2.3);
    float f4 = sin(16.0 * ph + 52.0 * lr - 0.7);
    float rings = 0.68 + 0.24 * sin(20.0 * lr + 1.4 * f1);
    float fil = clamp(rings * (0.76 + 0.15 * f1 + 0.10 * f2 + 0.07 * f3 + 0.04 * f4), 0.22, 1.45);

    // Relativistisches Doppler-Beaming (HDR-kalibriert: deutliche Asymmetrie,
    // aber auch die wegbewegende Seite leuchtet warm-feurig statt schwarz)
    vec3 tangent = normalize(-sin(ang) * uDiskRight[idx] + cos(ang) * uDiskFwd[idx]) * spin;
    float beta = clamp(0.30 * sqrt(rIn / max(r, rIn)), 0.0, 0.38);
    float gamma = inversesqrt(max(1.0 - beta * beta, 0.35));
    float betaLos = clamp(beta * dot(tangent, -rayDir), -0.40, 0.40);
    float gravShift = sqrt(max(1.0 - 0.70 * rs / max(r, 1.25 * rs), 0.28));
    float D = gravShift / (gamma * (1.0 - betaLos));
    float beam = pow(D, 2.2);

    // Temperaturprofil + innerer heisser Glanzkern
    float temp = mix(1.42, 0.24, pow(rNorm, 0.58)) * (0.85 + 0.24 * fil);
    float innerBoost = 1.0 + 1.35 * exp(-pow((r - 2.75 * rs) / (0.85 * rs), 2.0));

    float density = vProf * radProf * fil * (1.25 / rs);
    float dTau = density * stepLen;
    float alphaStep = 1.0 - exp(-dTau * 0.95);
    vec3 emit = blackbody(temp * pow(D, 0.50)) * beam * innerBoost * (2.45 * dTau);

    accCol += trans * emit;
    trans *= (1.0 - alphaStep * 0.62);
}

void main() {
    vec2 ndc = vUv * 2.0 - 1.0;
    vec3 d0 = normalize(uFwd + ndc.x * uTanHalfFovX * uRight + ndc.y * uTanHalfFovY * uUp);

    // Unverformtes Overlay (3D-Gitter + Bahnen + Vorausbahn + Wellenfronten) + echte Tiefe
    vec4 ov = texture2D(uOverlayColor, vUv);
    float zBuf = texture2D(uOverlayDepth, vUv).r;
    float ovDist = (zBuf < 0.99999) ? (linearEyeZ(zBuf) / max(dot(d0, uFwd), 1e-4)) : 1e9;

    vec3 p = uEye;
    vec3 v = d0;
    vec3 accCol = vec3(0.0);
    float trans = 1.0;
    bool captured = false;
    bool frontOvDone = false;
    float tTravel = 0.0;
    float minBHDistCam = 1e9;
    float minClosestRatio = 1e9;
    float minEatingRatio = 1e9;

    for (int i = 0; i < 3; i++) {
        if (i >= uNBH) break;
        minBHDistCam = min(minBHDistCam, length(uBHPos[i] - uEye));
    }

    // Echte 3D-Nullgeodaeten-Integration durch das Gravitationsfeld aller 3 BHs
    for (int step = 0; step < 160; step++) {
        float minR = 1e9;
        float minRs = 0.5;
        bool allEscaping = true;
        for (int i = 0; i < 3; i++) {
            if (i >= uNBH) break;
            vec3 d = p - uBHPos[i];
            float r = length(d);
            if (r < minR) { minR = r; minRs = uBHRs[i]; }
            if (r < uEscapeR || dot(d, v) < 0.0) allEscaping = false;
        }
        if (allEscaping && tTravel > max(25.0, uEscapeR * 0.25)) break;

        // Feinere Schrittweite nahe der Photonsphaere (r < 6 r_s) -> messerscharfer Photonenring!
        float stepFrac = (minR < 6.0 * minRs) ? 0.085 : 0.16;
        float h = clamp(stepFrac * minR, 0.025 * minRs, uMaxStep);

        // Velocity-Verlet Geodaetenschritt
        vec3 a0 = geodesicAccel(p, v);
        vec3 pNew = p + v * h + (0.5 * h * h) * a0;
        vec3 vMid = normalize(v + a0 * h);
        vec3 a1 = geodesicAccel(pNew, vMid);
        vec3 vNew = normalize(v + (0.5 * h) * (a0 + a1));
        vec3 pMid = 0.5 * (p + pNew);

        // Vordergrund-Overlay (premultiplied FBO-Alpha!) an exakter 3D-Tiefe einkompositen
        if (!frontOvDone && ov.a > 0.002 && ovDist < minBHDistCam * 1.02 && (tTravel + h) >= ovDist) {
            accCol += trans * ov.rgb;
            trans *= (1.0 - ov.a);
            frontOvDone = true;
        }

        // Volumetrische Akkretionsscheiben + Ereignishorizonte aller 3 BHs
        for (int i = 0; i < 3; i++) {
            if (i >= uNBH) break;
            vec3 rel0 = p - uBHPos[i];
            vec3 rel1 = pNew - uBHPos[i];

            if (uBHEat[i] > 0.5) {
                sampleVolumetricDisk(i, pMid, v, h, accCol, trans);
            }

            // Ereignishorizont-Einfang (naechster Punkt auf Segment p -> pNew)
            vec3 seg = rel1 - rel0;
            float segLen2 = dot(seg, seg);
            float tSeg = (segLen2 > 1e-8) ? clamp(-dot(rel0, seg) / segLen2, 0.0, 1.0) : 0.0;
            float rSeg = length(rel0 + tSeg * seg);
            float ratio = rSeg / max(uBHRs[i], 1e-4);
            minClosestRatio = min(minClosestRatio, ratio);
            if (uBHEat[i] > 0.5) {
                minEatingRatio = min(minEatingRatio, ratio);
            }
            if (rSeg <= 1.04 * uBHRs[i]) {
                captured = true;
                break;
            }
        }

        if (captured || trans < 0.01) break;
        p = pNew;
        v = vNew;
        tTravel += h;
        if (tTravel > uMaxTravel) break;
    }

    // Messerscharfer relativistischer Photonenring (n>=1 Umlaeufe an r = 1.5 r_s) bei akkretierenden BHs
    if (!captured && minEatingRatio < 2.2) {
        float phSharp = exp(-pow((minEatingRatio - 1.51) / 0.055, 2.0));
        float phGlow  = 0.35 * exp(-pow((minEatingRatio - 1.58) / 0.22, 2.0));
        vec3 phCol = vec3(1.0, 0.88, 0.72) * (1.85 * phSharp) + vec3(1.0, 0.58, 0.28) * phGlow;
        accCol += trans * phCol;
    }

    if (!captured) {
        // Spin-2-Gravitationswellen-Scherung bei Merger-Bursts
        for (int j = 0; j < 4; j++) {
            if (j >= uNBurst) break;
            vec3 toSrc = uBurst[j] - uEye;
            float distSrc = max(length(toSrc), 1e-3);
            vec3 o = toSrc / distSrc;
            float cosG = clamp(dot(v, o), -1.0, 1.0);
            float gamma = acos(cosG);
            float front = (uCVis * uBurstAge[j]) / distSrc;
            float env = exp(-pow((gamma - front) / 0.11, 2.0));
            if (env > 1e-3 && gamma > 1e-4) {
                vec3 tR = v - o * cosG;
                float trLen = length(tR);
                if (trLen > 1e-6) {
                    tR /= trLen;
                    vec3 ref = abs(o.z) < 0.9 ? vec3(0.0, 0.0, 1.0) : vec3(1.0, 0.0, 0.0);
                    vec3 b1 = normalize(cross(ref, o));
                    vec3 b2 = cross(o, b1);
                    float phi = atan(dot(tR, b2), dot(tR, b1));
                    vec3 tPhi = normalize(cross(o, tR));
                    float wave = uBurstAmp[j] * env * sin(42.0 * (gamma - front));
                    v = normalize(v + wave * (cos(2.0 * phi) * tR - sin(2.0 * phi) * tPhi));
                }
            }
        }

        // Hintergrundhimmel (4096x2048 Milchstrasse) in exakter abgelenkter Richtung v!
        vec3 bgCol = (uShowStars > 0.5) ? (texture2D(uSky, dirToUv(v)).rgb * 1.32) : vec3(0.008, 0.008, 0.02);

        // Subtile gravitative Verstaerkung direkt an der Photonsphaere (r ~ 1.5 r_s)
        float photonEdge = exp(-pow((minClosestRatio - 1.52) / 0.14, 2.0));
        bgCol *= (1.0 + 0.45 * photonEdge);

        // Linsung des 3D-Hintergrund-Overlays (3D-Gitter & Bahnen HINTER dem Schwarzen Loch!)
        if (!frontOvDone) {
            float bendAng = acos(clamp(dot(d0, v), -1.0, 1.0));
            // Halbe Ablenkung fuer endliche Szenentiefe hinter dem BH -> sauber gebogene Gitter/Bahnen
            vec3 vOv = normalize(mix(d0, v, 0.55));
            float vz = dot(vOv, uFwd);
            bool sampledLensed = false;
            if (bendAng > 0.004 && vz > 0.08) {
                vec2 ndcB = vec2(dot(vOv, uRight) / (vz * uTanHalfFovX),
                                 dot(vOv, uUp)    / (vz * uTanHalfFovY));
                vec2 uvB = ndcB * 0.5 + 0.5;
                if (uvB.x >= 0.0 && uvB.x <= 1.0 && uvB.y >= 0.0 && uvB.y <= 1.0) {
                    vec4 ovB = texture2D(uOverlayColor, uvB);
                    float zB = texture2D(uOverlayDepth, uvB).r;
                    if (ovB.a > 0.002 && zB < 0.99999) {
                        float distB = linearEyeZ(zB) / max(vz, 1e-4);
                        if (distB > minBHDistCam * 0.85) {
                            bgCol = bgCol * (1.0 - ovB.a) + ovB.rgb;
                            sampledLensed = true;
                        }
                    }
                }
            }
            if (!sampledLensed && ov.a > 0.002) {
                bgCol = bgCol * (1.0 - ov.a) + ov.rgb;
            }
        }
        accCol += trans * bgCol;
    } else if (!frontOvDone && ov.a > 0.002 && ovDist < tTravel) {
        // Vordergrund-Linie vor dem schwarzen Schatten (premultiplied)
        accCol += trans * ov.rgb;
    }

    gl_FragColor = vec4(acesToneMap(accCol), 1.0);
}
"""


def _compile_program(vs_src: str, fs_src: str) -> int:
    def _compile(typ, src):
        sh = glCreateShader(typ)
        glShaderSource(sh, src)
        glCompileShader(sh)
        if not glGetShaderiv(sh, GL_COMPILE_STATUS):
            raise RuntimeError(glGetShaderInfoLog(sh).decode())
        return sh

    prog = glCreateProgram()
    glBindAttribLocation(prog, 0, "aPos")
    vs = _compile(GL_VERTEX_SHADER, vs_src)
    fs = _compile(GL_FRAGMENT_SHADER, fs_src)
    glAttachShader(prog, vs)
    glAttachShader(prog, fs)
    glLinkProgram(prog)
    glDeleteShader(vs)
    glDeleteShader(fs)
    if not glGetProgramiv(prog, GL_LINK_STATUS):
        raise RuntimeError(glGetProgramInfoLog(prog).decode())
    return prog


def compute_fit_all(bodies, exaggeration: float = 1.0,
                    fov_deg: float = FOV_DEG, aspect: float = 1.2,
                    margin: float = 1.28):
    """Berechnet (target, dist), sodass alle BHs sauber ins Kamerabild passen
    — unabhaengig davon, ob sie 10 oder 100.000 Szeneneinheiten auseinanderliegen."""
    if not bodies:
        return np.zeros(3, dtype=float), 54.0
    pts = np.array([b.pos for b in bodies], dtype=float)
    p_min = np.min(pts, axis=0)
    p_max = np.max(pts, axis=0)
    center = 0.5 * (p_min + p_max)
    max_r = 0.0
    for b in bodies:
        rv = visual_radius(b.mass, exaggeration)
        d = float(np.linalg.norm(b.pos - center)) + 2.6 * rv
        if d > max_r:
            max_r = d
    half_y = math.radians(fov_deg) * 0.5
    half_x = math.atan(max(aspect, 0.2) * math.tan(half_y))
    half_min = max(min(half_x, half_y), 0.1)
    dist = max(14.0, (max_r / math.sin(half_min)) * margin)
    return center, float(dist)


class SceneWidget(QOpenGLWindow):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.bodies, self.trails, self.preview_paths = [], [], []
        self.yaw, self.pitch, self.dist = -0.82, 0.26, 50.0
        self.target = np.zeros(3, dtype=float)
        self.focus_idx = -1
        self.drag = None
        self.last = (0.0, 0.0)
        self.show_trails = True
        self.show_preview = True
        self.show_stars = True
        self.show_waves = True
        self.show_grid = True
        self.waves = WaveField()
        self.exaggeration = 1.0
        self.sim_time = 0.0
        self.stars_pos, self.stars_col, self.stars_sz = generate_starfield()
        self._gr_prog = None
        self._sky_tex = None
        self._sky_ok = False
        self._fbo = None
        self._ov_color = None
        self._ov_depth = None
        self._fbo_size = (0, 0)
        self.on_frame = None
        self.on_key_action = None
        self._last_t = None

    def eye(self):
        cp = math.cos(self.pitch)
        return self.target + self.dist * np.array([
            cp * math.cos(self.yaw),
            cp * math.sin(self.yaw),
            math.sin(self.pitch),
        ], dtype=float)

    def camera_basis(self):
        eye = self.eye()
        fwd = self.target - eye
        fwd /= max(float(np.linalg.norm(fwd)), 1e-9)
        right = np.cross(fwd, np.array([0.0, 0.0, 1.0]))
        rn = float(np.linalg.norm(right))
        if rn < 1e-6:
            right = np.array([-math.sin(self.yaw), math.cos(self.yaw), 0.0])
        else:
            right /= rn
        up = np.cross(right, fwd)
        up /= max(float(np.linalg.norm(up)), 1e-9)
        return eye, right, up, fwd

    def mousePressEvent(self, e):
        self.drag = "orbit" if e.button() == Qt.MouseButton.LeftButton else "pan"
        self.last = (e.position().x(), e.position().y())

    def mouseReleaseEvent(self, e):
        self.drag = None

    def mouseMoveEvent(self, e):
        dx = e.position().x() - self.last[0]
        dy = e.position().y() - self.last[1]
        self.last = (e.position().x(), e.position().y())
        if self.drag == "orbit":
            self.yaw -= dx * 0.008
            self.pitch = max(-1.54, min(1.54, self.pitch + dy * 0.008))
        elif self.drag == "pan":
            self.focus_idx = -1
            _, right, up, _ = self.camera_basis()
            s = self.dist * 0.0014
            self.target += (-dx * s * right + dy * s * up)
        self.update()

    def wheelEvent(self, e):
        self.dist = max(3.0, min(1e6, self.dist * (0.9 if e.angleDelta().y() > 0 else 1.1)))
        self.update()

    def fit_all(self):
        """Passt Kamera-Ziel und Abstand dynamisch auf alle aktiven BHs an."""
        aspect = self.width() / max(self.height(), 1)
        self.target, self.dist = compute_fit_all(
            self.bodies, self.exaggeration, FOV_DEG, aspect
        )
        self.focus_idx = -1
        self.update()

    def handle_key(self, key: int) -> bool:
        if key == Qt.Key.Key_1:
            self.yaw, self.pitch = -math.pi / 2.0, 0.0
        elif key == Qt.Key.Key_2:
            self.yaw, self.pitch = -math.pi / 2.0, 1.54
        elif key == Qt.Key.Key_3:
            self.yaw, self.pitch = 0.0, 0.0
        elif key in (Qt.Key.Key_A, Qt.Key.Key_Home):
            self.fit_all()
            return True
        elif key == Qt.Key.Key_F and self.bodies:
            self.focus_idx = (self.focus_idx + 1) if self.focus_idx + 1 < len(self.bodies) else -1
            if self.focus_idx >= 0:
                b = self.bodies[self.focus_idx]
                self.target = b.pos.copy()
                self.dist = max(10.0, 8.5 * visual_radius(b.mass, self.exaggeration))
            else:
                self.fit_all()
                return True
        elif key == Qt.Key.Key_Space and self.on_key_action is not None:
            self.on_key_action("toggle")
        elif key == Qt.Key.Key_R and self.on_key_action is not None:
            self.on_key_action("reset")
        else:
            return False
        self.update()
        return True

    def keyPressEvent(self, e):
        if not self.handle_key(e.key()):
            super().keyPressEvent(e)

    # ---- OpenGL & FBO ----
    def initializeGL(self):
        glClearColor(0.0, 0.0, 0.0, 0.0)
        glEnable(GL_DEPTH_TEST)
        glEnable(GL_POINT_SMOOTH)
        try:
            self._gr_prog = _compile_program(GR_VS, GR_FS)
            tex = glGenTextures(1)
            glBindTexture(GL_TEXTURE_2D, tex)
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR)
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR)
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_REPEAT)
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE)
            img = load_sky_texture()[::-1].copy()
            glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB, img.shape[1], img.shape[0],
                         0, GL_RGB, GL_UNSIGNED_BYTE, img)
            self._sky_tex = tex
            self._sky_ok = True
        except Exception as ex:
            print("GR-Geodäten-Shader nicht verfügbar, Fallback:", ex)
            self._sky_ok = False

    def _ensure_fbo(self, w: int, h: int):
        w, h = max(w, 1), max(h, 1)
        if self._fbo is not None and self._fbo_size == (w, h):
            return
        if self._fbo is None:
            self._fbo = glGenFramebuffers(1)
            self._ov_color = glGenTextures(1)
            self._ov_depth = glGenTextures(1)

        glBindTexture(GL_TEXTURE_2D, self._ov_color)
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR)
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR)
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE)
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE)
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, None)

        glBindTexture(GL_TEXTURE_2D, self._ov_depth)
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST)
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST)
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE)
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE)
        glTexImage2D(GL_TEXTURE_2D, 0, GL_DEPTH_COMPONENT24, w, h, 0,
                     GL_DEPTH_COMPONENT, GL_FLOAT, None)

        glBindFramebuffer(GL_FRAMEBUFFER, self._fbo)
        glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, self._ov_color, 0)
        glFramebufferTexture2D(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, self._ov_depth, 0)
        status = glCheckFramebufferStatus(GL_FRAMEBUFFER)
        glBindFramebuffer(GL_FRAMEBUFFER, self.defaultFramebufferObject())
        if status != GL_FRAMEBUFFER_COMPLETE:
            raise RuntimeError(f"FBO unvollständig: {hex(status)}")
        self._fbo_size = (w, h)

    def resizeGL(self, w: int, h: int):
        dpr = self.devicePixelRatio()
        pw, ph = max(int(round(w * dpr)), 1), max(int(round(h * dpr)), 1)
        glViewport(0, 0, pw, ph)
        glMatrixMode(GL_PROJECTION)
        glLoadIdentity()
        gluPerspective(FOV_DEG, pw / max(ph, 1), NEAR_PLANE, FAR_PLANE)

    def _draw_grid(self):
        """Echtes 3D-Raumgitter mit Fixpunkt-Zentrierung auf jedem BH + 3D-Spin-2-GW."""
        deformed, strain = deform_3d_grid(GRID3D_PTS, self.bodies)

        if self.show_waves:
            # Echte lokale 3D-Gezeitenverzerrung (rein geometrisch, ohne kuenstliche blaue Ringe/Faerbung)
            axis_smooth = (1.0 - np.exp(-((GRID3D_PTS[:, 0] ** 2 + GRID3D_PTS[:, 1] ** 2) / 144.0))).astype(np.float32)
            q_plus, q_cross = self.waves.retarded_grid_ripple(GRID3D_R, GRID3D_PHI, amplitude=0.72, wavelength=16.0)
            qp = q_plus * axis_smooth
            qc = q_cross * axis_smooth
            gw_disp = (
                (0.75 * qp)[:, None] * GRID3D_ER
                - (0.45 * qp)[:, None] * GRID3D_ETH
                + (0.45 * qc)[:, None] * GRID3D_EPH
            )
            deformed = deformed + gw_disp

        r_c = np.clip(0.18 + 0.82 * (strain ** 2.2), 0.0, 1.0)
        g_c = np.clip(0.48 + 0.36 * (strain ** 1.1), 0.0, 1.0)
        b_c = np.clip(0.96 - 0.72 * (strain ** 1.6), 0.0, 1.0)
        a_c = np.clip((0.16 + 0.48 * (strain ** 1.2)) * GRID3D_FADE, 0.0, 0.70)

        cols = np.stack([r_c, g_c, b_c, a_c], axis=-1).astype(np.float32)
        verts = np.ascontiguousarray(deformed[GRID3D_LINE_IDX], dtype=np.float32)
        vcols = np.ascontiguousarray(cols[GRID3D_LINE_IDX], dtype=np.float32)

        glDisable(GL_LIGHTING)
        glEnable(GL_BLEND)
        glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
        glLineWidth(1.1)
        glEnableClientState(GL_VERTEX_ARRAY)
        glEnableClientState(GL_COLOR_ARRAY)
        glVertexPointer(3, GL_FLOAT, 0, _ptr(verts))
        glColorPointer(4, GL_FLOAT, 0, _ptr(vcols))
        glDrawArrays(GL_LINES, 0, len(verts))
        glDisableClientState(GL_VERTEX_ARRAY)
        glDisableClientState(GL_COLOR_ARRAY)
        glDisable(GL_BLEND)

    def _draw_trails_and_preview(self):
        """Leuchtende 3D-Bahnen (Spur) + gestrichelte 3D-Vorausbahnen."""
        glDisable(GL_LIGHTING)
        glEnable(GL_BLEND)
        glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)

        # 1. Zurueckgelegte Bahnspur (kraeftig & klar lesbar)
        if self.show_trails:
            glLineWidth(2.6)
            for i, tr in enumerate(self.trails):
                if len(tr) < 2:
                    continue
                rc, gc, bc = TRAIL_COLORS[i % len(TRAIL_COLORS)]
                pts = np.asarray(tr, dtype=np.float32)
                n_pts = len(pts)
                alphas = np.linspace(0.22, 0.98, n_pts, dtype=np.float32)
                cols = np.empty((n_pts, 4), dtype=np.float32)
                cols[:, 0] = rc; cols[:, 1] = gc; cols[:, 2] = bc; cols[:, 3] = alphas
                glEnableClientState(GL_VERTEX_ARRAY)
                glEnableClientState(GL_COLOR_ARRAY)
                glVertexPointer(3, GL_FLOAT, 0, _ptr(pts))
                glColorPointer(4, GL_FLOAT, 0, _ptr(cols))
                glDrawArrays(GL_LINE_STRIP, 0, n_pts)
                glDisableClientState(GL_VERTEX_ARRAY)
                glDisableClientState(GL_COLOR_ARRAY)

        # 2. Vorausberechnete 3D-Bahnen (gestrichelt via GL_LINES-Paare)
        if self.show_preview and self.preview_paths:
            glLineWidth(1.8)
            for i, path in enumerate(self.preview_paths):
                if len(path) < 4:
                    continue
                rc, gc, bc = TRAIL_COLORS[i % len(TRAIL_COLORS)]
                # Jedes 2. Segment zeichnen -> saubere gestrichelte 3D-Linie
                n_seg = (len(path) - 1) // 2
                if n_seg < 1:
                    continue
                seg_pts = np.empty((2 * n_seg, 3), dtype=np.float32)
                seg_pts[0::2] = path[0:2 * n_seg:2]
                seg_pts[1::2] = path[1:2 * n_seg:2]
                alphas = np.linspace(0.85, 0.14, 2 * n_seg, dtype=np.float32)
                cols = np.empty((2 * n_seg, 4), dtype=np.float32)
                cols[:, 0] = rc; cols[:, 1] = gc; cols[:, 2] = bc; cols[:, 3] = alphas
                glEnableClientState(GL_VERTEX_ARRAY)
                glEnableClientState(GL_COLOR_ARRAY)
                glVertexPointer(3, GL_FLOAT, 0, _ptr(seg_pts))
                glColorPointer(4, GL_FLOAT, 0, _ptr(cols))
                glDrawArrays(GL_LINES, 0, 2 * n_seg)
                glDisableClientState(GL_VERTEX_ARRAY)
                glDisableClientState(GL_COLOR_ARRAY)

        glDisable(GL_BLEND)

    def _clip_planes(self):
        near_p = max(NEAR_PLANE, self.dist * 0.0005)
        far_p = max(FAR_PLANE, self.dist * 10.0)
        return near_p, far_p

    def _draw_gr_pass(self, pw: int, ph: int, eye, right, up, fwd, near_p: float, far_p: float):
        glBindFramebuffer(GL_FRAMEBUFFER, self.defaultFramebufferObject())
        glViewport(0, 0, pw, ph)
        glDisable(GL_DEPTH_TEST)
        glDisable(GL_LIGHTING)
        glUseProgram(self._gr_prog)

        aspect = pw / max(ph, 1)
        tan_y = math.tan(math.radians(FOV_DEG) * 0.5)
        tan_x = tan_y * aspect
        max_bh_dist = max([float(np.linalg.norm(b.pos - eye)) for b in self.bodies], default=self.dist)
        max_travel = max(900.0, max_bh_dist * 3.0, self.dist * 4.5)
        max_step = max(9.0, max_travel / 75.0)
        escape_r = max(95.0, self.dist * 1.2)

        glUniform3fv(glGetUniformLocation(self._gr_prog, "uEye"), 1, eye.astype(np.float32))
        glUniform3fv(glGetUniformLocation(self._gr_prog, "uRight"), 1, right.astype(np.float32))
        glUniform3fv(glGetUniformLocation(self._gr_prog, "uUp"), 1, up.astype(np.float32))
        glUniform3fv(glGetUniformLocation(self._gr_prog, "uFwd"), 1, fwd.astype(np.float32))
        glUniform1f(glGetUniformLocation(self._gr_prog, "uTanHalfFovX"), float(tan_x))
        glUniform1f(glGetUniformLocation(self._gr_prog, "uTanHalfFovY"), float(tan_y))
        glUniform1f(glGetUniformLocation(self._gr_prog, "uNear"), float(near_p))
        glUniform1f(glGetUniformLocation(self._gr_prog, "uFar"), float(far_p))
        glUniform1f(glGetUniformLocation(self._gr_prog, "uMaxStep"), float(max_step))
        glUniform1f(glGetUniformLocation(self._gr_prog, "uMaxTravel"), float(max_travel))
        glUniform1f(glGetUniformLocation(self._gr_prog, "uEscapeR"), float(escape_r))
        glUniform1f(glGetUniformLocation(self._gr_prog, "uTime"), float(self.sim_time))
        glUniform1f(glGetUniformLocation(self._gr_prog, "uShowStars"), 1.0 if self.show_stars else 0.0)

        n = min(len(self.bodies), 3)
        glUniform1i(glGetUniformLocation(self._gr_prog, "uNBH"), n)
        bh_pos = np.zeros((3, 3), np.float32)
        bh_rs = np.full(3, 0.2, np.float32)
        bh_eat = np.zeros(3, np.float32)
        d_right = np.zeros((3, 3), np.float32)
        d_fwd = np.zeros((3, 3), np.float32)
        d_norm = np.zeros((3, 3), np.float32)
        spin_dir = np.ones(3, np.float32)

        for i, b in enumerate(self.bodies[:3]):
            rv = visual_radius(b.mass, self.exaggeration)
            bh_pos[i] = b.pos
            # b_crit = 2.598 r_s -> scheinbarer Schattenradius ist exakt rv!
            bh_rs[i] = max(rv / SHADOW_RATIO, 0.04)
            bh_eat[i] = 1.0 if b.eating else 0.0
            tilt = math.radians(8.0 + 5.0 * i)
            az = 0.7 * i
            ct, st = math.cos(tilt), math.sin(tilt)
            ca, sa = math.cos(az), math.sin(az)
            dn = np.array([st * sa, -st * ca, ct], dtype=np.float32)
            dr = np.array([ca, sa, 0.0], dtype=np.float32)
            df = np.cross(dn, dr).astype(np.float32)
            d_right[i] = dr; d_fwd[i] = df; d_norm[i] = dn
            spin_dir[i] = 1.0 if (i % 2 == 0) else -1.0

        glUniform3fv(glGetUniformLocation(self._gr_prog, "uBHPos[0]"), 3, bh_pos)
        glUniform1fv(glGetUniformLocation(self._gr_prog, "uBHRs[0]"), 3, bh_rs)
        glUniform1fv(glGetUniformLocation(self._gr_prog, "uBHEat[0]"), 3, bh_eat)
        glUniform3fv(glGetUniformLocation(self._gr_prog, "uDiskRight[0]"), 3, d_right)
        glUniform3fv(glGetUniformLocation(self._gr_prog, "uDiskFwd[0]"), 3, d_fwd)
        glUniform3fv(glGetUniformLocation(self._gr_prog, "uDiskNorm[0]"), 3, d_norm)
        glUniform1fv(glGetUniformLocation(self._gr_prog, "uSpinDir[0]"), 3, spin_dir)

        bursts = self.waves.active_bursts() if self.show_waves else []
        bpos = np.zeros((4, 3), np.float32)
        bage = np.zeros(4, np.float32)
        bamp = np.zeros(4, np.float32)
        for k, (p, age, amp) in enumerate(bursts):
            bpos[k] = p; bage[k] = age; bamp[k] = amp
        glUniform3fv(glGetUniformLocation(self._gr_prog, "uBurst[0]"), 4, bpos)
        glUniform1fv(glGetUniformLocation(self._gr_prog, "uBurstAge[0]"), 4, bage)
        glUniform1fv(glGetUniformLocation(self._gr_prog, "uBurstAmp[0]"), 4, bamp)
        glUniform1i(glGetUniformLocation(self._gr_prog, "uNBurst"), len(bursts))
        glUniform1f(glGetUniformLocation(self._gr_prog, "uCVis"), float(C_VIS))

        glActiveTexture(GL_TEXTURE0)
        glBindTexture(GL_TEXTURE_2D, self._sky_tex)
        glUniform1i(glGetUniformLocation(self._gr_prog, "uSky"), 0)

        glActiveTexture(GL_TEXTURE1)
        glBindTexture(GL_TEXTURE_2D, self._ov_color)
        glUniform1i(glGetUniformLocation(self._gr_prog, "uOverlayColor"), 1)

        glActiveTexture(GL_TEXTURE2)
        glBindTexture(GL_TEXTURE_2D, self._ov_depth)
        glUniform1i(glGetUniformLocation(self._gr_prog, "uOverlayDepth"), 2)

        glEnableVertexAttribArray(0)
        glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 0, _ptr(QUAD_VX))
        glDrawArrays(GL_TRIANGLES, 0, 6)
        glDisableVertexAttribArray(0)

        glActiveTexture(GL_TEXTURE0)
        glUseProgram(0)
        glEnable(GL_DEPTH_TEST)

    def paintGL(self):
        now = _time.perf_counter()
        if self._last_t is not None and self.on_frame is not None:
            self.on_frame(min(now - self._last_t, 0.25))
        self._last_t = now

        dpr = self.devicePixelRatio()
        pw = max(int(round(self.width() * dpr)), 1)
        ph = max(int(round(self.height() * dpr)), 1)
        eye, right, up, fwd = self.camera_basis()

        if self._sky_ok:
            near_p, far_p = self._clip_planes()
            self._ensure_fbo(pw, ph)
            # Pass 1: 3D-Overlay (3D-Raumgitter + Bahnen + Vorausbahn + GW-Ringe) in FBO
            glBindFramebuffer(GL_FRAMEBUFFER, self._fbo)
            glViewport(0, 0, pw, ph)
            glClearColor(0.0, 0.0, 0.0, 0.0)
            glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT)
            glEnable(GL_DEPTH_TEST)
            glDepthMask(GL_TRUE)
            glMatrixMode(GL_PROJECTION)
            glLoadIdentity()
            gluPerspective(FOV_DEG, pw / max(ph, 1), near_p, far_p)
            glMatrixMode(GL_MODELVIEW)
            glLoadIdentity()
            gluLookAt(*eye, *self.target, *up)

            if self.show_grid:
                self._draw_grid()
            if self.show_trails or self.show_preview:
                self._draw_trails_and_preview()

            # Pass 2: Exakter 3-BH-Schwarzschild-Geodaeten-Raymarcher + Overlay-Linsung
            self._draw_gr_pass(pw, ph, eye, right, up, fwd, near_p, far_p)
        else:
            # Einfacher Fallback ohne Shader
            glClearColor(0.01, 0.01, 0.025, 1.0)
            glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT)
            glMatrixMode(GL_MODELVIEW)
            glLoadIdentity()
            gluLookAt(*eye, *self.target, *up)
            if self.show_grid:
                self._draw_grid()
            if self.show_trails or self.show_preview:
                self._draw_trails_and_preview()

        self.update()


class WavePlot(QWidget):
    """Strain-Zeitreihe h+/h_x als 2D-Plot (nur Anzeige)."""

    def __init__(self):
        super().__init__()
        self.history = []
        self.setMinimumHeight(74)

    def paintEvent(self, e):
        p = QPainter(self)
        w, h = self.width(), self.height()
        p.fillRect(0, 0, w, h, QColor(8, 10, 14))
        p.setPen(QColor(55, 65, 85))
        p.drawLine(0, h // 2, w, h // 2)
        if len(self.history) < 2:
            return
        mx = max(1e-12, max(max(abs(a), abs(b)) for a, b in self.history))
        n = max(len(self.history) - 1, 1)
        for k, col in [(0, QColor(0, 210, 255)), (1, QColor(255, 60, 210))]:
            p.setPen(QPen(col, 1.5))
            p.drawPolyline([
                QPointF(i / n * w, h / 2 - self.history[i][k] / mx * (h / 2 - 4))
                for i in range(len(self.history))
            ])


def pairwise_distances(bodies):
    """Paarabstaende (d12, d23, d13); fehlende Paare nach Verschmelzung -> None."""
    n = len(bodies)
    d12 = float(np.linalg.norm(bodies[0].pos - bodies[1].pos)) if n >= 2 else None
    d23 = float(np.linalg.norm(bodies[1].pos - bodies[2].pos)) if n >= 3 else None
    d13 = float(np.linalg.norm(bodies[0].pos - bodies[2].pos)) if n >= 3 else None
    return (d12, d23, d13)


class DistancePlot(QWidget):
    """Zeitreihe der drei paarweisen BH-Abstaende d(1-2), d(2-3), d(1-3)."""

    SERIES = [
        (0, "1-2", QColor(50, 225, 255)),   # Cyan
        (1, "2-3", QColor(255, 198, 56)),   # Gold
        (2, "1-3", QColor(242, 102, 255)),  # Magenta
    ]

    def __init__(self):
        super().__init__()
        self.history = []  # Liste aus (d12, d23, d13) mit optional None
        self.setMinimumHeight(86)

    def paintEvent(self, e):
        p = QPainter(self)
        w, h = self.width(), self.height()
        p.fillRect(0, 0, w, h, QColor(8, 10, 14))
        top_pad, bot_pad = 16, 5
        plot_h = max(h - top_pad - bot_pad, 10)
        # Dezente Hilfslinien (0%, 50%, 100%)
        p.setPen(QColor(40, 48, 64))
        for frac in (0.0, 0.5, 1.0):
            y = int(top_pad + frac * plot_h)
            p.drawLine(0, y, w, y)

        vals = [v for triple in self.history for v in triple if v is not None]
        if not vals:
            return
        mx = max(1e-6, max(vals)) * 1.08
        n = max(len(self.history) - 1, 1)

        if len(self.history) >= 2:
            for k, _, col in self.SERIES:
                p.setPen(QPen(col, 1.5))
                seg = []
                for i, triple in enumerate(self.history):
                    v = triple[k]
                    if v is None:
                        if len(seg) >= 2:
                            p.drawPolyline(seg)
                        seg = []
                    else:
                        x = i / n * w
                        y = top_pad + (1.0 - v / mx) * plot_h
                        seg.append(QPointF(x, y))
                if len(seg) >= 2:
                    p.drawPolyline(seg)

        # Aktuelle Distanzen als kompakte Legende oben im Plot
        last = self.history[-1]
        x_txt = 6
        for k, lbl, col in self.SERIES:
            v = last[k]
            if v is not None:
                p.setPen(col)
                txt = f"d{lbl}:{v:.1f}"
                p.drawText(x_txt, 12, txt)
                x_txt += 76
        p.setPen(QColor(135, 150, 175))
        p.drawText(max(w - 64, x_txt), 12, f"max:{mx / 1.08:.1f}")


class MainWindow(QMainWindow):
    def __init__(self):
        fmt = QSurfaceFormat()
        fmt.setSwapInterval(0)
        QSurfaceFormat.setDefaultFormat(fmt)
        super().__init__()
        self.setWindowTitle("3 Schwarze Löcher — Dreikörper-Simulation (GR-Geodäten)")
        self.resize(1440, 890)
        self.scene = SceneWidget()
        self.scene.on_frame = self.on_frame
        self.scene.on_key_action = self._on_scene_key
        self.setCentralWidget(QWidget.createWindowContainer(self.scene))
        self.running = True
        self._acc = 0.0
        self._last_trail_t = -1.0
        self._last_log_t = -1.0
        self._preview_tick = 0
        self.recorder = AnalysisRecorder()
        self.build_panel()
        self.reset()

    def closeEvent(self, e):
        self.recorder.close()
        super().closeEvent(e)

    def _on_scene_key(self, action: str):
        if action == "toggle":
            self.toggle()
        elif action == "reset":
            self.reset()

    def keyPressEvent(self, e):
        if not self.scene.handle_key(e.key()):
            super().keyPressEvent(e)

    def build_panel(self):
        dock = QDockWidget("Parameter", self)
        dock.setFeatures(QDockWidget.DockWidgetFeature.NoDockWidgetFeatures)
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setSpacing(4)
        lay.setContentsMargins(6, 6, 6, 6)

        self.preset = QComboBox()
        self.preset.addItems([
            "triangle (Lagrange + 3D-Neigung, gebunden)",
            "3d (zufaellige 3D-Orientierung)",
            "figure8 (Chenciner-Montgomery, periodisch bei gleichen Massen)",
            "random (chaotisch, 3D, gebunden)",
        ])
        lay.addWidget(QLabel("Startkonfiguration"))
        lay.addWidget(self.preset)

        self.mass_sliders = []
        for name in ["BH 1", "BH 2", "BH 3"]:
            h = QHBoxLayout()
            h.setContentsMargins(0, 0, 0, 0)
            h.addWidget(QLabel(name))
            s = QSlider(Qt.Orientation.Horizontal)
            s.setRange(0, 600)
            s.setValue(100)
            fld = QDoubleSpinBox()
            fld.setRange(1, 1_000_000)
            fld.setDecimals(0)
            fld.setSuffix(" M☉")
            fld.setValue(10)
            fld.setFixedWidth(92)
            h.addWidget(s)
            h.addWidget(fld)
            row = QWidget()
            row.setLayout(h)
            lay.addWidget(row)

            def _s2f(v, fld=fld):
                fld.blockSignals(True)
                fld.setValue(round(10.0 ** (v / 100.0)))
                fld.blockSignals(False)

            def _f2s(v, s=s):
                s.blockSignals(True)
                s.setValue(int(round(100.0 * math.log10(max(v, 1.0)))))
                s.blockSignals(False)

            s.valueChanged.connect(_s2f)
            fld.valueChanged.connect(_f2s)
            self.mass_sliders.append((s, fld))

        mb = QHBoxLayout()
        b_eq = QPushButton("Alle = BH 1")
        b_eq.clicked.connect(self._masses_equal)
        b_rnd = QPushButton("Zufällige Massen")
        b_rnd.clicked.connect(self._masses_random)
        mb.addWidget(b_eq)
        mb.addWidget(b_rnd)
        lay.addLayout(mb)

        # Kompakte 2-Spalten-Zeilen fuer Exaggeration/Skala und dt/Zeitraffer
        r1 = QHBoxLayout()
        self.exag = QDoubleSpinBox()
        self.exag.setRange(0.1, 10.0); self.exag.setValue(1.0); self.exag.setSingleStep(0.1)
        self.scale = QDoubleSpinBox()
        self.scale.setRange(5.0, 250.0); self.scale.setDecimals(1); self.scale.setSingleStep(1.0); self.scale.setValue(15.0)
        r1.addWidget(QLabel("Sichtb.:")); r1.addWidget(self.exag)
        r1.addWidget(QLabel("Skala:")); r1.addWidget(self.scale)
        lay.addLayout(r1)

        r2 = QHBoxLayout()
        self.dt = QDoubleSpinBox()
        self.dt.setRange(0.0005, 0.02); self.dt.setDecimals(4); self.dt.setValue(0.008)
        self.raff = QDoubleSpinBox()
        self.raff.setRange(0.1, 20.0); self.raff.setDecimals(1); self.raff.setSingleStep(0.5); self.raff.setSuffix(" ×"); self.raff.setValue(1.0)
        r2.addWidget(QLabel("dt:")); r2.addWidget(self.dt)
        r2.addWidget(QLabel("Tempo:")); r2.addWidget(self.raff)
        lay.addLayout(r2)

        self.chk_autoscale = QCheckBox("Auto-Zeitskala (1..10⁶ M☉ gleichmäßig)")
        self.chk_autoscale.setChecked(True)
        lay.addWidget(self.chk_autoscale)

        self.eat_checks = []
        eat_row = QHBoxLayout()
        for k in range(1, 4):
            c = QCheckBox(f"BH{k} frisst")
            c.setChecked(True)
            self.eat_checks.append(c)
            eat_row.addWidget(c)
        lay.addLayout(eat_row)

        b_all_disks = QPushButton("Alle Scheiben an / aus")
        b_all_disks.clicked.connect(self._toggle_all_disks)
        lay.addWidget(b_all_disks)

        for attr, txt in [
            ("chk_trails", "Bahnen — zurückgelegte Spur (farbcodiert)"),
            ("chk_preview", "Vorausbahnen — zukünftige Orbits (gestrichelt)"),
            ("chk_stars", "Sternenhintergrund + GR-Linsung"),
            ("chk_waves", "Gravitationswellen (Spin-2 + 3D-Gitter + Strain)"),
            ("chk_grid", "3D-Raumgitter (Raumkrümmung in X/Y/Z)"),
        ]:
            c = QCheckBox(txt)
            c.setChecked(True)
            setattr(self, attr, c)
            lay.addWidget(c)

        self.chk_autofit = QCheckBox("Auto-Fit (Kamera hält alle BHs im Bild)")
        self.chk_autofit.setChecked(False)
        lay.addWidget(self.chk_autofit)

        self.chk_record = QCheckBox("Analyse-File mitschreiben (analyse/*.csv)")
        self.chk_record.setChecked(True)
        self.chk_record.toggled.connect(self._on_record_toggled)
        lay.addWidget(self.chk_record)

        lay.addWidget(QLabel("Strain h₊ (cyan) / h× (magenta) — analyt. Quadrupol"))
        self.wave_plot = WavePlot()
        lay.addWidget(self.wave_plot)

        lay.addWidget(QLabel("Paarabstände: d1-2 (cyan) · d2-3 (gold) · d1-3 (magenta)"))
        self.dist_plot = DistancePlot()
        lay.addWidget(self.dist_plot)

        btns = QHBoxLayout()
        self.btn_play = QPushButton("⏸ Pause")
        self.btn_play.clicked.connect(self.toggle)
        b_fit = QPushButton("⌖ Fit All (A)")
        b_fit.clicked.connect(self.scene.fit_all)
        b_rst = QPushButton("↻ Reset")
        b_rst.clicked.connect(self.reset)
        btns.addWidget(self.btn_play)
        btns.addWidget(b_fit)
        btns.addWidget(b_rst)
        lay.addLayout(btns)

        lay.addWidget(QLabel("Status / Diagnose (1/2/3/A=FitAll/F/Space/R)"))
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMinimumHeight(80)
        self.log.setMaximumBlockCount(250)
        lay.addWidget(self.log)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(w)
        dock.setWidget(scroll)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)

    def masses(self):
        return [float(fld.value()) for _, fld in self.mass_sliders]

    def _masses_equal(self):
        v = self.mass_sliders[0][1].value()
        for _, fld in self.mass_sliders[1:]:
            fld.setValue(v)

    def _masses_random(self):
        rng = np.random.default_rng()
        for _, fld in self.mass_sliders:
            fld.setValue(float(round(10.0 ** rng.uniform(0.0, 4.0))))

    def _toggle_all_disks(self):
        target_state = not all(c.isChecked() for c in self.eat_checks)
        for c in self.eat_checks:
            c.setChecked(target_state)

    def _on_record_toggled(self, checked: bool):
        self.recorder.enabled = bool(checked)
        if not checked:
            self.recorder.close()
            self.log.appendPlainText("Analyse-Mitschnitt gestoppt.")
        elif self.scene.bodies:
            preset = self.preset.currentText().split()[0]
            path = self.recorder.start_run(preset, self.masses(), self.scale.value(),
                                           self.scene.bodies, self._e0)
            if path:
                self.log.appendPlainText(f"Analyse-File gestartet: {path}")

    def _update_preview(self):
        if not self.chk_preview.isChecked() or len(self.scene.bodies) < 2:
            self.scene.preview_paths = []
            return
        ts = time_scale_factor([b.mass for b in self.scene.bodies])
        self.scene.preview_paths = predict_trajectories(
            self.scene.bodies, n_steps=160, dt_step=0.14 * ts
        )

    def _sync_visual_flags(self):
        self.scene.exaggeration = self.exag.value()
        self.scene.show_trails = self.chk_trails.isChecked()
        self.scene.show_preview = self.chk_preview.isChecked()
        self.scene.show_stars = self.chk_stars.isChecked()
        self.scene.show_waves = self.chk_waves.isChecked()
        self.scene.show_grid = self.chk_grid.isChecked()
        for i, b in enumerate(self.scene.bodies):
            if i < len(self.eat_checks):
                b.eating = self.eat_checks[i].isChecked()

    def reset(self):
        preset = self.preset.currentText().split()[0]
        ms = self.masses()
        self.scene.bodies = initial_conditions(preset, ms, scale=self.scale.value())
        if os.environ.get("BH_TEST_SINGLE"):
            self.scene.bodies = [Body("BH1", 10.0, np.zeros(3), np.zeros(3))]
        for i, b in enumerate(self.scene.bodies):
            if i < len(self.eat_checks):
                b.eating = self.eat_checks[i].isChecked()
        self.scene.trails = [[b.pos.copy()] for b in self.scene.bodies]
        self.scene.focus_idx = -1
        self.scene.target = np.zeros(3, dtype=float)
        self.scene.sim_time = 0.0
        self.scene.waves = WaveField(dt=self.dt.value())
        self.strain_hist = []
        self.wave_plot.history = []
        self.wave_plot.update()
        self.dist_hist = [pairwise_distances(self.scene.bodies)]
        self.dist_plot.history = self.dist_hist
        self.dist_plot.update()
        self._n = 0
        self._acc = 0.0
        self._real_t = 0.0
        self._last_trail_t = 0.0
        self._last_log_t = 0.0
        self._preview_tick = 0
        self._test_burst = bool(os.environ.get("BH_TEST_BURST"))
        self.running = True
        self._e0 = total_energy(self.scene.bodies)
        self._last_masses = list(ms)
        self.btn_play.setText("⏸ Pause")
        self._sync_visual_flags()
        self._update_preview()
        self.recorder.enabled = self.chk_record.isChecked()
        rec_path = self.recorder.start_run(preset, ms, self.scale.value(), self.scene.bodies, self._e0)
        rec_info = f" | Analyse: {os.path.basename(rec_path)}" if rec_path else ""
        self.log.appendPlainText(
            f"Reset: {preset}, Massen {[int(m) for m in ms]} M☉, "
            f"Skala {self.scale.value():.1f}, E0={self._e0:.4f}{rec_info}"
        )

    def toggle(self):
        self.running = not self.running
        self.btn_play.setText("▶ Start" if not self.running else "⏸ Pause")

    def on_frame(self, elapsed: float):
        self._sync_visual_flags()
        self._real_t += elapsed
        if getattr(self, "_test_burst", False) and self._real_t > 1.5:
            self._test_burst = False
            self.scene.waves.emit_burst(np.zeros(3), 30.0)
        if not self.running or not self.scene.bodies:
            return

        cur = self.masses()
        if len(self.scene.bodies) == 3 and getattr(self, "_last_masses", None) != cur:
            for b, m in zip(self.scene.bodies, cur):
                b.mass = m
            self._e0 = total_energy(self.scene.bodies)
            self._update_preview()
            _, _, _, fwd_m = self.scene.camera_basis()
            hp_m, hx_m = self.scene.waves.strain(fwd_m)
            self.recorder.record(
                self.scene.sim_time, self._real_t, self.scene.bodies, self._e0,
                hp_m, hx_m, event=f"MASS_CHANGE({'/'.join(str(int(m)) for m in cur)})",
            )
            self.log.appendPlainText(f"Massen live geändert: {[int(m) for m in cur]} M☉")
        self._last_masses = cur

        ts_factor = time_scale_factor([b.mass for b in self.scene.bodies]) if self.chk_autoscale.isChecked() else 1.0
        self._acc += elapsed * self.raff.value() * ts_factor
        dt_base = self.dt.value()
        dt_step = min(dt_base, dt_base * ts_factor) if self.chk_autoscale.isChecked() else dt_base
        dt_step = max(dt_step, 1e-6)

        steps = 0
        trail_interval = 0.045 * ts_factor
        while self._acc >= dt_step and steps < 400:
            self._acc -= dt_step
            steps += 1
            adaptive_leapfrog_step(self.scene.bodies, dt_step)
            self.scene.sim_time += dt_step

            # Gleichmaessige Bahnspur-Abtastung unabhaengig von der Frame-Rate!
            if (self.scene.sim_time - self._last_trail_t) >= trail_interval:
                self._last_trail_t = self.scene.sim_time
                for i, b in enumerate(self.scene.bodies):
                    self.scene.trails[i].append(b.pos.copy())
                    if len(self.scene.trails[i]) > 1800:
                        self.scene.trails[i].pop(0)

            mergers = merge_colliding_bodies(self.scene.bodies, self.scene.trails, apply_mass_defect=True)
            if mergers:
                for ev in mergers:
                    self.scene.waves.emit_burst(
                        ev["pos"], ev["m_after"], strength=1.0,
                        l_orb=ev["L_orb"], v_rel=ev["v_rel"], r_sep=ev["r_sep"],
                    )
                    self.log.appendPlainText(
                        f"💥 Verschmelzung {ev['name_a']}+{ev['name_b']} -> {ev['name_new']} "
                        f"({ev['m_before']:,.1f} -> {ev['m_after']:,.1f} M☉, "
                        f"ΔM_GW={ev['m_radiated']:,.2f} M☉ [{ev['f_rad']:.2%}]) — QNM-Ringdown!"
                    )
                # Energie-Referenz nach Merger neu setzen & Ereignis ins Analyse-File schreiben
                self._e0 = total_energy(self.scene.bodies)
                _, _, _, fwd_ev = self.scene.camera_basis()
                hp_ev, hx_ev = self.scene.waves.strain(fwd_ev)
                for ev in mergers:
                    self.recorder.record(
                        self.scene.sim_time, self._real_t, self.scene.bodies, self._e0,
                        hp_ev, hx_ev,
                        event=f"MERGER:{ev['name_a']}+{ev['name_b']}->{ev['name_new']}(dM_GW={ev['m_radiated']:.2f})",
                    )
                for i, chk in enumerate(self.eat_checks):
                    if i < len(self.scene.bodies):
                        chk.blockSignals(True)
                        chk.setChecked(self.scene.bodies[i].eating)
                        chk.blockSignals(False)
                self._update_preview()

            if self.chk_waves.isChecked():
                self.scene.waves.sample(self.scene.bodies, dt_step)

        if steps == 0:
            return

        # Fokussiertem BH sanft folgen oder Auto-Fit aktiv halten
        if self.chk_autofit.isChecked() and self.scene.bodies:
            aspect = self.scene.width() / max(self.scene.height(), 1)
            tgt, dst = compute_fit_all(self.scene.bodies, self.scene.exaggeration, FOV_DEG, aspect)
            alpha_cam = min(1.0, elapsed * 3.5)
            self.scene.target = self.scene.target + alpha_cam * (tgt - self.scene.target)
            self.scene.dist = self.scene.dist + alpha_cam * (dst - self.scene.dist)
        elif 0 <= self.scene.focus_idx < len(self.scene.bodies):
            self.scene.target = self.scene.bodies[self.scene.focus_idx].pos.copy()

        # Vorausbahn periodisch aktualisieren (fluessig & CPU-schonend)
        self._preview_tick += 1
        if self._preview_tick % 6 == 0:
            self._update_preview()

        hp_cur, hx_cur = 0.0, 0.0
        if self.chk_waves.isChecked():
            _, _, _, fwd = self.scene.camera_basis()
            hp_cur, hx_cur = self.scene.waves.strain(fwd)
            self.strain_hist.append((hp_cur, hx_cur))
            if len(self.strain_hist) > 500:
                self.strain_hist.pop(0)
            self.wave_plot.history = self.strain_hist
            self.wave_plot.update()

        # Paarabstaende der BHs live im Distanz-Graph aktualisieren
        self.dist_hist.append(pairwise_distances(self.scene.bodies))
        if len(self.dist_hist) > 500:
            self.dist_hist.pop(0)
        self.dist_plot.history = self.dist_hist
        self.dist_plot.update()

        # Kontinuierlicher Analyse-Mitschnitt (~10 Samples pro skalierter Sim-Zeiteinheit)
        log_interval = 0.10 * ts_factor
        if (self.scene.sim_time - self._last_log_t) >= log_interval:
            self._last_log_t = self.scene.sim_time
            self.recorder.record(
                self.scene.sim_time, self._real_t, self.scene.bodies, self._e0,
                hp_cur, hx_cur,
            )

        if self._n % 25 == 0:
            e_now = total_energy(self.scene.bodies)
            drift = abs(e_now - self._e0) / max(abs(self._e0), 1e-9)
            warn = "  ⚠ ENERGIE-DRIFT!" if drift > 0.005 else ""
            p_norm = float(np.linalg.norm(total_momentum(self.scene.bodies)))
            l_norm = float(np.linalg.norm(total_angular_momentum(self.scene.bodies)))
            info = "  ".join(
                f"{b.name}:{b.mass:,.1f}M☉ r_s={schwarzschild_radius_km(b.mass):,.1f}km "
                f"r_ph={photon_sphere_radius_km(b.mass):,.1f}km "
                f"b_sh={shadow_radius_km(b.mass):,.1f}km "
                f"ISCO={isco_radius_km(b.mass):,.1f}km"
                for b in self.scene.bodies
            )
            self.log.appendPlainText(
                f"E={e_now:.4f} (Drift {drift:.3%}) |p|={p_norm:.2e} |L|={l_norm:.2f}  {info}{warn}"
            )
        self._n += 1


def main(argv=None):
    if "--smoke" in (argv or sys.argv):
        bs = initial_conditions("triangle", [10.0, 10.0, 10.0], scale=15.0)
        e0 = total_energy(bs)
        for _ in range(500):
            adaptive_leapfrog_step(bs, 0.008)
        e1 = total_energy(bs)
        drift = abs(e1 - e0) / max(abs(e0), 1e-12)
        print(
            f"SMOKE OK: E {e0:.4f} -> {e1:.4f} (Drift {drift:.2e}), "
            f"COM={center_of_mass(bs)}, "
            f"rs(10 M☉)={schwarzschild_radius_km(10):.2f} km, "
            f"b_sh={shadow_radius_km(10):.2f} km"
        )
        return 0
    app = QApplication(sys.argv[1:] if argv is None else argv)
    w = MainWindow()
    w.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
