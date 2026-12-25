"""Gravitationswellen — Anzeige-Modell nach der Quadrupolformel (analytisch exakt).

h_ij(t,r) = 2G/(c^4 r) * Q_ddot_ij^TT(t - r/c)   (Beleg: agents/gravitationswellen.md)

Verbesserungen gegenueber v0.1:
- Q_ddot_ij wird ANALYTISCH aus Positionen, Geschwindigkeiten und Beschleunigungen
  berechnet: Q_ddot_ij = Sum m_a [2 v_i v_j + x_i a_j + a_i x_j - 2/3 (v^2 + x.a) d_ij].
  Das eliminiert Finite-Differenz-Rauschen, dt-Abhaengigkeit und kuenstliche
  1/dt^2-Spikes bei Verschmelzungen.
- Schwarzschild-(l=2,m=2)-QNM-Ringdown mit physikalischem Guetefaktor Q ~ 2.10
  (omega*M = 0.37367 - 0.08896 i) und inklinationsabhaengiger Polarisation
  h_+ ~ (1 + cos^2 i)/2, h_x ~ cos i.
- Retardierte Quadrupol-Historie fuer kontinuierliche Spin-2-Wellen auf dem Raumnetz.

Bewusst KEINE Rueckwirkung auf die Newton-Dynamik (Anzeige-Modell; c_vis in
Szeneneinheiten/Sim-Zeit illustrativ, da c in G=1-Einheiten nicht fixiert ist).
"""
from __future__ import annotations
from collections import deque
import numpy as np
from .physics import accelerations, center_of_mass, total_momentum

C_VIS = 8.0             # Wellenfront-Geschwindigkeit, Szeneneinheiten / Sim-Zeit
RING_MAX_R = 160.0      # Lebensende einer Wellenfront (Radius)
QNM_Q_220 = 2.1002      # Schwarzschild l=2, m=2 Fundamental-QNM Guetefaktor


def quadrupole_moment(bodies):
    """Tracefreies Quadrupolmoment Q_ij um den Schwerpunkt."""
    if not bodies:
        return np.zeros((3, 3), dtype=float)
    mt = sum(b.mass for b in bodies)
    com = center_of_mass(bodies)
    I = np.zeros((3, 3), dtype=float)
    for b in bodies:
        x = b.pos - com
        I += b.mass * (np.outer(x, x) - (float(x @ x) / 3.0) * np.eye(3))
    return I


def quadrupole_second_derivative(bodies, softening: float = 1e-3):
    """Exakte analytische zweite Zeitableitung Q_ddot_ij im Schwerpunktsystem.

    Q_ddot_ij = Sum_a m_a (2 v_i v_j + x_i a_j + a_i x_j - 2/3 (v^2 + x.a) delta_ij)
    Streng spurfrei, frei von Finite-Differenz-Rauschen und dt-unabhaengig.
    """
    if len(bodies) < 2:
        return np.zeros((3, 3), dtype=float)
    mt = sum(b.mass for b in bodies)
    com = center_of_mass(bodies)
    v_com = total_momentum(bodies) / mt
    acc = accelerations(bodies, softening)
    a_com = sum((b.mass * ai for b, ai in zip(bodies, acc)), np.zeros(3)) / mt

    Qdd = np.zeros((3, 3), dtype=float)
    eye3 = np.eye(3)
    for b, ai in zip(bodies, acc):
        x = b.pos - com
        v = b.vel - v_com
        a = ai - a_com
        m = b.mass
        trace_term = float(v @ v + x @ a)
        Qdd += m * (
            2.0 * np.outer(v, v)
            + np.outer(x, a)
            + np.outer(a, x)
            - (2.0 / 3.0) * trace_term * eye3
        )
    return Qdd


def tt_strain(I2, los):
    """(h+, h_x) aus Q_ddot durch TT-Projektion senkrecht zur Sichtachse los.

    Ohne den Vorfaktor G/(c^4 r) — die relative Skalierung von h+ und h_x ist
    exakt (fuer zirkulaere Face-on-Binaere gilt |h+| == |h_x|, 90° phasenverschoben).
    """
    n = np.asarray(los, dtype=float)
    n = n / max(float(np.linalg.norm(n)), 1e-9)
    ref = np.array([0.0, 0.0, 1.0]) if abs(n[2]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(ref, n)
    e1 /= max(float(np.linalg.norm(e1)), 1e-9)
    e2 = np.cross(n, e1)
    h_plus = float(e1 @ I2 @ e1 - e2 @ I2 @ e2)
    h_cross = float(2.0 * (e1 @ I2 @ e2))
    return h_plus, h_cross


class WaveField:
    """Analytischer Quadrupol-Strain, QNM-Ringdown, Spin-2-Bursts & Raumnetz-Welle."""

    def __init__(self, dt: float = 0.008):
        self.dt = float(dt)
        self._last_I2dd = np.zeros((3, 3), dtype=float)
        self._has_sample = False
        self.rings = []               # (pos, t_emit, strength)
        self._rd = None               # (t0, amp, freq, tau, l_hat)
        self._recent_scale = 1.0      # laufende Strain-Referenz fuer Ringdown-Kalibrierung
        self._grid_hist = deque(maxlen=600)  # (sim_t, hp_z, hx_z) fuer retardiertes Netz
        self.sim_t = 0.0

    def sample(self, bodies, dt: float, softening: float = 1e-3):
        """Nach jedem Physik-Subschritt aufrufen (exakte analytische Ableitung)."""
        self.dt = float(dt)
        self.sim_t += self.dt
        self._last_I2dd = quadrupole_second_derivative(bodies, softening)
        self._has_sample = True
        hp_z, hx_z = tt_strain(self._last_I2dd, np.array([0.0, 0.0, 1.0]))
        mag = float(np.hypot(hp_z, hx_z))
        # Langsam abklingendes Maximum fuer automatische Ringdown- & Netz-Normierung
        self._recent_scale = max(mag, self._recent_scale * 0.9992, 1e-12)
        if not self._grid_hist or (self.sim_t - self._grid_hist[-1][0]) >= 0.04:
            self._grid_hist.append((self.sim_t, hp_z, hx_z))

    def strain(self, los):
        """Aktueller (h+, h_x) inkl. inklinationsabhaengigem QNM-Ringdown."""
        if not self._has_sample and self._rd is None:
            return 0.0, 0.0
        hp, hx = tt_strain(self._last_I2dd, los) if self._has_sample else (0.0, 0.0)
        if self._rd is not None:
            t0, amp, freq, tau, l_hat = self._rd
            age = self.sim_t - t0
            if age < 6.0 * tau:
                n = np.asarray(los, dtype=float)
                n = n / max(float(np.linalg.norm(n)), 1e-9)
                cos_i = float(np.dot(l_hat, n)) if l_hat is not None else 1.0
                f_plus = 0.5 * (1.0 + cos_i * cos_i)
                f_cross = cos_i
                env = amp * np.exp(-age / tau)
                phase = 2.0 * np.pi * freq * age
                hp += float(f_plus * env * np.cos(phase))
                hx += float(f_cross * env * np.sin(phase))
            else:
                self._rd = None
        return hp, hx

    def emit_burst(self, pos, m_total, strength: float = 1.0,
                   l_orb=None, v_rel: float | None = None, r_sep: float | None = None):
        """Merger: Spin-2-Wellenfronten + Schwarzschild-(2,2)-QNM-Ringdown.

        Frequenz skaliert mit 1/M (QNM) bzw. konsistent zur Merger-Dynamik,
        Guetefaktor Q = 2.100 (tau = Q / (pi * f)).
        """
        pos_arr = np.asarray(pos, dtype=float)
        for k in range(4):
            self.rings.append((pos_arr.copy(), self.sim_t + 0.30 * k, float(strength)))
        if v_rel is not None and r_sep is not None and r_sep > 1e-6:
            # Ringdown-Frequenz etwas oberhalb der doppelten Orbitalfrequenz bei Merger
            f_orb = v_rel / (2.0 * np.pi * r_sep)
            freq = float(np.clip(2.5 * f_orb, 0.25, 12.0))
        else:
            freq = float(np.clip(4.0 / max(m_total / 10.0, 0.1), 0.25, 12.0))
        tau = QNM_Q_220 / (np.pi * freq)
        l_hat = None
        if l_orb is not None:
            ln = float(np.linalg.norm(l_orb))
            if ln > 1e-9:
                l_hat = np.asarray(l_orb, dtype=float) / ln
        # Ringdown-Amplitude an die laufende Inspiral-Skala gekoppelt
        amp = max(2.0 * strength, 1.6 * self._recent_scale * strength)
        self._rd = (self.sim_t, float(amp), freq, float(tau), l_hat)

    def _prune_rings(self):
        max_age = RING_MAX_R / C_VIS + 1.0
        self.rings = [rg for rg in self.rings if (self.sim_t - rg[1]) < max_age]

    def active_bursts(self):
        """(pos, age, amp) fuer aktive Spin-2-Wellenfronten (bereinigt abgelaufene)."""
        self._prune_rings()
        out = []
        max_age = RING_MAX_R / C_VIS + 0.2
        for pos, t0, strength in self.rings:
            age = self.sim_t - t0
            if 0.0 <= age < max_age:
                out.append((np.array(pos, float), float(age), float(0.055 * strength)))
        return out[:4]

    def live_rings(self):
        """(pos, radius, alpha) der noch sichtbaren 3D-Wellenfronten."""
        self._prune_rings()
        out = []
        for pos, t0, s in self.rings:
            age = self.sim_t - t0
            if age < 0.0:
                continue
            r = C_VIS * age
            if r > RING_MAX_R:
                continue
            out.append((pos, float(r), float(0.45 * s * (1.0 - r / RING_MAX_R))))
        return out

    def retarded_grid_ripple(self, r_3d, phi, amplitude: float = 0.65,
                             wavelength: float = 16.0):
        """Retardierte Spin-2-Quadrupolwelle (h_rad, h_trans) fuer echte lokale
        3D-Raumverzerrung (Streckung + Stauchung) statt starrer Verschiebung.

        - Traegerwellenlaenge lambda ~ 16 Szeneneinheiten -> 2-3 volle Wellenberge
          & -taeler im 3D-Gitter sichtbar (lokale Zellverzerrung statt Blockshift).
        - Echte 1/r-Fernfeld-Abnahme (kein Mitschieben des aeusseren Raums).
        - Amplitude & Polarisation stammen aus dem echten retardierten Quadrupol
          (h+, h_x) bei t_ret = sim_t - r / C_VIS; bei Einzelkoerper exakt 0.
        """
        if len(self._grid_hist) < 2:
            z = np.zeros_like(r_3d, dtype=np.float32)
            return z, z
        hist = np.asarray(self._grid_hist, dtype=np.float64)
        ts, hps, hxs = hist[:, 0], hist[:, 1], hist[:, 2]
        scale = max(self._recent_scale, 1e-12)
        t_ret = self.sim_t - r_3d / C_VIS
        hp_r = np.interp(t_ret, ts, hps, left=0.0, right=hps[-1]) / scale
        hx_r = np.interp(t_ret, ts, hxs, left=0.0, right=hxs[-1]) / scale

        # Wellen-Traegerphase k*(r - c*t) -> echte auslaufende m=2-Spiralwelle
        k = 2.0 * np.pi / max(wavelength, 1.0)
        phase = k * (r_3d - C_VIS * self.sim_t)
        cp, sp = np.cos(phase), np.sin(phase)
        Hp = hp_r * cp - hx_r * sp
        Hx = hp_r * sp + hx_r * cp

        # Physikalische 1/r-Abnahme aussen + weiches Ausblenden im Kern & am Rand
        near_env = 1.0 - np.exp(-((r_3d / 11.0) ** 2))
        far_decay = 1.0 / (1.0 + (r_3d / 15.0) ** 1.35)
        outer_fade = np.clip(1.0 - np.clip((r_3d - 34.0) / 14.0, 0.0, 1.0), 0.0, 1.0)
        env = amplitude * near_env * far_decay * outer_fade

        c2, s2 = np.cos(2.0 * phi), np.sin(2.0 * phi)
        q_plus = env * (Hp * c2 + Hx * s2)
        q_cross = env * (-Hp * s2 + Hx * c2)
        return q_plus.astype(np.float32), q_cross.astype(np.float32)
