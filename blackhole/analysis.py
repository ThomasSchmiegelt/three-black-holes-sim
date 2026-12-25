"""Analyse-Recorder: schreibt physikalische Zeitreihen & Ereignisse als CSV mit.

Dateien landen unter `analyse/lauf_YYYYMMDD_HHMMSS.csv` und enthalten pro Sample:
Zeit, Anzahl BHs, Energie + Drift, Impuls, Drehimpuls, Schwerpunkt, min/max
Paarabstand, Gravitationswellen-Strain (h+, h_x), Massen/Positionen/Geschwindigkeiten
sowie Schwarzschild-Radien aller BHs und Ereignis-Marker (RESET, MERGER, MASS_CHANGE).
"""
from __future__ import annotations
import csv
import os
from datetime import datetime
import numpy as np
from .physics import (
    center_of_mass,
    schwarzschild_radius_km,
    total_angular_momentum,
    total_energy,
    total_momentum,
)

DEFAULT_DIR = os.path.join(os.path.dirname(__file__), "..", "analyse")

COLUMNS = [
    "sim_t", "real_t", "n_bodies",
    "energy", "energy_drift_rel", "momentum_norm", "ang_momentum_norm",
    "com_x", "com_y", "com_z",
    "min_pair_dist", "max_pair_dist",
    "gw_h_plus", "gw_h_cross",
    "bh1_name", "bh1_m", "bh1_x", "bh1_y", "bh1_z", "bh1_vx", "bh1_vy", "bh1_vz", "bh1_rs_km",
    "bh2_name", "bh2_m", "bh2_x", "bh2_y", "bh2_z", "bh2_vx", "bh2_vy", "bh2_vz", "bh2_rs_km",
    "bh3_name", "bh3_m", "bh3_x", "bh3_y", "bh3_z", "bh3_vx", "bh3_vy", "bh3_vz", "bh3_rs_km",
    "event",
]


def _pair_distance_bounds(bodies):
    n = len(bodies)
    if n < 2:
        return 0.0, 0.0
    dists = [
        float(np.linalg.norm(bodies[i].pos - bodies[j].pos))
        for i in range(n) for j in range(i + 1, n)
    ]
    return min(dists), max(dists)


class AnalysisRecorder:
    """Schreibt CSV-Analyseprotokolle pro Simulationslauf."""

    def __init__(self, out_dir: str | None = None):
        self.out_dir = os.path.abspath(out_dir or DEFAULT_DIR)
        self._fh = None
        self._writer = None
        self.filepath: str | None = None
        self._rows_since_flush = 0
        self.enabled = True

    def start_run(self, preset: str, masses, scale: float, bodies, e0: float) -> str | None:
        self.close()
        if not self.enabled:
            return None
        os.makedirs(self.out_dir, exist_ok=True)
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        fname = f"lauf_{stamp}_{preset}.csv"
        path = os.path.join(self.out_dir, fname)
        # Kollisionssicher bei schnellem Mehrfach-Reset in derselben Sekunde
        suffix = 1
        while os.path.exists(path):
            path = os.path.join(self.out_dir, f"lauf_{stamp}_{preset}_{suffix}.csv")
            suffix += 1
        self._fh = open(path, "w", newline="", encoding="utf-8")
        self._writer = csv.writer(self._fh)
        self._writer.writerow(COLUMNS)
        self.filepath = path
        self._rows_since_flush = 0
        m_str = "/".join(f"{float(m):.0f}" for m in masses)
        self.record(
            sim_t=0.0, real_t=0.0, bodies=bodies, e0=e0, hp=0.0, hx=0.0,
            event=f"RESET(preset={preset};scale={scale:.1f};masses={m_str})",
            force_flush=True,
        )
        return path

    def record(self, sim_t: float, real_t: float, bodies, e0: float,
               hp: float, hx: float, event: str = "", force_flush: bool = False):
        if not self.enabled or self._writer is None:
            return
        e_now = total_energy(bodies)
        drift = abs(e_now - e0) / max(abs(e0), 1e-12)
        p_norm = float(np.linalg.norm(total_momentum(bodies)))
        l_norm = float(np.linalg.norm(total_angular_momentum(bodies)))
        com = center_of_mass(bodies)
        d_min, d_max = _pair_distance_bounds(bodies)

        row = [
            f"{sim_t:.6f}", f"{real_t:.4f}", len(bodies),
            f"{e_now:.8f}", f"{drift:.3e}", f"{p_norm:.3e}", f"{l_norm:.6f}",
            f"{com[0]:.6e}", f"{com[1]:.6e}", f"{com[2]:.6e}",
            f"{d_min:.6f}", f"{d_max:.6f}",
            f"{hp:.6e}", f"{hx:.6e}",
        ]
        for idx in range(3):
            if idx < len(bodies):
                b = bodies[idx]
                row.extend([
                    b.name, f"{b.mass:.6f}",
                    f"{b.pos[0]:.6f}", f"{b.pos[1]:.6f}", f"{b.pos[2]:.6f}",
                    f"{b.vel[0]:.6f}", f"{b.vel[1]:.6f}", f"{b.vel[2]:.6f}",
                    f"{schwarzschild_radius_km(b.mass):.4f}",
                ])
            else:
                row.extend([""] * 9)
        row.append(event)
        self._writer.writerow(row)
        self._rows_since_flush += 1
        if force_flush or event or self._rows_since_flush >= 10:
            self._fh.flush()
            self._rows_since_flush = 0

    def close(self):
        if self._fh is not None:
            try:
                self._fh.flush()
                self._fh.close()
            except OSError:
                pass
        self._fh = None
        self._writer = None
        self._rows_since_flush = 0
