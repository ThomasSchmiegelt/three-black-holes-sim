"""Physik des Dreikörper-Systems (Newton, G=1-Einheiten) + GR-Diagnosegrößen.

Recherche-Ergebnisse (siehe ANWEISUNG.md, Abschnitt 3 & BEWERTUNG.md):
- Dreikörperproblem: keine allgemeine geschlossene Lösung, i.d.R. chaotisch;
  nur numerisch integrierbar. Spezialfall Figure-8 (Chenciner & Montgomery 2000)
  ist periodisch bei gleichen Massen; Lagrange-Dreieck ist homographisch exakt
  für beliebige Massen.
- Schwarzschild-Radius: r_s = 2*G*M/c^2  (Sonne ~2.95 km)
- Photonsphäre: r_ph = 3*GM/c^2 = 1.5*r_s
- Schattenradius (krit. Stoßparameter): b_crit = (3*sqrt(3)/2)*r_s ~ 2.598*r_s
- ISCO (nicht-rotierend): r_ISCO = 6*GM/c^2 = 3*r_s
- Echte r_s (km) sind bei astronomischen Szenen-Skalen unsichtbar ->
  Anzeige-Radius (visual_radius) ist rein grafisch und streng getrennt von
  Dynamik und Kollisionsradius (collision_radius).
"""
from __future__ import annotations
import numpy as np

G_SI = 6.67430e-11          # m^3 kg^-1 s^-2
C_SI = 299_792_458.0         # m/s
M_SUN_KG = 1.98847e30        # kg
AU_M = 1.495978707e11        # m

# Exakte Chenciner-Montgomery (2000) / Simo (2000) Figure-8 Konstanten (G=1, m=1)
_FIG8_X1 = 0.97000436
_FIG8_Y1 = -0.24308753
_FIG8_VX3 = -0.93240737
_FIG8_VY3 = -0.86473146
FIGURE8_PERIOD_UNIT = 6.32591398  # Periode fuer G=1, m=1, unskaliert


def schwarzschild_radius_km(mass_solar: float) -> float:
    """r_s in km fuer Masse in Sonnenmassen."""
    return 2.0 * G_SI * mass_solar * M_SUN_KG / C_SI**2 / 1e3


def photon_sphere_radius_km(mass_solar: float) -> float:
    """Photonsphaere r_ph = 1.5 * r_s in km (Schwarzschild)."""
    return 1.5 * schwarzschild_radius_km(mass_solar)


def shadow_radius_km(mass_solar: float) -> float:
    """Scheinbarer Schattenradius b_crit = 3*sqrt(3)/2 * r_s in km."""
    return 1.5 * np.sqrt(3.0) * schwarzschild_radius_km(mass_solar)


def isco_radius_km(mass_solar: float) -> float:
    """Innerste stabile Kreisbahn r_ISCO = 3 * r_s in km (Schwarzschild)."""
    return 3.0 * schwarzschild_radius_km(mass_solar)


def visual_radius(mass_solar: float, exaggeration: float = 1.0,
                  base: float = 0.55, exponent: float = 1.0 / 3.0) -> float:
    """Rein grafischer Schatten-Radius in Szeneneinheiten.
    base * (M/Msun)^exp * exaggeration. Beeinflusst NICHT die Physik/Kollision."""
    return max(0.05, base * (max(mass_solar, 1e-3) ** exponent) * exaggeration)


def collision_radius(mass_solar: float) -> float:
    """Physikalischer Verschmelzungs-Capture-Radius in Szeneneinheiten.

    Unabhaengig von grafischer Exaggeration! Skaliert sanft mit M^(1/6),
    sodass bei 10 M☉ (r_c ~ 0.44) nur echte Nahbegegnungen verschmelzen
    und auch bei 10^6 M☉ (r_c ~ 3.0) kein Fehl-Merger beim Start entsteht.
    """
    return float(max(0.08, 0.30 * (max(mass_solar, 1e-3) ** (1.0 / 6.0))))


def gr_radiated_mass_fraction(m1: float, m2: float) -> float:
    """NR-Fit fuer abgestrahlte GW-Massenenergie E_rad / (M c^2) zweier
    nicht-rotierender BHs (Buonanno/Barausse-Fit).
    Symmetric mass ratio eta = m1*m2/(m1+m2)^2 in (0, 0.25]:
    f_rad(0.25) ~ 3.59 %, f_rad(eta->0) -> (1 - sqrt(8)/3)*eta (ISCO-Bindung)."""
    tot = m1 + m2
    if tot <= 0.0:
        return 0.0
    eta = (m1 * m2) / (tot * tot)
    return float((1.0 - np.sqrt(8.0) / 3.0) * eta + 0.346 * eta * eta)


class Body:
    __slots__ = ("name", "mass", "pos", "vel", "eating")  # mass: Sonnenmassen

    def __init__(self, name, mass, pos, vel, eating: bool = False):
        self.name = str(name)
        self.mass = float(mass)
        self.pos = np.asarray(pos, dtype=float).copy()
        self.vel = np.asarray(vel, dtype=float).copy()
        self.eating = bool(eating)

    def copy(self) -> "Body":
        return Body(self.name, self.mass, self.pos, self.vel, self.eating)


def accelerations(bodies, softening: float = 1e-3):
    """Newton-Gravitation in G=1-Einheiten mit Plummer-Weichung eps.
    Symmetrische paarweise Summation -> exakte Impulserhaltung Sum m_i a_i = 0."""
    n = len(bodies)
    a = np.zeros((n, 3), dtype=float)
    eps2 = softening * softening
    for i in range(n):
        pi, mi = bodies[i].pos, bodies[i].mass
        for j in range(i + 1, n):
            d = bodies[j].pos - pi
            inv_r3 = (float(d @ d) + eps2) ** (-1.5)
            a[i] += bodies[j].mass * inv_r3 * d
            a[j] -= mi * inv_r3 * d
    return a


def min_dynamical_timescale(bodies, softening: float = 1e-3) -> float:
    """Kleinste paarweise Freifall-/Vorbeiflug-Zeitskala im System."""
    n = len(bodies)
    if n < 2:
        return np.inf
    eps2 = softening * softening
    tau_min = np.inf
    for i in range(n):
        for j in range(i + 1, n):
            dr = bodies[j].pos - bodies[i].pos
            dv = bodies[j].vel - bodies[i].vel
            r = np.sqrt(float(dr @ dr) + eps2)
            v = float(np.linalg.norm(dv))
            m_pair = max(bodies[i].mass + bodies[j].mass, 1e-12)
            t_ff = np.sqrt((r ** 3) / m_pair)
            t_fly = r / (v + 1e-12)
            tau = min(t_ff, t_fly)
            if tau < tau_min:
                tau_min = tau
    return float(tau_min)


def leapfrog_step(bodies, dt: float, softening: float = 1e-3):
    """Velocity-Verlet (symplektisch, KDK): Energie driftet nicht systematisch."""
    a = accelerations(bodies, softening)
    for b, ai in zip(bodies, a):
        b.pos += b.vel * dt + 0.5 * ai * (dt * dt)
    a_new = accelerations(bodies, softening)
    for b, ai, a0 in zip(bodies, a_new, a):
        b.vel += 0.5 * (ai + a0) * dt


def adaptive_leapfrog_step(bodies, dt: float, softening: float = 1e-3,
                           eta: float = 0.02, max_substeps: int = 256) -> int:
    """Symplektischer Velocity-Verlet mit adaptiver Unterteilung fuer hohe Massen
    (1 .. 10^6 M☉) und enge Slingshot-Vorbeifluege.

    Im glatten Orbit bleibt n_sub == 1 (exaktes konstantes dt). Bei schnellen
    Annaeherungen oder grossen Massen wird dt in n_sub feine KDK-Schritte
    unterteilt (wiederverwendetes a -> n_sub + 1 Kraftauswertungen).
    """
    if len(bodies) < 2:
        for b in bodies:
            b.pos += b.vel * dt
        return 1
    tau = min_dynamical_timescale(bodies, softening)
    dt_safe = eta * tau
    if dt <= dt_safe or not np.isfinite(dt_safe) or dt_safe <= 0.0:
        n_sub = 1
    else:
        n_sub = int(min(max_substeps, np.ceil(dt / dt_safe)))
    h = dt / n_sub
    half_h = 0.5 * h
    a = accelerations(bodies, softening)
    for _ in range(n_sub):
        for b, ai in zip(bodies, a):
            b.vel += half_h * ai
            b.pos += h * b.vel
        a = accelerations(bodies, softening)
        for b, ai in zip(bodies, a):
            b.vel += half_h * ai
    return n_sub


def merge_colliding_bodies(bodies, trails=None, apply_mass_defect: bool = True):
    """Prueft paarweise Kollisionen (unabhaengig von Exaggeration) und fuehrt
    Verschmelzungen index-sicher durch.

    Rueckgabe: Liste von Merger-Event-Dicts (fuer GW-Burst & Diagnose-Log).
    """
    events = []
    merged = True
    while merged and len(bodies) >= 2:
        merged = False
        best_pair = None
        best_dist = np.inf
        for i in range(len(bodies)):
            for j in range(i + 1, len(bodies)):
                dist = float(np.linalg.norm(bodies[i].pos - bodies[j].pos))
                r_thresh = collision_radius(bodies[i].mass) + collision_radius(bodies[j].mass)
                if dist < r_thresh and dist < best_dist:
                    best_dist = dist
                    best_pair = (i, j)
        if best_pair is not None:
            i, j = best_pair
            a, b = bodies[i], bodies[j]
            m_before = a.mass + b.mass
            f_rad = gr_radiated_mass_fraction(a.mass, b.mass)
            m_rad = m_before * f_rad
            m_after = m_before - m_rad if apply_mass_defect else m_before
            com_pos = (a.mass * a.pos + b.mass * b.pos) / m_before
            com_vel = (a.mass * a.vel + b.mass * b.vel) / m_before
            r_rel = b.pos - a.pos
            v_rel = b.vel - a.vel
            mu = (a.mass * b.mass) / m_before
            l_orb = mu * np.cross(r_rel, v_rel)
            remnant = Body(
                f"{a.name}+{b.name}",
                m_after,
                com_pos,
                com_vel,
                eating=(a.eating or b.eating),
            )
            # Immer erst groesseren Index j entfernen, dann i ersetzen!
            bodies.pop(j)
            bodies[i] = remnant
            if trails is not None and j < len(trails):
                trails.pop(j)
                if i < len(trails):
                    trails[i] = [com_pos.copy()]
            events.append({
                "name_a": a.name,
                "name_b": b.name,
                "name_new": remnant.name,
                "pos": com_pos.copy(),
                "m_before": m_before,
                "m_after": m_after,
                "m_radiated": m_rad,
                "f_rad": f_rad,
                "L_orb": l_orb,
                "v_rel": float(np.linalg.norm(v_rel)),
                "r_sep": best_dist,
            })
            merged = True
    return events


def total_energy(bodies, softening: float = 1e-3) -> float:
    e = sum(0.5 * b.mass * float(b.vel @ b.vel) for b in bodies)
    eps2 = softening * softening
    for i in range(len(bodies)):
        for j in range(i + 1, len(bodies)):
            d = bodies[i].pos - bodies[j].pos
            e -= bodies[i].mass * bodies[j].mass / np.sqrt(float(d @ d) + eps2)
    return float(e)


def total_momentum(bodies):
    if not bodies:
        return np.zeros(3, dtype=float)
    return sum((b.mass * b.vel for b in bodies), np.zeros(3, dtype=float))


def total_angular_momentum(bodies):
    """Gesamtdrehimpuls L = Sum m_i (r_i x v_i) um den Schwerpunkt."""
    if not bodies:
        return np.zeros(3, dtype=float)
    com = center_of_mass(bodies)
    v_com = total_momentum(bodies) / sum(b.mass for b in bodies)
    return sum((b.mass * np.cross(b.pos - com, b.vel - v_com) for b in bodies),
               np.zeros(3, dtype=float))


def center_of_mass(bodies):
    if not bodies:
        return np.zeros(3, dtype=float)
    m = sum(b.mass for b in bodies)
    return sum((b.mass * b.pos for b in bodies), np.zeros(3, dtype=float)) / m


def time_scale_factor(masses, m_ref_total: float = 30.0) -> float:
    """Normierungsfaktor sqrt(M_ref / M_tot) fuer gleichmaessige Umlaufgeschwindigkeit
    in Echtzeit ueber 6 Groessenordnungen (1 .. 10^6 M☉)."""
    mt = max(float(sum(masses)), 1e-6)
    return float(np.sqrt(m_ref_total / mt))


def predict_trajectories(bodies, n_steps: int = 160, dt_step: float = 0.08,
                         softening: float = 1e-3):
    """Integriert eine Kopie der Koerper kurz voraus fuer die 3D-Bahnvorschau.

    Bricht eine Einzelspur sauber ab, falls unterwegs eine Kollision auftritt.
    Rueckgabe: Liste aus (K, 3) float32-Arrays (je ein Array pro aktuellem BH).
    """
    n = len(bodies)
    if n == 0:
        return []
    sim = [b.copy() for b in bodies]
    paths = [[b.pos.copy()] for b in sim]
    active = list(range(n))
    for _ in range(n_steps):
        adaptive_leapfrog_step(sim, dt_step, softening=softening, eta=0.05, max_substeps=16)
        # Stoppe Vorschau bei Kollision, statt unphysikalisch durchzuschiessen
        collided = False
        for i in range(len(sim)):
            for j in range(i + 1, len(sim)):
                dist = float(np.linalg.norm(sim[i].pos - sim[j].pos))
                if dist < collision_radius(sim[i].mass) + collision_radius(sim[j].mass):
                    collided = True
                    break
            if collided:
                break
        for idx_orig, b in zip(active, sim):
            paths[idx_orig].append(b.pos.copy())
        if collided:
            break
    return [np.asarray(p, dtype=np.float32) for p in paths]


def figure8_period(mass_each: float, scale: float) -> float:
    """Exakte Umlaufperiode der skalierten Figure-8-Loesung bei gleichen Massen."""
    r0 = np.hypot(_FIG8_X1, _FIG8_Y1)
    s = scale / r0
    return float(FIGURE8_PERIOD_UNIT * np.sqrt((s ** 3) / max(mass_each, 1e-12)))


def _center_system(masses, pos, vel):
    """Verschiebt Positionen auf Schwerpunkt=0 und Geschwindigkeiten auf Gesamtimpuls=0."""
    mt = float(sum(masses))
    com = sum((m * q for m, q in zip(masses, pos)), np.zeros(3)) / mt
    mom = sum((m * u for m, u in zip(masses, vel)), np.zeros(3)) / mt
    return [q - com for q in pos], [u - mom for u in vel]


def initial_conditions(preset: str, masses, scale: float = 15.0, seed: int = 42):
    """Startbedingungen (G=1). Massen in Sonnenmassen, Positionen in Szeneneinheiten.

    - 'figure8': Exakte Chenciner-Montgomery-Loesung (korrekt skaliert:
      r -> s*r, v -> sqrt(m/s)*v). Periodisch bei gleichen Massen; bei ungleichen
      Massen chaotisch (Schwerpunkt/Impuls exakt null).
    - 'triangle': Exakte Lagrange-Dreieckskonfiguration im Schwerpunkt fuer
      beliebige Massenverhaeltnisse, plus energieerhaltende 3D-Neigung ->
      echt dreidimensional, garantiert gebunden (E < 0).
    - '3d': Wie 'triangle', zusaetzlich zufaellig in 3D orientiert (SO(3)).
    - 'random': Zufaellige 3D-Konfiguration, garantiert gebunden & COM=0, P=0.
    """
    masses = [float(m) for m in masses]
    rng = np.random.default_rng(seed)
    mt = sum(masses)

    if preset == "figure8":
        r0 = np.hypot(_FIG8_X1, _FIG8_Y1)
        s = scale / r0
        m_ref = mt / len(masses)
        v_scale = np.sqrt(m_ref / s)
        p = [
            np.array([-_FIG8_X1, -_FIG8_Y1, 0.0]) * s,
            np.array([_FIG8_X1, _FIG8_Y1, 0.0]) * s,
            np.zeros(3),
        ]
        v3 = np.array([_FIG8_VX3, _FIG8_VY3, 0.0]) * v_scale
        v = [-0.5 * v3, -0.5 * v3, v3.copy()]
        p, v = _center_system(masses, p, v)
        return [Body(f"BH{i+1}", m, q, u) for i, (m, q, u) in enumerate(zip(masses, p, v))]

    # Gleichseitiges Dreieck mit Seitenlaenge L = sqrt(3) * scale
    r = float(scale)
    L = np.sqrt(3.0) * r
    pos = [
        np.array([r, 0.0, 0.0]),
        np.array([-0.5 * r, 0.5 * L, 0.0]),
        np.array([-0.5 * r, -0.5 * L, 0.0]),
    ]
    # Erst exakt in den Schwerpunkt verschieben (wichtig fuer ungleiche Massen!)
    com = sum((m * q for m, q in zip(masses, pos)), np.zeros(3)) / mt
    pos = [q - com for q in pos]

    # Exakte Lagrange-Winkelgeschwindigkeit fuer beliebige Massen: omega = sqrt(G*M_tot / L^3)
    omega = np.sqrt(mt / (L ** 3))
    axis = np.array([0.0, 0.0, 1.0])
    vel = [np.cross(omega * axis, q) for q in pos]

    if preset in ("3d", "random"):
        A = rng.normal(size=(3, 3))
        Q, _ = np.linalg.qr(A)
        if np.linalg.det(Q) < 0:
            Q[:, 0] *= -1.0  # eigentliche Rotation in SO(3)
        pos = [Q @ q for q in pos]
        vel = [Q @ u for u in vel]
        axis = Q[:, 2]

    # Energie-schonende 3D-Neigung: Geschwindigkeitsvektoren leicht aus der
    # Bahnebene kippen (erhaelt |v_i| -> System bleibt bei jedem Massenverhaeltnis gebunden!)
    tilt_angles = [0.42, -0.42, 0.0] if preset != "random" else rng.uniform(-0.55, 0.55, size=3)
    rad_kicks = [0.12, -0.10, -0.02] if preset != "random" else rng.uniform(-0.22, 0.22, size=3)
    new_vel = []
    for q, u, ang, rk in zip(pos, vel, tilt_angles, rad_kicks):
        speed = float(np.linalg.norm(u))
        if speed > 1e-12:
            u_hat = u / speed
            u_tilted = speed * (np.cos(ang) * u_hat + np.sin(ang) * axis)
            q_norm = float(np.linalg.norm(q))
            if q_norm > 1e-12:
                u_tilted = u_tilted + (rk * speed) * (q / q_norm)
            new_vel.append(u_tilted)
        else:
            new_vel.append(u.copy())
    vel = new_vel

    if preset == "random":
        # Zusaetzliche leichte zufaellige Positionsvariation
        pos = [q * rng.uniform(0.82, 1.18) + rng.normal(0.0, 0.08 * r, size=3) for q in pos]

    pos, vel = _center_system(masses, pos, vel)
    bodies = [Body(f"BH{i+1}", m, q, u) for i, (m, q, u) in enumerate(zip(masses, pos, vel))]

    # Sicherheitspruefung: fuer gebundene Startkonfigurationen E < -0.15*|U| gewaehrleisten
    k_en = sum(0.5 * b.mass * float(b.vel @ b.vel) for b in bodies)
    u_en = total_energy(bodies) - k_en  # negativ
    if u_en < 0.0 and k_en > 0.80 * abs(u_en):
        factor = np.sqrt(0.65 * abs(u_en) / max(k_en, 1e-12))
        for b in bodies:
            b.vel *= factor

    return bodies
