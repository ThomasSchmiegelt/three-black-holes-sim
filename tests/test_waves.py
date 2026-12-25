import numpy as np
from blackhole.physics import Body, initial_conditions, adaptive_leapfrog_step
from blackhole.waves import (
    quadrupole_moment,
    quadrupole_second_derivative,
    tt_strain,
    WaveField,
)


def test_quadrupol_einzelkoerper_null():
    bs = [Body("BH1", 10.0, np.zeros(3), np.zeros(3))]
    assert np.allclose(quadrupole_moment(bs), 0.0)
    assert np.allclose(quadrupole_second_derivative(bs), 0.0)


def test_quadrupol_tracefrei():
    bs = initial_conditions("triangle", [10.0, 20.0, 30.0], scale=15.0)
    assert abs(np.trace(quadrupole_moment(bs))) < 1e-9
    assert abs(np.trace(quadrupole_second_derivative(bs))) < 1e-9


def test_analytisches_qddot_zirkulaere_binaere():
    """Exakter Vergleich der analytischen Q_ddot-Formel mit der bekannten
    Zweikoerper-Kreisbahn-Loesung (face-on vs. edge-on Polarisation)."""
    m = 10.0
    R = 10.0
    om = np.sqrt(2.0 * m / (2.0 * R) ** 3)
    b1 = Body("A", m, [R, 0.0, 0.0], [0.0, om * R, 0.0])
    b2 = Body("B", m, [-R, 0.0, 0.0], [0.0, -om * R, 0.0])
    Qdd = quadrupole_second_derivative([b1, b2], softening=0.0)
    expected_hp = -8.0 * m * (R ** 2) * (om ** 2)
    hp_face, hx_face = tt_strain(Qdd, np.array([0.0, 0.0, 1.0]))
    assert abs(hp_face - expected_hp) < 1e-10
    assert abs(hx_face) < 1e-10
    hp_edge, hx_edge = tt_strain(Qdd, np.array([1.0, 0.0, 0.0]))
    assert abs(abs(hp_edge) - 0.5 * abs(expected_hp)) < 1e-10
    assert abs(hx_edge) < 1e-10


def test_strain_endlich_und_kein_dt_spike():
    wf = WaveField()
    bs = initial_conditions("triangle", [10.0, 10.0, 10.0], scale=15.0)
    for dt in (0.008, 0.002, 0.0005, 0.008):
        adaptive_leapfrog_step(bs, dt)
        wf.sample(bs, dt)
    hp, hx = wf.strain(np.array([0.0, 0.0, 1.0]))
    assert np.isfinite(hp) and np.isfinite(hx) and (abs(hp) + abs(hx)) > 0


def test_burst_ringdown_inklination_und_cleanup():
    wf = WaveField()
    wf.emit_burst(np.zeros(3), 30.0, l_orb=np.array([0.0, 0.0, 1.0]), v_rel=2.0, r_sep=1.0)
    for _ in range(60):
        wf.sample([Body("M", 30.0, np.zeros(3), np.zeros(3))], 0.008)
    rings = wf.live_rings()
    assert rings and all(0 < r < 160 for _, r, _ in rings)
    # Face-on: beide Polarisationen aktiv; Edge-on: h_x verschwindet!
    hp_face, hx_face = wf.strain(np.array([0.0, 0.0, 1.0]))
    hp_edge, hx_edge = wf.strain(np.array([1.0, 0.0, 0.0]))
    assert np.isfinite(hp_face) and np.isfinite(hx_face)
    assert abs(hx_edge) < 1e-9
    # Nach ausreichend langer Zeit werden alte Ringe bereinigt (kein Leak)
    wf.sim_t += 100.0
    assert wf.active_bursts() == []
    assert wf.rings == []


def test_retarded_grid_ripple_quadrupol():
    wf = WaveField()
    bs = initial_conditions("triangle", [10.0, 10.0, 10.0], scale=15.0)
    # Genuegend Simulationszeit laufen lassen, damit die Wellenfront r=35 erreicht
    for _ in range(600):
        adaptive_leapfrog_step(bs, 0.01)
        wf.sample(bs, 0.01)
    r = np.array([20.0, 20.0, 20.0, 20.0])
    phi = np.array([0.0, np.pi / 2, np.pi, 3 * np.pi / 2])
    qp, qc = wf.retarded_grid_ripple(r, phi, wavelength=16.0)
    # Spin-2-Symmetrie: ripple(phi + pi) == ripple(phi) und ripple(phi + pi/2) == -ripple(phi)
    assert abs(qp[0] - qp[2]) < 1e-5
    assert abs(qp[0] + qp[1]) < 1e-5
    assert abs(qc[0] - qc[2]) < 1e-5
    assert abs(qc[0] + qc[1]) < 1e-5
    # Echte lokale Verzerrung statt starrer Verschiebung: Vorzeichenwechsel ueber lambda/2
    r_line = np.linspace(12.0, 32.0, 80)
    qp_rad, _ = wf.retarded_grid_ripple(r_line, np.zeros_like(r_line), wavelength=16.0)
    assert np.max(qp_rad) > 0.02 and np.min(qp_rad) < -0.02
    # Fernfeld-Abnahme: ganz aussen (r=50) klingt die Welle sauber auf 0 ab
    qp_far, qc_far = wf.retarded_grid_ripple(np.array([50.0]), np.array([0.0]), wavelength=16.0)
    assert abs(qp_far[0]) < 1e-6 and abs(qc_far[0]) < 1e-6
