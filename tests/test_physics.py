import numpy as np
from blackhole.physics import (
    Body,
    accelerations,
    adaptive_leapfrog_step,
    center_of_mass,
    collision_radius,
    figure8_period,
    gr_radiated_mass_fraction,
    initial_conditions,
    isco_radius_km,
    leapfrog_step,
    merge_colliding_bodies,
    photon_sphere_radius_km,
    schwarzschild_radius_km,
    shadow_radius_km,
    time_scale_factor,
    total_angular_momentum,
    total_energy,
    total_momentum,
    visual_radius,
)


def test_schwarzschild_sonne():
    assert abs(schwarzschild_radius_km(1.0) - 2.95) < 0.05   # ~2.95 km
    assert abs(photon_sphere_radius_km(1.0) - 1.5 * schwarzschild_radius_km(1.0)) < 1e-12
    assert abs(shadow_radius_km(1.0) - 1.5 * np.sqrt(3.0) * schwarzschild_radius_km(1.0)) < 1e-12
    assert abs(isco_radius_km(1.0) - 3.0 * schwarzschild_radius_km(1.0)) < 1e-12


def test_schwarzschild_skalar():
    assert abs(schwarzschild_radius_km(10) - 10 * schwarzschild_radius_km(1)) < 1e-9


def test_leapfrog_energie_stabil():
    bs = initial_conditions("figure8", [10.0, 10.0, 10.0], scale=15.0)
    e0 = total_energy(bs)
    assert e0 < 0.0  # Figure-8 muss gebunden sein!
    for _ in range(500):
        leapfrog_step(bs, 0.001)
    assert abs(total_energy(bs) - e0) / abs(e0) < 1e-3


def test_figure8_exakt_periodisch():
    """Verifiziert exakte Chenciner-Montgomery-Periodizitaet ueber 1 volle Periode."""
    bs = initial_conditions("figure8", [10.0, 10.0, 10.0], scale=15.0)
    p0 = [b.pos.copy() for b in bs]
    v0 = [b.vel.copy() for b in bs]
    e0 = total_energy(bs, softening=0.0)
    assert e0 < 0.0
    T = figure8_period(10.0, 15.0)
    n = 2000
    dt = T / n
    for _ in range(n):
        leapfrog_step(bs, dt, softening=0.0)
    pos_err = max(np.linalg.norm(b.pos - q0) for b, q0 in zip(bs, p0))
    vel_err = max(np.linalg.norm(b.vel - u0) for b, u0 in zip(bs, v0))
    assert pos_err < 1e-2, f"Figure-8 nicht periodisch: pos_err={pos_err}"
    assert vel_err < 1e-2, f"Figure-8 Geschw.-Fehler: vel_err={vel_err}"


def test_schwerpunkt_und_drehimpuls_erhalten():
    bs = initial_conditions("triangle", [10.0, 50.0, 100.0], scale=15.0)
    assert np.linalg.norm(center_of_mass(bs)) < 1e-12
    assert np.linalg.norm(total_momentum(bs)) < 1e-10
    assert total_energy(bs) < 0.0
    c0 = center_of_mass(bs)
    l0 = total_angular_momentum(bs)
    for _ in range(300):
        adaptive_leapfrog_step(bs, 0.005)
    assert np.linalg.norm(center_of_mass(bs) - c0) < 1e-6
    assert np.linalg.norm(total_angular_momentum(bs) - l0) < 1e-6


def test_triangle_3d_begrenzt_und_nicht_planar():
    bs = initial_conditions("triangle", [10.0, 10.0, 10.0], scale=15.0)
    e0 = total_energy(bs)
    for _ in range(2000):
        adaptive_leapfrog_step(bs, 0.01)
    assert max(abs(b.pos[2]) for b in bs) > 1.0
    assert all(np.linalg.norm(b.pos) < 60.0 for b in bs)
    assert abs(total_energy(bs) - e0) / abs(e0) < 0.01


def test_3d_gegenseitig_nicht_planar():
    bs = initial_conditions("3d", [10.0, 20.0, 30.0], scale=15.0)
    assert max(abs(b.pos[2]) for b in bs) > 1.0
    assert np.linalg.norm(center_of_mass(bs)) < 1e-12
    assert total_energy(bs) < 0.0


def test_hohe_massen_adaptiv_stabil():
    """Bei 10^6 M☉ darf der adaptive Integrator nicht explodieren (vorher ~20% Drift!)."""
    bs = initial_conditions("triangle", [1e6, 1e6, 1e6], scale=15.0)
    e0 = total_energy(bs)
    max_drift = 0.0
    for _ in range(300):
        adaptive_leapfrog_step(bs, 0.008)
        drift = abs(total_energy(bs) - e0) / abs(e0)
        if drift > max_drift:
            max_drift = drift
    assert max_drift < 0.005, f"Hohe-Massen-Drift zu gross: {max_drift:.2%}"


def test_extreme_massenverhaeltnisse_gebunden():
    for preset in ("triangle", "3d", "random"):
        bs = initial_conditions(preset, [10.0, 100.0, 1e5], scale=15.0)
        assert np.linalg.norm(center_of_mass(bs)) < 1e-10
        assert np.linalg.norm(total_momentum(bs)) < 1e-8
        assert total_energy(bs) < 0.0


def test_merger_nicht_benachbart_und_massendefekt():
    """Regressionstest fuer den kritischen Slice-Bug bei Kollision BH1(0)+BH3(2)."""
    b1 = Body("BH1", 30.0, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], eating=True)
    b2 = Body("BH2", 50.0, [20.0, 0.0, 0.0], [0.0, 2.0, 0.0], eating=False)
    b3 = Body("BH3", 30.0, [0.2, 0.0, 0.0], [-1.0, 0.0, 0.0], eating=False)
    bodies = [b1, b2, b3]
    trails = [[b1.pos.copy()], [b2.pos.copy()], [b3.pos.copy()]]
    evs = merge_colliding_bodies(bodies, trails, apply_mass_defect=True)
    assert len(evs) == 1
    assert len(bodies) == 2 and len(trails) == 2
    names = [b.name for b in bodies]
    assert "BH1+BH3" in names and "BH2" in names
    remnant = next(b for b in bodies if b.name == "BH1+BH3")
    bh2 = next(b for b in bodies if b.name == "BH2")
    assert remnant.eating is True
    assert abs(bh2.mass - 50.0) < 1e-12
    f_rad = gr_radiated_mass_fraction(30.0, 30.0)
    assert 0.03 < f_rad < 0.05  # ~3.59% fuer gleiche nicht-rotierende BHs
    assert abs(remnant.mass - 60.0 * (1.0 - f_rad)) < 1e-9
    # collision_radius darf nicht von visual_radius/exaggeration abhaengen
    assert collision_radius(10.0) < visual_radius(10.0, exaggeration=10.0)
    assert time_scale_factor([10.0, 10.0, 10.0]) == 1.0


def test_raumgitter_3d_isotrop_und_massennormiert():
    """Prueft, dass das 3D-Raumgitter in X, Y und Z isotrop zum BH hin
    kontrahiert, nicht invertiert und von 10 bis 10^6 M☉ skaleninvariant bleibt."""
    from blackhole.app import deform_3d_grid

    pts = np.array([
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 10.0],
        [0.0, 0.0, -10.0],
    ], dtype=np.float32)
    b_small = [Body("BH1", 10.0, [0.0, 0.0, 0.0], [0.0, 0.0, 0.0])]
    b_huge = [Body("BH1", 1e6, [0.0, 0.0, 0.0], [0.0, 0.0, 0.0])]
    d_small, s_small = deform_3d_grid(pts, b_small)
    d_huge, s_huge = deform_3d_grid(pts, b_huge)
    # Skalierungsinvarianz bei gleicher Massenverteilung (10 vs. 10^6 M☉)
    assert np.allclose(d_small, d_huge, atol=1e-5)
    # Kontraktion in allen 3 Dimensionen (0 < r' < r -> keine Invertierung!)
    r_after = np.linalg.norm(d_small, axis=1)
    assert np.all((r_after > 1.0) & (r_after < 9.5))
    # Isotrope Symmetrie in X, Y, +Z, -Z
    assert np.allclose(r_after, r_after[0], atol=1e-5)
    assert np.all((s_small > 0.0) & (s_small <= 1.0))


def test_raumgitter_3d_fixpunkt_bei_engen_bhs():
    """Auch wenn zwei BHs sehr dicht beieinander stehen, bleibt jede BH-Position
    ein exakter Fixpunkt des 3D-Raumgitters (kein Versatz zwischen Senke & BH)."""
    from blackhole.app import deform_3d_grid

    b1 = Body("BH1", 10.0, [0.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    b2 = Body("BH2", 50.0, [3.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    b3 = Body("BH3", 20.0, [1.5, 4.0, 1.0], [0.0, 0.0, 0.0])
    bh_pts = np.array([b1.pos, b2.pos, b3.pos], dtype=np.float32)
    deformed, _ = deform_3d_grid(bh_pts, [b1, b2, b3])
    assert np.allclose(deformed, bh_pts, atol=1e-6)


def test_predict_trajectories_unveraendert():
    from blackhole.physics import predict_trajectories

    bs = initial_conditions("triangle", [10.0, 10.0, 10.0], scale=15.0)
    p_before = [b.pos.copy() for b in bs]
    paths = predict_trajectories(bs, n_steps=50, dt_step=0.1)
    assert len(paths) == 3
    assert all(p.shape[1] == 3 and len(p) > 5 for p in paths)
    # Original-Koerper duerfen nicht veraendert werden
    for b, q in zip(bs, p_before):
        assert np.allclose(b.pos, q)


def test_fit_all_auch_bei_weit_entfernten_bhs():
    from blackhole.app import compute_fit_all

    bs = [
        Body("BH1", 10.0, [-10.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
        Body("BH2", 10.0, [10.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
        Body("BH3", 10.0, [2000.0, 400.0, -300.0], [0.0, 0.0, 0.0]),
    ]
    tgt, dist = compute_fit_all(bs, exaggeration=1.0, fov_deg=55.0, aspect=1.2)
    assert np.allclose(tgt, [995.0, 200.0, -150.0])
    # Alle 3 BHs muessen innerhalb des Sichtkegels liegen (max_r / dist < sin(half_fov))
    max_r = max(np.linalg.norm(b.pos - tgt) for b in bs)
    assert dist > max_r / np.sin(np.radians(27.5))


def test_analysis_recorder_csv():
    import csv, tempfile
    from blackhole.analysis import AnalysisRecorder, COLUMNS

    bs = initial_conditions("triangle", [10.0, 20.0, 30.0], scale=15.0)
    e0 = total_energy(bs)
    with tempfile.TemporaryDirectory() as tmp:
        rec = AnalysisRecorder(out_dir=tmp)
        path = rec.start_run("triangle", [10.0, 20.0, 30.0], 15.0, bs, e0)
        assert path is not None
        adaptive_leapfrog_step(bs, 0.01)
        rec.record(0.01, 0.02, bs, e0, 1.25, -0.75)
        rec.record(0.02, 0.04, bs[:2], e0, 2.0, 0.5, event="MERGER:BH1+BH2")
        rec.close()
        with open(path, "r", encoding="utf-8") as f:
            rows = list(csv.reader(f))
        assert rows[0] == COLUMNS
        assert len(rows) == 4  # Header + RESET + Sample + MERGER
        assert rows[1][-1].startswith("RESET(")
        assert rows[3][2] == "2" and rows[3][-1] == "MERGER:BH1+BH2"


def test_pairwise_distances_drei_und_zwei_koerper():
    from blackhole.app import pairwise_distances

    bs = [
        Body("BH1", 10.0, [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
        Body("BH2", 10.0, [3.0, 4.0, 0.0], [0.0, 0.0, 0.0]),
        Body("BH3", 10.0, [0.0, 0.0, 12.0], [0.0, 0.0, 0.0]),
    ]
    d12, d23, d13 = pairwise_distances(bs)
    assert abs(d12 - 5.0) < 1e-12
    assert abs(d23 - 13.0) < 1e-12
    assert abs(d13 - 12.0) < 1e-12
    assert pairwise_distances(bs[:2]) == (5.0, None, None)
    assert pairwise_distances(bs[:1]) == (None, None, None)





