# ANWEISUNG — Drei Schwarze Löcher: Dreikörper-Simulation

> Verbindliche Projektanweisung für jeden Agenten, der an diesem Ordner arbeitet.
> Stand: Fundament + MVP v0.1.0 angelegt und getestet. Kein Feature ohne Rückgriff
> auf die Abschnitte 3–6 hierin einbauen.

## 1. Auftrag (vom Nutzer)

- Drei Schwarze Löcher umrunden einander (Dreikörper-System).
- **Masse jeder BH einstellbar** (Sliders, 1 … 10⁶ Sonnenmassen).
- BHs müssen **sichtbar** sein → vor Sternenhintergrund, mit Akkretionsscheibe.
- Szene **live von allen Seiten** wie in einem CAD-System betrachtbar
  (Orbit / Zoom / Pan, Ansichten Front/Oben/Seite, Fokussieren).
- Bewusst akzeptiert: **Drei Körper haben keine stabilen Bahnen** → das Tool zeigt
  chaotisches Verhalten, Kollisionen/Verschmelzungen — das ist kein Bug.

## 2. Entscheidungen (warum so)

| Frage | Entscheidung | Begründung |
|---|---|---|
| Technologie | Python 3.12, PyQt6 + PyOpenGL, NumPy (kein Web/Node) | Alle Pakete bereits installiert, RTX 3090 vorhanden, sofort lauffähig. |
| Rendering | Fixed-Pipeline OpenGL, `QOpenGLWindow` + `createWindowContainer` | `QOpenGLWidget` fehlt in dieser PyQt6-Build (verifiziert). |
| Hintergrund | Prozedurale Sterne (deterministischer Seed), keine externen Assets | Keine Downloads, reproduzierbar. |
| Physik | Newton-Gravitation, Velocity-Verlet (symplektisch), G=1-Einheiten, Plummer-Weichung | Energie driftet nicht systematisch; Weichung verhindert Singularität bei Naeherungen. |
| Sichtbarkeit | `visual_radius = 0.55 · (M/M☉)^(1/3) · Exaggeration` | Echte r_s (Sonne 3 km) wären bei astronomischen Szenen unsichtbar. Sichtradius ≠ Physik — Dynamik nutzt nur Massen. |
| Andere Agents? | **Nein, ein Agent genügt.** | Physik/Render/UI sind ein Prozess, kein Parallelisierungs- oder Spezialwissen-Gewinn durch Sub-Agents. Rollen (Physik, Grafik, UI, QA) werden nacheinander im selben Kontext erledigt. Ausnahme: falls später GPU-Ray-Tracing (Lensing) kommt → eigener Agent für Shader. |

## 3. Recherche-Ergebnisse (verifiziert, mit Quellen)

- **Dreikörperproblem**: keine allgemeine geschlossene Lösung; Differentialgleichungen
  nicht integrierbar; für die meisten Anfangswerte chaotisch, nur numerisch
  vorhersagbar. Ausnahmen: periodische Speziallösungen, z. B. Figure-8
  (Chenciner & Montgomery 2000).
  Quelle: https://en.wikipedia.org/wiki/Three-body_problem
- **Schwarzschild-Radius**: `r_s = 2GM/c²`; Sonne ≈ 3,0 km, Erde ≈ 9 mm.
  Quelle: https://en.wikipedia.org/wiki/Schwarzschild_radius
- **Photonsphäre** (Schwarzschild): `r = 3GM/c² = 1.5·r_s` (unstabile Photon-Orbit).
  **ISCO**: `r = 6GM/c² = 3·r_s`. Quelle: https://en.wikipedia.org/wiki/Photon_sphere
- **Visualisierung**: NASA-SVS zeigt qualitativ korrekte Linseneffekte ohne volle
  GR-Ray-Tracing-Codes — das MVP nutzt diese Annäherung (Glow-Ring + Scheibe).
  Quelle: https://science.nasa.gov/svs/black-hole-accretion-disk-visualization/

## 4. Architektur (Dateien)

```
blackhole/
  physics.py      # rs, visual_radius, Body, Beschleunigungen, Leapfrog,
                  # Energie/Impuls/Schwerpunkt, Startbedingungen (figure8 planar; triangle/3d/random mit z- + Radial-Kick -> echt 3D, gegenseitig)
  starfield.py    # 6000 Sterne, prozedural, Seed 7, Kugel r=900
  app.py          # SceneWidget (QOpenGLWindow): Kamera (CAD), Scheiben, Trails,
                  # MainWindow: Parameter-Panel, Simulation, Kollision->Verschmelzung
  __init__.py
tests/test_physics.py   # rs-Sonne, Skalarität, Energie-Erhaltung, Schwerpunkt
run.sh, requirements.txt, README.md
```

## 5. Bedienung

- Start: `./run.sh` · Headless-Physiktest: `./run.sh --smoke` · Tests: `python3 -m pytest tests/` (pytest fehlt lokal → manuell ausführbar)
- **Linke Maustaste** = Orbitieren, **rechte/mittlere** = Pan, **Mausrad** = Zoom
- Tasten: `1` Front · `2` Oben · `3` Seite · `F` BH fokussieren · `Leertaste` Pause · `R` Reset
- Panel: Massen-Slider (logarithmisch, Anzeige in M☉), Exaggeration, dt/Subschritte,
  Schalter: pro BH „frisst (Scheibe)" (Standard AUS — ohne Akkretion ist das Loch
  schwarz, sichtbar nur die Linsung des Himmels; Befunde: agents/astro-scheiben.md),
  Gravitationswellen (Bildverzerrung durch expandierende Wellenfronten im
  Sky-Shader + Strain-Plot h₊/h×, Standard AN;
  `blackhole/waves.py`: Quadrupolformel aus den echten Positionen, Burst + Ringdown
  bei Verschmelzung; Befunde: agents/gravitationswellen.md — Anzeige-Modell ohne
  Energie-Rückwirkung, `C_VIS=8` Szenen-Einheiten/Simulationszeit illustrativ),
  Raumnetz (verformte Gummimatte, Vertiefung ∝ Masse/Abstand, Standard AN),
  Bahnen/Sterne, Diagnose-Log (Energie, |p|, r_s, Photonsphäre, ISCO).
- Linsung im 3D-Richtungsraum (Sky-Shader): Wirbelzentrum sitzt exakt auf dem
  Loch, auch abseits der Blickachse; weicher Ausfall (smoothstep 3–8·r_e).

## 6. Bekannte Grenzen & geplante Erweiterungen

- Newton-Physik (kein Kerr/GR, kein Gravitationswellen-Verlust, keine relativistischen
  Korrekturen) — bewusst: Chaotische Dynamik ist das Thema.
- Kollisionen → Verschmelzung mit Impulserhaltung (Ereignis im Log).
- Nächste Schritte (in dieser Reihenfolge, wenn gewünscht): (a) echte GR-Lensing-
  Shader (Ray-Marching, NASA-Stil), (b) Speichern/Laden von Szenen (JSON),
  (c) Export als Video/GLB, (d) Zwei-BH + Testteilchen-Modus.

## 7. Akzeptanzkriterien (v0.1.0 — erfüllt)

- [x] `./run.sh --smoke` → `SMOKE OK`, Energie konstant, Schwerpunkt bei 0
- [x] GUI läuft fehlerfrei (leeres Log nach 5 s)
- [x] 4 Physik-Tests grün
- [x] Massen einstellbar, Sternenhintergrund, CAD-Kamera (Orbit/Zoom/Pan/Ansichten)

## 8. Qualitätsregeln für Folgearbeit

- Keine externen Assets ohne Lizenz-Prüfung; Sternenfeld bleibt prozedural.
- Jede neue Physik-Formel in `physics.py` mit Test in `tests/test_physics.py`.
- Nach jeder Änderung: `--smoke` + GUI-Start (5 s, Log leer) verifizieren.
- Keine Massen-Skalierung in der Dynamik verwechseln: `visual_radius` ist nur Grafik.
