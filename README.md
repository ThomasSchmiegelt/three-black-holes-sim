# Three Black Holes — Interaktive 3D-Dreikörper- & GR-Linsungssimulation

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.12+](https://img.shields.io/badge/Python-3.12%2B-3776AB.svg)](https://www.python.org/)
[![OpenGL](https://img.shields.io/badge/OpenGL-GLSL%20Ray--Marching-5586A4.svg)](https://www.opengl.org/)

Eine interaktive 3D-Simulation dreier einander umkreisender Schwarzer Löcher mit **echter 3-Körper-Schwarzschild-Nullgeodäten-Integration im GLSL-Fragment-Shader**, volumetrischen relativistischen Akkretionsscheiben, analytischen Gravitationswellen, gekrümmtem 3D-Raumgitter, CAD-Kamera (Z-up) und automatischem CSV-Analyseprotokoll.

![GUI-Übersicht mit 3 Schwarzen Löchern, 3D-Raumgitter, Bahnen sowie Live-Strain- und Abstandsgraphen](docs/images/05_gui_overview.png)

---

## Highlights & Galerie

| Nahaufnahme: Volumetrische Gargantua-/Luminet-Scheibe | Gegenseitige Mehrkörper-Linsung (NASA-2021-Effekt) |
|---|---|
| ![Nahaufnahme einer volumetrischen Akkretionsscheibe mit Vorderbrücke, Luminet-Rückseitenbogen und Photonenring](docs/images/02_gargantua_closeup.png) | ![Zweites Schwarzes Loch mit Akkretionsscheibe direkt hinter einem vorderen dunklen Schwarzen Loch](docs/images/04_mutual_binary_lensing.png) |

| Reine Schatten + Einstein-Linsung vor 3D-Milchstraße | Chaotische 3D-Dynamik mit Bahnen & Raumgitter |
|---|---|
| ![Drei nicht-akkretierende Schwarze Löcher mit exakten Einstein-Ringen, Sekundärbildern und 3D-Raumgitter](docs/images/03_dark_lensing_einstein.png) | ![Drei akkretierende Schwarze Löcher im 3D-Raumgitter mit farbigen Spuren und gestrichelten Vorausbahnen](docs/images/01_three_black_holes_3d.png) |

---

## Physikalische & technische Merkmale

### 1. Dreikörper-Bahndynamik (`blackhole/physics.py`)
- **Adaptiver symplektischer Integrator (`adaptive_leapfrog_step`):** Velocity-Verlet (KDK) mit paarweiser Freifall-/Vorbeiflug-Zeitskalenkontrolle — energieerhaltend von $1\,M_\odot$ bis $10^6\,M_\odot$ und bei engen Slingshots.
- **Startkonfigurationen:**
  - `triangle` — exakte Lagrange-Dreieckskonfiguration im Schwerpunkt für beliebige Massenverhältnisse + energieerhaltende 3D-Neigung (garantiert gebunden, $E < 0$).
  - `3d` — frei in $SO(3)$ orientierte 3D-Startkonfiguration.
  - `figure8` — exakte Chenciner-Montgomery/Simó-Lösung (korrekt skaliert $\vec{r}\mapsto s\vec{r},\,\vec{v}\mapsto\sqrt{m/s}\,\vec{v}$, periodisch bei gleichen Massen).
  - `random` — chaotische, garantiert gebundene 3D-Konfiguration.
- **Verschmelzungen:** Physikalische Capture-Prüfung (streng unabhängig von grafischer `Exaggeration`), Impulserhaltung und relativistischer GW-Massendefekt nach Numerical-Relativity-Fit ($\Delta M_{\text{GW}} \approx 3{,}59\,\%$ bei gleichen nicht-rotierenden BHs).
- **GR-Diagnosegrößen pro BH:** Schwarzschild-Radius $r_s = \frac{2GM}{c^2}$, Photonsphäre $r_{\text{ph}} = 1{,}5\,r_s$, Schattenradius $b_{\text{crit}} = \frac{3\sqrt{3}}{2}r_s \approx 2{,}598\,r_s$ und ISCO $r_{\text{ISCO}} = 3\,r_s$.

### 2. Echtzeit-GR-Geodäten-Raymarcher (`blackhole/app.py`)
- **Exakte Schwarzschild-Nullgeodäten** für alle drei Schwarzen Löcher gleichzeitig im GLSL-Fragment-Shader:
  $$\frac{d^2 \vec{r}}{d\lambda^2} = -\frac{3}{2} \sum_{i=1}^{N} r_{s,i}^{\text{vis}}\, \frac{|\vec{d}_i \times \vec{v}|^2}{|\vec{d}_i|^5}\,\vec{d}_i$$
- Erzeugt ohne Approximation oder Billboards automatisch:
  - exakten Schatten ($b_{\text{crit}} = 2{,}598\,r_s$) und Photonenring ($r_{\text{ph}} = 1{,}5\,r_s$),
  - Einstein-Ringe und invertierte Sekundärbilder von Milchstraße, Sternen, 3D-Gitter und Bahnen,
  - **volumetrische Shakura-Sunyaev-Akkretionsscheiben** mit endlicher Dicke $H(r)$, differenzieller Kepler-Rotation ($\Omega \propto r^{-3/2}$), relativistischem Doppler-Beaming, Gravitations-Rotverschiebung, ACES-Filmic HDR Tone-Mapping und **Luminet-Rückseitenbögen** oben/unten um den Schatten,
  - **gegenseitige Mehrkörper-Linsung**, wenn ein Schwarzes Loch hinter einem anderen vorbeizieht.

### 3. Gravitationswellen (`blackhole/waves.py`)
- **Exakte analytische zweite Ableitung des Quadrupolmoments:**
  $$\ddot{Q}_{ij} = \sum_a m_a \left(2 v_a^i v_a^j + x_a^i a_a^j + a_a^i x_a^j - \frac{2}{3}\left(|\vec{v}_a|^2 + \vec{x}_a \cdot \vec{a}_a\right)\delta_{ij}\right)$$
  (rauschfrei, `dt`-unabhängig, kein künstlicher Merger-Spike).
- **Transverse-Traceless Projektion** auf die Kamera-Sichtachse $\to$ Live-Plot $h_+$ (Cyan) / $h_\times$ (Magenta).
- **Schwarzschild-$(l=2,m=2)$-QNM-Ringdown** bei Verschmelzungen ($Q \approx 2{,}10$, inklinationsabhängige Polarisation) + **Spin-2-Scherung** im Hintergrund-Shader + lokale 3D-Gezeitenverzerrung im Raumgitter.
- *Transparenter Hinweis:* Das Gravitationswellen-Modell ist ein Anzeige-Modell ohne Strahlungsrückwirkung (keine Peters-Energieabfuhr) auf die Newton-Dynamik.

### 4. 3D-Raumgitter, Bahnen, Sternenhimmel & Analyse-Export
- **Echtes 3D-Raumgitter** (X/Y/Z) mit exakter Fixpunkt-Zentrierung $\vec{p}'(\vec{r}_k) = \vec{r}_k$ auf jedem Schwarzen Loch — auch bei dichten Vorbeiflügen kein Versatz.
- **Farbcodierte 3D-Bahnen** (zurückgelegte Spur + gestrichelte **Vorausbahnen** per `predict_trajectories`), einzeln schaltbar.
- **Live-Abstandsgraph (`DistancePlot`)** für $d_{12}$, $d_{23}$ und $d_{13}$.
- **Prozeduraler unendlich ferner 3D-Sternenhimmel** (`blackhole/starfield.py`, 4096×2048 equirectangular, 22.000 Sterne, 3D-Milchstraße mit Staubband & galaktischem Kern, beim ersten Start automatisch gecacht).
- **CSV-Analyse-Recorder (`blackhole/analysis.py`):** Schreibt auf Wunsch alle physikalischen Zeitreihen (Energie, Drift, Impuls, Drehimpuls, Schwerpunkt, Paarabstände, $h_+/h_\times$, Positionen/Geschwindigkeiten, `RESET`/`MASS_CHANGE`/`MERGER`-Events) automatisch unter `analyse/lauf_*.csv` mit.

---

## Installation & Start

Voraussetzungen: Python 3.12+ und eine OpenGL-fähige GPU.

```bash
git clone https://github.com/ThomasSchmiegelt/three-black-holes-sim.git
cd three-black-holes-sim
pip install -r requirements.txt

# GUI starten
./run.sh

# Headless-Physiktest
./run.sh --smoke
```

### Tests ausführen
```bash
python3 -m pytest tests/
# oder ohne pytest:
python3 -c "import tests.test_physics as tp, tests.test_waves as tw; [getattr(m, f)() for m in (tp, tw) for f in sorted(dir(m)) if f.startswith('test_')]; print('OK')"
```

---

## Steuerung (CAD-Kamera, Z-up)

| Eingabe | Aktion |
|---|---|
| **Linke Maustaste ziehen** | Orbitieren |
| **Rechte / Mittlere Maustaste ziehen** | Pan (Verschieben) |
| **Mausrad** | Zoom (unbegrenzt, dynamische Clip- & Geodäten-Reichweite) |
| **`1` / `2` / `3`** | Ansichten: Front / Oben / Seite |
| **`A` oder `Pos1` (`Home`)** | **Fit All** — holt alle Schwarzen Löcher ins Bild zurück |
| **`F`** | Zyklisch auf `BH1 → BH2 → BH3 → Fit All` fokussieren & verfolgen |
| **`Leertaste`** | Pause / Weiter |
| **`R`** | Reset mit aktuellen Parametern |

---

## Projektstruktur

```text
blackhole/
  physics.py      # Newton-Dreikörper-Dynamik, adaptiver Leapfrog, Figure-8/Lagrange, Merger, GR-Radien
  waves.py        # Analytisches Q_ddot_ij, TT-Strain h+/h×, QNM-Ringdown, 3D-Gezeitenwelle
  starfield.py    # Prozedurale 3D-Milchstraße (4096×2048 equirectangular, Z-up)
  analysis.py     # Fortlaufender CSV-Analyse-Recorder (analyse/*.csv)
  app.py          # PyQt6 + PyOpenGL GUI, 3-BH-GR-Geodäten-Shader, 3D-Gitter, Plots
tests/
  test_physics.py # Physik-, Periodizitäts-, Merger-, FitAll-, 3D-Gitter- & CSV-Tests
  test_waves.py   # Analytische Quadrupol-, QNM- & Spin-2-Tests
docs/images/      # Screenshots für die Dokumentation
BEWERTUNG.md      # Physikalische & softwaretechnische Analyse / Audit
agents/           # Dokumentierte Astrophysik- & GR-Recherchen
```

---

## Lizenz

Veröffentlicht unter der **MIT-Lizenz** — siehe [LICENSE](LICENSE).
