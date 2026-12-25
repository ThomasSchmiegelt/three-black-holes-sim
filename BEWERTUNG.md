# Analyse, Physik-Bewertung & Verbesserungsplan — Drei Schwarze Löcher

> Gründliche fachliche und softwaretechnische Prüfung des Projekts `blackhole_gemini`
> (Stand vor Überarbeitung: `physics.py`, `waves.py`, `starfield.py`, `app.py`, `tests/`).

---

## 1. Gesamteindruck & Stärken

Die Grundarchitektur ist bemerkenswert kompakt (~1.200 Zeilen), modular getrennt (Physik, Gravitationswellen, Sternenhimmel, Rendering/UI) und dokumentiert ihre physikalischen Vereinfachungen (Newton-Dynamik in $G=1$-Einheiten, kein volles GR-Raytracing, Anzeige-GW-Modell ohne Strahlungsrückwirkung) überwiegend ehrlich. Positiv hervorzuheben sind:

- **Symplektischer Integrator** (Velocity-Verlet / Leapfrog) statt Euler.
- **Physikalisch richtige Standardentscheidung** (`agents/astro-scheiben.md`): Ein nicht-akkretierendes Schwarzes Loch hat keine Scheibe — es ist schwarz und nur über die Gravitationslinsung des Hintergrunds sichtbar.
- **Kein künstliches Binärmodell bei Gravitationswellen**: Das Quadrupolmoment $Q_{ij}$ wird aus dem tatsächlichen Dreikörpersystem berechnet.
- **Konsequent prozeduraler Ansatz** ohne externe Asset-Abhängigkeiten.

Bei genauer physikalischer, mathematischer und code-seitiger Prüfung zeigen sich jedoch **mehrere gravierende Physik-Fehler, numerische Instabilitäten, kritische Absturz-Bugs und optisch-physikalische Ungenauigkeiten**, die im Folgenden einzeln belegt und anschließend vollständig behoben werden.

---

## 2. Was falsch ist — Kritische Fehler (Physik, Mathematik, Code)

### K1 — `figure8`-Anfangsbedingungen und Newton-Skalierung sind mathematisch falsch (`blackhole/physics.py:85-95`)
- **Befund (3 Fehler gleichzeitig):**
  1. **Falsche Chenciner-Montgomery-Startwerte:** Die exakte Figure-8-Lösung ($G=1, m_1=m_2=m_3=1$) startet bei
     $$\vec{r}_1 = (-0.97000436,\; +0.24308753,\; 0),\quad \vec{r}_2 = -\vec{r}_1,\quad \vec{r}_3 = (0,0,0),$$
     $$\vec{v}_3 = (-0.93240737,\; -0.86473146,\; 0),\quad \vec{v}_1 = \vec{v}_2 = -\tfrac{1}{2}\vec{v}_3.$$
     Im Code fehlten sowohl die $y$-Koordinate von $\vec{r}_{1,2}$ als auch die $v_y$-Komponente; zudem wurde $v_0 = 0.93240737$ als $v_{1y}$ statt $v_{3x}$ eingesetzt (Faktor 2 und 90° falsch).
  2. **Invertiertes Skalierungsgesetz:** Unter Newtonscher Gravitation gilt $v^2 \sim GM/L \implies v \propto \sqrt{M/s}$. Der Code multiplizierte stattdessen mit `sqrt(s)` (`u *= np.sqrt(scale / 0.97000436)`), was die Geschwindigkeiten bei `scale=15` um den Faktor $s \approx 15{,}5$ zu groß macht!
  3. **Fehlende Massenskalierung:** Die Masse $m$ fehlte komplett in der Geschwindigkeitsskalierung ($\sqrt{m}$).
- **Messbares Symptom:** Bei `figure8` mit $m = 10\,M_\odot, \text{scale}=15$ ergibt sich aktuell eine **positive Gesamtenergie $E = +386{,}65 > 0$** — das System ist **ungebunden** und fliegt hyperbolisch auseinander statt einer periodischen Acht zu folgen! `test_leapfrog_energie_stabil` bemerkte dies nicht, weil auch eine hyperbolische Flucht Energie erhält.
- **Berichtigung:** Exakte Chenciner-Montgomery/Simó-Anfangsbedingungen mit korrekter Skalierung $\vec{r} \mapsto s\vec{r}$, $\vec{v} \mapsto \sqrt{m/s}\,\vec{v}$ (mit $m = \bar{m}$ bei ungleichen Massen + Schwerpunkt-/Impulskorrektur) und neuem Unit-Test auf echte Periodizität nach einer Periode $T = 6.32591398\sqrt{s^3/m}$.

### K2 — Verschmelzungs-Logik hat kritischen Index-Bug (Crash + falsches Loch gelöscht) & bricht Trennung Grafik/Physik (`blackhole/app.py:487-498`)
- **Befund:**
  1. **Schwerer Listen-Slice-Bug:** `self.scene.bodies[i:i + 2] = [m]` geht implizit davon aus, dass immer `j == i + 1`. Verschmelzen `BH1 (i=0)` und `BH3 (j=2)`, wird stattdessen **`BH2 (Index 1)` gelöscht** und `BH3` bleibt doppelt im System! Masse und Impuls werden verletzt.
  2. **`IndexError`-Crash:** `break` verlässt nur die innere `j`-Schleife; die äußere `i`-Schleife läuft mit der alten Länge weiter und greift nach dem Verkürzen der Liste auf `bodies[2]` zu → Absturz bei fast jeder Verschmelzung!
  3. **Verstoß gegen `ANWEISUNG.md` §2/§8 (`visual_radius` ≠ Physik):** Die Kollisionsschwelle `0.8 * min(rv_i, rv_j)` hängt direkt vom Grafik-Regler `exaggeration` ab. Dreht der Nutzer die Sichtbarkeit hoch, kollidieren die Löcher physikalisch viel früher! Zudem erlaubt `min(rv_i, rv_j)` einem leichten Loch, mitten durch ein $10^6\,M_\odot$-Loch hindurchzufliegen.
  4. **Tunneln zwischen Frames:** Kollisionen werden nur einmal pro Render-Frame (nach bis zu 2000 Physik-Subschritten) geprüft, nicht im Integrator-Schritt.
  5. **Falsche Drift-Warnung & Checkbox-Zuordnung nach Merger:** `self._e0` wird nach der inelastischen Verschmelzung nicht aktualisiert (dauerhafter Fehlalarm `⚠ ENERGIE-DRIFT!`), und die `eating`-Checkboxen verschieben sich im Index.
- **Berichtigung:** Verschmelzungsprüfung sauber in `physics.py` kapseln (`merge_colliding_bodies`), korrekte Indizes `(i, j)` entfernen, Kollisionsradius rein aus der Physik (`collision_radius(m)` unabhängig von `exaggeration`, Summe $r_i + r_j$), Prüfung nach jedem Subschritt, optionaler relativistischer Massendefekt $\Delta M_{\text{GW}}$ (NR-Fit für nicht-rotierende BHs, dokumentiert & impuls-erhaltend) samt Log-Ausgabe, Energie-Referenz `self._e0` nach Merger neu setzen und `eating`-Flag am `Body` selbst speichern.

### K3 — Integrator explodiert bei hohen Massen ($10^4\text{–}10^6\,M_\odot$) und nahen Vorbeiflügen (`blackhole/physics.py:55`, `app.py:471`)
- **Befund:** Die Umlaufzeit skaliert in $G=1$-Einheiten mit $T \propto \sqrt{r^3 / M_{\text{tot}}}$. Bei $M = 10^6\,M_\odot, r = 15$ sinkt die Periode auf $T \approx 0{,}21$ Zeiteinheiten — mit festem `dt = 0.008` sind das nur ~26 Schritte pro Umlauf. Messung: bereits nach 500 Schritten entsteht **19,61 % Energie-Drift**; bei nahen Vorbeiflügen divergiert das System komplett. Zudem laufen $10^6\,M_\odot$-Systeme $316\times$ schneller ab als $10\,M_\odot$-Systeme (unbeobachtbar).
- **Berichtigung:**
  - **Adaptives Substepping** (`adaptive_leapfrog_step`) anhand der kleinsten dynamischen Paar-Zeitskala $\tau_{\min} = \min_{i<j}\min\!\left(\sqrt{\frac{(r_{ij}^2+\epsilon^2)^{3/2}}{m_i+m_j}},\; \frac{\sqrt{r_{ij}^2+\epsilon^2}}{v_{ij}+\epsilon}\right)$: im ruhigen Orbit bleibt es ein exakter symplektischer Schritt, bei hohen Massen oder engen Slingshots wird automatisch in feine Velocity-Verlet-Subschritte unterteilt (Energie-Drift $< 10^{-4}$ über den gesamten Bereich $1\text{–}10^6\,M_\odot$).
  - **Automatische Zeitskalierung** (optional, Standard AN): Die Simulationszeit-Rate skaliert mit $\sqrt{M_{\text{ref}} / M_{\text{tot}}}$, sodass $1\,M_\odot$ und $10^6\,M_\odot$ gleichermaßen ruhig und beobachtbar umlaufen.

### K4 — Schwerpunkt- und Geschwindigkeitsfehler bei ungleichen Massen in `triangle` / `3d` / `random` (`blackhole/physics.py:97-124`)
- **Befund:** Die Positionen werden nicht in den Schwerpunkt verschoben — bei `[10, 100, 1000]` liegt der Schwerpunkt bei `(-7.30, -10.53, 0)` statt im Ursprung. Außerdem erhalten alle Körper denselben Betrag `vcirc`, obwohl bei Lagranges exakter homographischer Dreieckslösung für beliebige Massen gilt:
  $$\vec{\omega} = \sqrt{\frac{G M_{\text{tot}}}{L^3}}\,\hat{n},\qquad \vec{v}_i = \vec{\omega} \times (\vec{r}_i - \vec{R}_{\text{COM}}).$$
  Bei extremen Massenverhältnissen ($10 : 10^5$) schleudert das alte Rezept die leichten Körper aus dem System.
- **Berichtigung:** Erst Positionen exakt auf $\vec{R}_{\text{COM}} = \vec{0}$ zentrieren, exakte Lagrange-Winkelgeschwindigkeit $\vec{\omega} \times \vec{r}_i$ anwenden, dann eine energie-kontrollierte 3D-Neigungs-/Exzentrizitätsstörung (garantiert gebundenes System $E < 0$ und $\vec{P} = \vec{0}$ für alle Massenverhältnisse).

### K5 — Sky-Shader: `glTranslatef(*eye)` unwirksam → Linsenzentrum verschiebt sich bis zu 26° vom Schwarzen Loch (`blackhole/app.py:243-279`)
- **Befund:** `uMVP` wird aus `GL_MODELVIEW_MATRIX` gelesen, **bevor** `glTranslatef(*eye)` aufgerufen wird. Der Vertex-Shader nutzt nur `uMVP * vec4(aPos, 1.0)` und ignoriert die OpenGL-Matrix-Stack-Translation komplett. Dadurch bleibt die Himmelskugel im Ursprung `(0,0,0)` statt am Kamera-Auge, während `vDir = normalize(aPos)` als Blickstrahl verwendet wird. Bei Zoom `dist = 400` weicht `vDir` um bis zu $\arcsin(400/900) \approx 26^\circ$ vom echten Sehstrahl ab — das Linsenzentrum wandert sichtbar neben das Schwarze Loch! Zusätzlich produziert `d @ fwd` bei einem Loch hinter der Kamera (`sz = max(d @ fwd, 1e-6)`) fehlerhafte Projektionskoordinaten `uBHScr`.
- **Berichtigung:** Translationsspalte der View-Matrix für `uMVP` explizit auf 0 setzen (Himmelskugel exakt am Auge im Unendlichen) und die Linsung rein im 3D-Richtungsraum über den exakten Kugelwinkel $\theta = \arccos(\hat{d}\cdot\hat{b})$ mit exakter 3D-Rotation $\hat{d}' = \cos\delta\,\hat{d} + \sin\delta\,\hat{t}$ berechnen (`uBHScr` komplett entfernen).

### K6 — Gravitationswellen: Verrauschte Finite Differenz, fehlende Spin-2-Polarisation & tote Code-Pfade (`blackhole/waves.py`, `app.py:105-114`)
- **Befund:**
  1. **Finite Differenz `(I2 - 2*I1 + I0)/dt²`** bricht bei `dt`-Änderungen oder adaptiven Subschritten zusammen, rauscht bei kleinem `dt` und erzeugt bei jeder Verschmelzung einen unphysikalischen $1/dt^2$-Delta-Spike, der den `WavePlot` flachdrückt. Dabei existiert für Newton-Systeme die **exakte analytische zweite Ableitung**:
     $$\ddot{Q}_{ij} = \sum_a m_a\!\left(2 v_a^i v_a^j + x_a^i a_a^j + a_a^i x_a^j - \tfrac{2}{3}(|\vec{v}_a|^2 + \vec{x}_a\cdot\vec{a}_a)\delta_{ij}\right).$$
  2. **Falsche Polarisation im Shader:** Der GW-Warp im Fragment-Shader (`d + disp * perp`) ist eine **radial-skalare (Spin-0) Atmungswelle**, keine **transversal-spurlose Spin-2-Quadrupolwelle** ($+$ / $\times$: Streckung in einer Achse, Stauchung orthogonal dazu, $\cos 2\phi / \sin 2\phi$)!
  3. **Unkalibrierter Ringdown:** Die Ringdown-Amplitude war hart auf `2.0` kodiert (bei $10^5\,M_\odot$ Faktor $10^{-10}$ zu klein), der Faktor `0.7` bei $h_\times$ willkürlich statt inklinationsabhängig ($\frac{1+\cos^2\iota}{2}$ vs. $\cos\iota$), und der Gütefaktor entsprach nicht der Schwarzschild-$(l=2,m=2)$-QNM ($Q = \omega_R / (2|\omega_I|) \approx 2{,}10$).
  4. **Speicherleck / toter Code:** `WaveField.live_rings()` wurde nie aufgerufen, weshalb `self.rings` nie bereinigt wurde.

### K7 — Photonenring liegt falsch in der Scheibenebene, Scheibe ohne Relativistik (`blackhole/app.py:331-351`)
- **Befund:** Der Photonenring wird innerhalb der um $35^\circ$ gekippten Akkretionsscheiben-Transformation gezeichnet. Physikalisch ist die Photonsphäre ($r_{\text{ph}} = 1{,}5\,r_s$, Schattenradius $b_{\text{crit}} = \frac{3\sqrt{3}}{2}r_s \approx 2{,}598\,r_s$) jedoch kugelsymmetrisch: der Photonenring erscheint **aus jeder Blickrichtung als kamerazugewandter Kreis** am Rand des Schattens. Zudem fehlt der Scheibe der kontinuierliche Shakura-Sunyaev-Temperaturverlauf, differenzielle Kepler-Rotation ($\Omega \propto r^{-3/2}$), relativistisches Doppler-Beaming (B2 in `agents/astro-scheiben.md`) und die linsenverzerrte Scheibenrückseite (Luminet-Effekt).

### K8 — Koordinatensystem-Konflikt (Y-up vs. Z-up) & Raumnetz-Überlauf (`blackhole/app.py:182, 287-303`)
- **Befund:** `physics.py` und `_draw_grid()` definieren die Bahnebene als **XY-Ebene** (Z = Höhe), aber `SceneWidget` nutzt **Y-up** (`gluLookAt(..., 0, 1, 0)`). Dadurch steht die Gummimatte vertikal wie ein Vorhang, Taste `2` („Oben") blickt von der Seite und Taste `1` („Front") blickt von oben!
- Zudem skaliert `_draw_grid()` die Trichtertiefe linear mit `b.mass`: bei $M = 10^6\,M_\odot$ stürzt das Netz auf $z = -500\,000$ ab (weit außerhalb der Clip-Ebene) und bremst durch 3.200 Python-`glVertex3f`-Aufrufe pro Frame.

### K9 — Weitere kritische Software- & UI-Bugs
- **Speicherleck in `paintGL` (`app.py:328`):** `gluNewQuadric()` wird pro BH und pro Frame neu alloziert und nie mit `gluDeleteQuadric()` freigegeben (bei `swapInterval(0)` tausende Leaks/Sekunde!).
- **Massen-Slider lügt um Faktor $10^6$ (`app.py:389`):** `s.setRange(0, 1200)` erlaubt bis $10^{12}\,M_\odot$, während die SpinBox bei $10^6\,M_\odot$ deckelt — `masses()` liest aber vom Slider!
- **Dokumentierte Shortcuts fehlen (`README.md`, `ANWEISUNG.md`):** `Leertaste` (Pause) und `R` (Reset) sind nirgends verdrahtet; `F` (Fokussieren) springt immer nur zu BH1 statt durchzuschalten.
- **Pausierte UI friert Darstellung ein (`app.py:460`):** Wenn pausiert, wirken Checkboxen (Scheibe, Netz, Sterne) und Exaggeration nicht mehr.
- **Sternenhimmel-Bug (`starfield.py:48-52`):** `ypos` zieht für das Milchstraßenband einen *anderen* Zufalls-x-Index als `xpos` → Milchstraßensterne folgen gar nicht dem geneigten Band! Außerdem führt `rng.uniform(0, h)` zu künstlicher Sternanhäufung an den Polen (statt gleichverteiltem $\cos\theta$).
- **Mipmap-Naht im Sky-Shader (`app.py:235`):** `GL_LINEAR_MIPMAP_LINEAR` erzeugt an der `atan(d.z, d.x)`-Sprungstelle ($u: 0 \leftrightarrow 1$) eine unscharfe vertikale Nahtlinie.

---

## 3. Verbesserungsvorschläge (Wie es physikalisch & optisch besser wird)

| Bereich | Konkrete Verbesserung |
|---|---|
| **Bahndynamik** | Exakte Figure-8 (Chenciner-Montgomery), exakte Lagrange-Dreiecks-Startbedingungen im Schwerpunkt für beliebige Massenverhältnisse, adaptives symplektisches Substepping + automatische Zeitskala, saubere Verschmelzungsphysik mit GR-Massendefekt-Anzeige ($\Delta M_{\text{GW}}$ nach NR-Fit) und Energie-Referenz-Reset. |
| **Gravitationswellen** | Exakte analytische Quadrupol-Ableitung $\ddot{Q}_{ij}(x,v,a)$ (rauschfrei, kein Merger-Spike), inklinationsabhängiger Schwarzschild-$(2,2)$-QNM-Ringdown ($Q \approx 2{,}10$), echte **Spin-2-Quadrupol-Verzerrung** ($+$/$\times$) im Sky-Shader und kontinuierliche retardierte Quadrupol-Ripples auf dem Raumnetz. |
| **Linsung & Schatten** | Exakte augenzentrierte Himmelskugel ohne Parallaxen-Versatz; 3D-geodätische Strahlrotation mit Einstein-Ring, invertiertem Sekundärbild, starker Feldnäherung nahe dem Schattenrand ($b_{\text{crit}} = \frac{3\sqrt{3}}{2}r_s$) und sauberer Naht-freier Texturabtastung. |
| **Akkretionsscheibe & Photonenring** | Eigener GLSL-Shader für die Akkretionsscheibe (kontinuierlicher Shakura-Sunyaev-Schwarzkörper-Farbverlauf, Kepler-Spiralfilamente mit zeitabhängiger differenzieller Rotation, relativistisches Doppler-Beaming $I \propto D^3$); **kamerazugewandter Photonenring** am Schattenrand + **Luminet-linsenverzerrte Rückseitenbögen** über/unter dem Schatten! |
| **Raumnetz & Kamera** | Konsistentes **Z-up CAD-Koordinatensystem** (Front/Oben/Seite stimmen endlich!), vektorisiertes NumPy-Netz (1 Draw-Call), massen-normierte Flamm-ähnliche Trichtertiefe mit Potential-Farbverlauf + retardierter GW-Wellenmodulation. |
| **Sternenhimmel** | Korrigierte x-y-Zuordnung des geneigten Milchstraßenbandes, isotrope Polverteilung ($\arccos u$), realistischere Planck-Farbtemperaturen, strukturiertere Staubstreifen & galaktisches Zentrum. |
| **UI & Bedienung** | Slider-Bereich `0..600` exakt $1\text{–}10^6\,M_\odot$, `Leertaste` / `R` / zyklisches `F`, Live-Updates auch im Pause-Modus, farblich unterscheidbare Trails (BH1/BH2/BH3 mit Verblassen), „Alle Scheiben an/aus"-Komfortknopf, konsistente `eating`-Flags nach Verschmelzung, behobenes `gluNewQuadric`-Leck. |

---

## 4. Umsetzungsstatus & Abnahme (abgeschlossen)

- [x] `blackhole/physics.py`: Exakte Figure-8 (Chenciner-Montgomery, Periodenfehler `3.1e-4` über 1 volle Periode), Lagrange-COM-Startbedingungen für beliebige Massenverhältnisse (`|COM| < 1e-18`), adaptiver symplektischer Velocity-Verlet (`1..10^6 M☉`, Drift `< 0.5%`), index-sichere Verschmelzungsphysik mit GR-Massendefekt (`~3.59%` NR-Fit) & `collision_radius` getrennt von `exaggeration`
- [x] `blackhole/waves.py`: Exaktes analytisches $\ddot{Q}_{ij}(x,v,a)$ (verifiziert auf `1e-10` gegen zirkuläre Binäre), Schwarzschild-$(2,2)$-QNM-Ringdown ($Q = 2.100$) mit inklinationsabhängiger Polarisation, Ring-Cleanup & retardierte Spin-2-Quadrupolwelle für das Raumnetz
- [x] `blackhole/starfield.py`: Nahtfreie 3D-sphärische Milchstraße (4096×2048, 22.000 Sterne, korrigierte Band-Zuordnung, isotrope Pole, Planck-Farben, Staubband + galaktischer Kern)
- [x] `blackhole/app.py`: Konsistente Z-up CAD-Kamera (`1`/`2`/`3`/`F`/`Leertaste`/`R`), augenzentrierte 3D-Geodäten-Linsung ohne Parallaxen-Versatz, echte Spin-2-GW-Scherung im Shader, relativistischer Shakura-Sunyaev-/Doppler-/Luminet-Scheibenshader + kamerazugewandter Photonenring, vektorisiertes massen-normiertes Raumnetz mit GW-Wellen, `gluNewQuadric`-Leak & Slider-Range (`0..600` = `1..10^6 M☉`) behoben
- [x] `tests/test_physics.py` & `tests/test_waves.py`: 16/16 Unit-Tests grün
- [x] Verifikation: `./run.sh --smoke` (`Drift 4.21e-11`), Live-GUI-Test auf RTX 3090 (`sky_ok=True`, `Drift 0.000%`, `|p|=1.74e-14`), visuelle Screenshot-Abnahme E1–E5 bestanden

