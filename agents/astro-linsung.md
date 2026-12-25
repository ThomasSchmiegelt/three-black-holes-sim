# Recherche: Gravitationslinsung hinter einem Schwarzen Loch (Einstein-Ring, Photonenring, Mehrkörper-Linsung)

Recherche-Stand: 2026-12 (Quellen: NASA SVS / Jeremy Schnittman 2019 & 2021, Luminet 1979, APS / Strong-Field Gravitational Lensing).

## Kernbefunde

1. **Was sieht man „vor“ / um ein Schwarzes Loch von dem, was dahinter liegt?**
   - **Schwarzer Schatten im Zentrum ($b < b_{\text{crit}} = \frac{3\sqrt{3}}{2}\,r_s \approx 2{,}598\,r_s$):** Photonen aus dem Hintergrund, die direkt auf den zentralen Schatten treffen, werden vom Ereignishorizont eingefangen — das Innere bleibt tiefschwarz.
   - **Sichtbare Linsenscheibe / Sekundärbild + Einstein-Ring ($b_{\text{crit}} < b \le b_E$):** Licht von Objekten **direkt hinter dem Schwarzen Loch** wird durch die extreme Raumzeitkrümmung um das Schwarze Loch herumgelenkt und erscheint als **leuchtende, verzerrte Scheiben-/Ringzone rund um den Schatten**:
     - **Primärbild ($b > b_E$):** Hintergrundobjekte (Sterne, Milchstraße, Gitter, andere BHs) werden radial nach außen vergrößert und tangential zu Bögen gestreckt.
     - **Einstein-Ring ($b = b_E$):** Genau auf der Achse hinter dem Schwarzen Loch liegende Quellen verschmieren zu einem vollständigen leuchtenden Kreis um das Loch.
     - **Invertiertes Sekundärbild ($b_{\text{crit}} < b < b_E$):** Lichtstrahlen, die enger am Loch vorbeilaufen, überkreuzen die optische Achse und zeigen ein spiegelverkehrtes Bild des Hintergrunds innerhalb des Einstein-Rings.
     - **Relativistische Bilder & Photonenring ($b \to b_{\text{crit}}^+$):** Nahe der Photonsphäre ($r_{\text{ph}} = 1{,}5\,r_s$) umrunden Photonen das Schwarze Loch ein- oder mehrfach und bilden einen extrem scharfen, hellen Ring direkt am Schattenrand.
2. **Akkretionsscheibe von hinten (Luminet 1979 / NASA SVS 13326):**
   - Die Rückseite der eigentlich flachen Akkretionsscheibe (hinter dem Schwarzen Loch) wird durch die Lichtablenkung sowohl **oben über den Schatten** als auch **unten unter dem Schatten** sichtbar — man sieht Ober- und Unterseite gleichzeitig.
3. **Ein Schwarzes Loch hinter einem anderen (NASA SVS 2021, Jeremy Schnittman):**
   - Zieht ein zweites Schwarzes Loch hinter einem vorderen vorbei, wirkt das vordere Loch als Gravitationslinse und verzerrt das hintere Loch samt seiner Scheibe in sich schnell verändernde, gebogene **Einstein-Bögen** und verschachtelte Sekundärbilder.

## Konsequenz für die Implementierung (`blackhole/app.py`)

Statt einer Dünnlinsen-Approximation mit separaten Billboard-Scheiben wird ein **echter 3-Körper-Schwarzschild-Geodäten-Raymarcher** im GLSL-Fragment-Shader implementiert:

$$\frac{d^2 \vec{r}}{d\lambda^2} = -\frac{3}{2} \sum_{i=1}^{N} r_{s,i}^{\text{vis}}\, \frac{|\vec{d}_i \times \vec{v}|^2}{|\vec{d}_i|^5}\,\vec{d}_i \qquad (\vec{d}_i = \vec{r} - \vec{c}_i)$$

Diese eine Gleichung ist für einzelne Schwarzschild-Löcher **exakt** in der Allgemeinen Relativitätstheorie:
- exakte Photonsphäre bei $r = 1{,}5\,r_s$,
- exakter Schatten bei $b_{\text{crit}} = 2{,}598\,r_s$,
- exakter Einstein-Ablenkwinkel $\alpha = 2 r_s / b = 4 G M / (c^2 b)$ im schwachen Feld,
- **automatisch** sichtbare Rückseite der Akkretionsscheibe (Luminet-Bögen oben/unten + Doppler-Beaming + Gravitations-Rotverschiebung),
- **automatisch** gegenseitige Linsung, wenn ein Schwarzes Loch hinter einem anderen vorbeizieht (NASA-2021-Effekt),
- **keinerlei Versatz** zwischen Schatten, Linsenzentrum und Position bei eng beieinander liegenden Löchern!
