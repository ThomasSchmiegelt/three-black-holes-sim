# Agent-Rolle: Astro-Himmel (Sternenhintergrund & Raumverzerrung)

Prüft E1/E2/E3: Sternenhimmel, Milchstraße, Linseneffekt. Befunde v0.1.0:

| # | Befund | Schwere | Maßnahme |
|---|---|---|---|
| A1 | Sterne unsichtbar: `astype().ctypes.data` auf temporäres Array (freigegeben vor `glDrawArrays`). | **kritisch** | Persistent float32-Arrays; zusätzlich echte **Sky-Textur** (2048×1024 equirect, prozedural) auf Sky-Kugel. |
| A2 | Gleichverteilte, gleichhelle Punkte — kein Milchstraßenband, keine Größenverteilung. | hoch | Magnituden-Verteilung (Power-Law, wenige helle), Farbtemperatur blau→rot, Dichte-Gaußband um Galaktische Ebene, dunkle Staubstreifen + wenige Galaxien/Nebel-Sprites. |
| A3 | Keine Raumverzerrung: nur Scheiben-Glow, Sterne hinter BH unverändert. | **kritisch** | **Lensing-Shader** auf der Sky-Kugel: UV wird pro BH um Einsteinsche-Ring-Radius abgelenkt (thin-lens-Approximation, dokumentiert). + Photonenring (1,5·r_s-Skala) + billboard Warp-Halo-Ringe. |
| A4 | Akkretionsscheibe als Diamanten: Triangle-Strip mit falscher Reihenfolge. | hoch | Indexierte Quad-Geometrie, radialer Farbverlauf (weiß-blau innen → rot außen), additive Mischung, langsame Rotation. |
| A5 | Schwarze Kugel verdeckt durch Glow-Sphäre. | **kritisch** | Schwarze Sphäre zuerst; Glow nur als flacher Photonenring + Halo-Ringe (kein Volumen). |

## Abnahme (nach Fix, gegen Screenshots)
- [ ] E1: ≥ 50 Sterne, ungleich hell, Milchstraßenband erkennbar.
- [ ] E2: Verformung des Himmels um jede BH ohne Lupe sichtbar (Ring/Halo ≥ 20 px bei Standardzoom).
- [ ] E3: Schwarze Scheibe + leuchtender Ring + Scheibe je BH; alle 3 BHs im Standardbild, Abstand ≥ 5× Radius.
- [ ] E1–E3 gelten für **beide** Standard-Ansichten (Start + nach Orbit).

## Abnahme (Final, gegen ERWARTUNGSHALTUNG.md)
- E1: Sternenhimmel sichtbar (2048×1024-Textur, Farbstufen, dichteres Milchstraßenband diagonal erkennbar). ✓
- E2: Linsung sichtbar (Einstein-Radius-Falloff r_e²/d, Photonenring + Warp-Halo). ✓
- E3: 3 schwarze Scheiben mit leuchtendem Rand + Akkretionsscheiben, gut getrennt. ✓
- E5: Keine GL-Fehler mehr, Log sauber. ✓
