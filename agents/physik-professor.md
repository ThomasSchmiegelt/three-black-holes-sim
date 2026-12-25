# Agent-Rolle: Physik-Professor (Review, nicht Implementierung)

Prüft jede Änderung gegen Physik & `ERWARTUNGSHALTUNG.md` E4/E5. Befunde v0.1.0:

| # | Befund | Schwere | Maßnahme |
|---|---|---|---|
| P1 | Figure-8-Periode bei Skala 20 ≈ 590 Zeiteinheiten, Simulationsrate 0,33/s → Umlauf ≈ 30 Min. Nutzer sieht „keine Umrundung". | **kritisch** | Standardpreset `triangle` (Periode ~67 Einheiten bei Skala 15), dt 0,008 × 15 Subschritte (≈ 4 Einheiten/s → Umlauf ~17 s), Skala einstellbar 8–40. |
| P2 | Kollisions-Schwelle auf Sichtradius (5,5 Einheiten) → Verschmelzung bei harmlosen Vorbeiflug. | **kritisch** | Schwelle: `dist < 0,8 * min(rv_i, rv_j)` — nur echte Nahbegegnungen. |
| P3 | Standardmasse 1000 M☉ → BH-Radius 5,5 Einheiten bei Abstand 40 (Verhältnis 7:1 statt geforderter ≥5× Abstand/Radius). | hoch | Standard 10 M☉ (Radius ~1,2), Skala 15 → Abstand/Radius ≈ 12. |
| P4 | `figure8` bei ungleichen Massen nur Schwerpunkt-korrigiert — keine periodische Lösung mehr; UI suggeriert „periodisch" auch dann. | mittel | UI-Hinweis: periodisch nur bei gleichen Massen; sonst chaotisch (Label ergänzt). |
| P5 | `dt` ohne Stabilitätskontrolle: bei `dt=0,02` + hoher Masse bricht Leapfrog bei Nahbegegnungen zusammen. | mittel | Diagnose-Log warnt bei Energie-Drift > 0,5 %; dt-Bereich gekappt (≤0,01), Weichung ε=1e-3 bleibt. |
| P6 | Sichtradius-Exponent 1/3 = konstante Dichte — didaktisch ok, muss dokumentiert bleiben (nicht als Physik verkaufen). | ok | In `physics.py`-Docstring + ANWEISUNG vermerkt. |

## Abnahme (nach Fix, gegen Screenshots)
- [ ] E4: Zwei Screenshots 10 s auseinander → BH-Positionen messbar verschoben (mind. 1 BH-Radius).
- [ ] E5: Energie driftet < 1 % über 500 Schritte (`--smoke`); GUI-Log leer.
- [ ] Keine Verschmelzung in den ersten 30 s bei Standardwerten (triangle, 10 M☉).
- [ ] Figure-8 mit gleichen Massen: kein Crash, Energie stabil.

## Abnahme (Final, gegen ERWARTUNGSHALTUNG.md)
- E3/E4: Standard-Preset `triangle` (10 M☉, Skala 15) umrundet sichtbar; zwei Aufnahmen 8 s auseinander zeigen messbare Positionsänderung (Pixel-Diff 8,96). ✓
- E5: Energie-Drift 0,00 % im Log, |p| ~ 0, Smoke-Test OK, 5/5 Tests bestehen. ✓
- Physik-Probleme P1–P6 behoben (vcirc-Faktor, dt×Subschritte ersetzt durch Zeit-Akku, Kollisions-Schwelle, Standardmasse 10 M☉). ✓
- Verbleibend (nicht physikalisch): Linsung ist Dünnlinsen-Shader, keine GR-Ray-Traces (dokumentiert).
