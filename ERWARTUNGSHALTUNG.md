# Erwartungshaltung — was der Screenshot zeigen MUSS (vor jedem Lauf prüfen)

Definiert VOR dem nächsten Screenshot, damit „sieht aus" nicht nachträglich uminterpretiert wird.

## E1 — Sternenhintergrund (Pflicht)
- In jedem Screenshot: mindestens ~50 sichtbare Sterne, ungleichmäßig hell (nicht alle gleich).
- Blau-/weiß-/gelb-orange Tönung sichtbar; eine Milchstraßen-Band (hellere, dichtere Zone) erkennbar.
- Hintergrund ist NICHT schwarz/leer, NICHT ein einfaches Punktgitter.

## E2 — Raumverzerrung (Pflicht, das Hauptproblem)
- Um jede BH: sichtbarer „Gravitations-Linseneffekt": Sterne/Scheibe hinter der BH
  sind radial verbogen (Ring/Halo-Effekt), Photonenring als orange-gelber Ring.
- Verzerrung muss ohne Lupe erkennbar sein (mind. ~20 px Radius bei Standardzoom).

## E3 — Schwarze Löcher sichtbar & auseinander
- 3 schwarze Scheiben mit leuchtendem Rand + rotierender Akkretionsscheibe (heller innen, dunkler außen).
- Bei Standardansicht: Abstände BH↔BH deutlich größer als die BH-Radien (mind. 5× Radius), alle 3 im Bild.
- BHs sind groß genug, dass eine Scheibe erkennbar ist (nicht nur Punkte).

## E4 — Bewegung (Pflicht)
- In zwei Screenshots 10 s auseinander: Positionen der BHs messbar verschoben
  (nicht nur Trails/Scheibenrotation). Anfangsbedingung muss bei Standard-Parametern
  innerhalb von ~30 s sichtbare Umlaufbewegung zeigen.

## E5 — Technik
- GUI läuft ohne Traceback (leeres Log), Energie driftet < 1 % über 500 Schritte,
  keine Crashs beim Orbitieren/Zoomen.

## Bewertungsregel
Ein Screenshot, der E1–E4 nicht erfüllt, gilt als FEHLER — nicht als „Optik".
Physik-Professor- und Astro-Review (agents/) müssen nach jeder Änderung das
Ergebnis gegen diese Liste abzeichnen (E1..E5: erfüllt/ja-nein + Bildpfad).
