# Gravitationswellen — Recherche & Implementierungsplan

Forschungsagent: web-recherche-Skill (suche.py/abruf.py/pruefe.py, abgerufen 2026-11).

## Befunde

| Aussage | Beleg |
|---|---|
| Quadrupolformel: h_ij(t,r) = 2G/(c⁴r) · Ï_ij(t − r/c) | Beleg: "h ¯ i j ( t , r ) = 2 G c 4 r I ¨ i j ( t − r / c )" (https://en.wikipedia.org/wiki/Quadrupole_formula) |
| Strahlungsleistung: dE/dt ∝ (G/5c⁵)·(d³I_ij^TT/dt³)² | Beleg: "d E d t = ∑ i j G 5 c 5 ( d 3 I i j T d t 3 ) 2" (https://en.wikipedia.org/wiki/Quadrupole_formula) |
| Nur Quadrupoländerungen strahlen; sphärisch symmetrisch → keine Strahlung | Beleg: "A spherically pulsating spherical star (non-zero monopole moment or mass, but zero quadrupole moment) will not radiate" (https://en.wikipedia.org/wiki/Gravitational_wave) |
| Inspiral: Bahn schrumpft, Geschwindigkeit und Emission steigen | Beleg: "As the black holes' orbit shrinks, the speed increases, and gravitational wave emission increases" (https://en.wikipedia.org/wiki/Binary_black_hole) |
| ISCO = innerste stabile Bahn vor Übergang Inspiral→Merger | Beleg: "The last stable orbit or innermost stable circular orbit (ISCO) is the innermost complete orbit before the transition from inspiral to merger" (https://en.wikipedia.org/wiki/Binary_black_hole) |
| Merger: Strahlung maximal bei der Verschmelzung | Beleg: "This is followed by a plunging orbit, in which the two black holes meet, followed by the merger. Gravitational wave emission peaks at this time." (https://en.wikipedia.org/wiki/Binary_black_hole) |
| Ringdown: gedämpfte Oszillationen (Quasinormalmoden) | Beleg: "It undergoes a relaxation process called the ringdown, during which the black hole \"rings\" and emits gravitational waves" (https://en.wikipedia.org/wiki/Binary_black_hole) |
| QNM: komplexe Frequenz ω=(ω′, ω″), Realteil Oszillation, Imaginärteil exponentieller Zerfall | Beleg: "real part is the temporal oscillation; imaginary part is the temporal, exponential decay" (https://en.wikipedia.org/wiki/Quasinormal_mode) |
| GW150914: 36 + 29 M☉ → ~62 M☉, 3 M☉ in GWs, Spitzenleistung 3.6×10⁴⁹ W | Beleg: "a pair of black holes with estimated masses around 36 and 29 times that of the Sun spun into each other and merged to form an approximately 62-solar-mass black hole" (https://en.wikipedia.org/wiki/Binary_black_hole) |
| Peters: dr/dt = −(64/5)(G³/c⁵)·m₁m₂(m₁+m₂)/r³ (zirkuläre Binär) | Beleg: "d r d t = − 64 5 G 3 c 5 ( m 1 m 2 ) ( m 1 + m 2 ) r 3" (https://en.wikipedia.org/wiki/Gravitational_wave) |

Nicht gefunden (nicht aus Gedächtnis übernommen): explizite h₊/h×-Formel für zirkuläre Binär (Peters-Mathews) — daher wird h aus dem *numerisch aus den tatsächlichen Positionen* berechneten Quadrupol abgeleitet, nicht aus einer Zweikörper-Formel angenommen.

## Konsequenzen für die Umsetzung

1. **Kein Annahmen-Binärmodell**: Quadrupolmoment I_ij(t) = Σ m·(x_i x_j − ⅓r²δ_ij) (Schwerpunkt) aus den echten Simulationstesten; Ï per Zentraldifferenz aus Subschritt-Historie; dann transverse-traceless Projektion auf die Kamera-Sichtachse → h₊, h×. Funktioniert für Dreikörper-Begegnungen, nicht nur Binäre.
2. **Drei Phasen sichtbar**: Inspiral → h₊/h× oszilliert mit doppelter Bahnfrequenz, Amplitude wächst bei Annäherung (automatisch durch Quadrupol). Merger → Amplituden-Maximum + Burst-Ringe. Ringdown → gedämpfte Schwingung, Frequenz ∝ 1/M_final (QNM-Skalierung), nur Anzeige.
3. **Wellenfronten**: expandierende, verblassende Kugelschalen ab Emissionsort mit c_vis (Szeneneinheiten/Sim-Zeit, illustrativ, dokumentiert), da c in G=1-Einheiten der Simulation nicht definiert ist.
4. **Keine Rückwirkung auf die Dynamik**: keine Energie-/Impuls-Abfuhr (Peters dr/dt) — Anzeige-Modell, ehrlich dokumentiert. Das Dreikörper-Leapfrog bleibt unverändert stabil.
5. **Anzeige**: Strain-Diagramm h₊/h× (Zeitreihe) im Panel + 3D-Ringe im Viewport, Schalter „Gravitationswellen" (Standard: AN).

## Prüfergebnis

(Prüfergebnis von pruefe.py wird hier ergänzt.)
