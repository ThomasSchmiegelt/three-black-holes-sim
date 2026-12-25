# Agent: Astro-Scheiben (Recherche + Umsetzung)

## Auftrag
Scheiben/Halos um die schwarzen Löcher kritisch überdenken: Sie waren permanent
eingeschaltet. Recherche auf arXiv, dann Verhalten physikalisch korrekt machen:
Ein BH, der nichts akkretiert, ist schwarz — sichtbar nur die Raumverzerrung
(Linsung des Sternenhimmels).

## Befunde (mit Belegen, abgerufen via web-recherche/abruf.py)

| # | Befund | Beleg |
|---|--------|-------|
| B1 | EHT M87*: prominenter Ring, Durchmesser ~40 µas, konsistent mit der „lensed photon orbit encircling the shadow" — der Ring ist also **Licht**, das um das Loch läuft, kein festes Objekt. | Beleg: "consistent with the size and shape of the lensed photon orbit encircling the \"shadow\"" (https://arxiv.org/abs/1906.11241) |
| B2 | Der Ring ist persistent und **asymmetrisch** (heller im Süden) — Asymmetrie kommt von der Rotation/Doppler-Verstärkung der emittierenden Materie, nicht vom Loch selbst. | Beleg: "The ring is persistent across four observing nights and shows enhanced brightness in the south." (https://arxiv.org/abs/1906.11241) |
| B3 | Photonsphäre: Radius `r = 3GM/c² = 3·r_s/2`, instabile Kreisbahn, „last photon orbit". | Beleg: "At a critical value of the radial distance ... unstable circular orbit, thus forming a photon circle" (https://en.wikipedia.org/wiki/Photon_sphere) |
| B4 | Eine Akkretionsscheibe ist **Materie, die hineinfällt** — sie existiert nur, wenn Materie zugeführt wird. Dünne Scheiben nach Shakura & Sunyaev: Materie kreist, wird durch Reibung/Wirbel heiß und leuchtet; innen heißer/blauer, außen kühler/roter (Temperaturgradient). | Beleg: "I briefly review the progress of accretion disc theory since the seminal paper of Shakura and Sunyaev." (https://arxiv.org/abs/1201.2060) |
| B5 | Erstes Computerbild eines BH **mit** Akkretionsscheibe: Luminet 1979. Ohne Scheibe bleibt nur der Schatten + verzerrter Hintergrund. | Beleg: "1979 – Jean-Pierre Luminet creates an image of a black hole with an accretion disk using computer simulation." (https://en.wikipedia.org/wiki/Timeline_of_gravitational_physics_and_relativity) |

## Konsequenzen für die App

1. **„Frisst"-Schalter pro BH** (Standard: AUS). Nur wenn ein Loch frisst:
   - Akkretionsscheibe (Radial-Gradient weiß innen → rot außen = Temperaturgradient, B4)
   - Photonenring (Licht, das um die Photonsphäre läuft, B1/B3) — an der Photonsphäre (1.5·r_s), nicht willkürlich
2. **Warp-Halo-Ringe entfernt** (3 dekorative Billboards) — kein physikalischer Befund dafür; sie machten die Löcher zu „Orangen". Verbleibt: schwarz + Linsung.
3. **Linsung immer an** — Masse biegt Licht unabhängig davon, ob das Loch frisst. Der Sternenhimmel wird um jedes Loch verzerrt (Shader, Einstein-Radius-Falloff).
4. **Nicht implementiert (bewusst, später möglich):** Doppler-Beaming der Scheibe (B2), Gravitations-Rotverschiebung innen, Rückseite der Scheibe über dem Loch (Luminet-Effekt), GR-Ray-Tracing. Der Shader ist Dünnlinsen-Näherung.

## Umsetzung
- Panel: drei Checkboxen „BH1 frisst (Scheibe)" … Standard AUS; globaler „Akkretionsscheiben"-Schalter entfernt.
- `paintGL`: Horizont immer schwarz; Scheibe + Photonenring nur bei `eating[i]`.
