# Entscheidung zu Phase 5.4b

**No-go für ein KI-Modell zur bedingten Fehlerkorrektur als nächsten Entwicklungsblock.** Die physikalisch gruppierte Arbeitskovarianz senkt die relevanten Health-Schätzfehler gegenüber den einfachen Kontrollen nicht. Die einfachen bedingten Gewichte B und der Sensitivitätstest zur Flugkorrelation zeigen einen begrenzten Spielraum. D liefert keinen stabilen inneren Hinweis auf einen lernbaren diagnostischen Mittelwert.

## Vor der Außenauswertung festgelegte Prüfung

Die primären Fälle sind acht Punkte mit freiem Gain und 0,5 % Gain-SD sowie acht Punkte ohne Nc. Für C waren in beiden Fällen mindestens 5 % weniger Flow-MAE gegenüber A und B, ein Gewinn in mindestens vier Engines und ein Vorteil gegenüber der besten historischen Referenz erforderlich. Zusätzlich durfte der starke Flow-MAE je primärem Fall höchstens um 5 % steigen. Bei sauberer Nc-Messung mit bekanntem Gain galt diese Nichtunterlegenheit für beide Health-Parameter und Budgets. Der Median der schwächsten Information musste auf mindestens 50 % von A bleiben und das Health-Design vollen lokalen Rang behalten.

| Bedingung für C | Freier Gain | Nc fehlt |
| --- | --- | --- |
| 5 % MAE-Gewinn gegenüber A und B | Verfehlt | Verfehlt |
| Beste historische Referenz unterschritten | Verfehlt | Verfehlt |
| Mindestens vier Engine-Gewinne | 1/6 | 1/6 |
| Starke Flow-Fälle innerhalb der 5-%-Toleranz | Verfehlt | Verfehlt |
| Mindestens 50 % der medianen schwächsten Arbeitsinformation | Erfüllt | Erfüllt |

Der lokale Rang ist erhalten. Die sauberen Flow-Schutzkriterien verfehlt C mit 8 und 64 Messpunkten. Es gab keine Auswahl nach Außenergebnissen und keine nachträgliche Verschiebung von Grenzwerten. [Eingefrorene Kriterien](protocol.json) · [Rechnerische Entscheidung](results/phase54b_gate.json)

## Wissenschaftlicher nächster Schritt

Das Resultat grenzt den Beitrag der Arbeit ein. Es zeigt auf identischen DS05-Messpunkten, dass entlang der schwachen Sensorrichtung ein kleiner Teil des gesamten Fehlers einen großen Health-Fehler verursachen kann. Unter unbekanntem Gain bleiben Antwortdrift und Fehler in dieser Richtung erhalten, auch bei einer verbesserten Arbeitsgewichtung. Die Fehlergruppen sind empirisch eng gekoppelt. Eine starre physikalische Gruppierung kann gerade die für die Diagnose hilfreichen gemeinsamen Fehlerstrukturen abschwächen.

Für die Thesis ist ein kontrollierter Versuch mit **zusätzlicher unabhängiger Mess- oder Kalibrierinformation für die schwache Flow-Richtung** der sinnvollere nächste Schritt. Ein explizites Beispiel ist ein unabhängig bestimmter relativer Nc-Gain mit vorab festgelegter Kalibrierunsicherheit. Der Test sollte die tatsächlichen Health-Fehler, die Fehlerrichtung und die Sättigung separat gegen J2 und den Forest ohne Nc evaluieren. Welche zusätzliche Information im späteren Einsatz realistisch zugänglich ist, bleibt eine offene Anforderung. Die aktuellen Befunde lassen sich als methodische Grenzen auf Development formulieren. Eine belastbare Aussage zur Übertragung auf reale Triebwerke oder zur Neuheit gegenüber Gas-Path-Diagnostics erfordert weitere Evidenz. [Diagnostikbericht](DIAGNOSTIC_ERROR_PROJECTION_REPORT.md) · [Kovarianzbericht](CONDITIONAL_UNCERTAINTY_REPORT.md)
