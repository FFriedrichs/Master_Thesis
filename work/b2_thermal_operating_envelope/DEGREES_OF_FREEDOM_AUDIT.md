# Welchen Freiheitsgrad hat das stationäre HBTF?

**Ergebnis.** Auf dem regulären lokalen Lösungsast kann die FAR die Last parametrisieren. Nach Vorgabe des Schubs oder einer festen T4 bleibt für die Lastwahl kein Freiheitsgrad übrig. Bei freiem Schub und inaktiver Temperaturschranke verbleibt genau einer. Für die verwendeten Punkte stützt sich diese Aussage auf die Gleichungsstruktur, lokale Rangtests und eine diskrete Lastfortsetzung. Der Nachweis ist bei REISE_M07 unvollständig.

## Modellgrenze

Das Modell ist das [HBTF der festgelegten Revision](https://github.com/OpenMDAO/pyCycle/blob/867f1d6acb340d5a9840ce5a53345aa8893ce133/example_cycles/high_bypass_turbofan.py#L135-L180). DESIGN kalibriert die Flächen und Skalierungen. Die betrachtete Kopie ist OD_full_pwr, auch bei reduzierter Last. OD_part_pwr folgt mit PC = 0,8 und liefert keinen rückgekoppelten Stellwert. Die Flugbedingungen und die beiden Gesundheitsparameter sind für jedes Lastproblem gegeben. Der Einfluss der Parameter auf das Gleichgewicht bleibt in den Ableitungen enthalten.

Nach lokalem Lösen der inneren Gleichungen einschließlich Thermochemie, Verdichterkennfeldern, Düsenströmung und Komponentenbilanzen verbleiben neun explizit untersuchte Zustandskoordinaten. Die Zuordnung benennt die Balance-Ports im Modell. Jede Gleichung hängt im Allgemeinen von mehreren Zuständen ab.

| Koordinate | Geschlossene Bedingung |
|---|---|
| Eintrittsmassenstrom W | Halsfläche der Kerndüse wie im Design |
| BPR | Halsfläche der Nebenstromdüse wie im Design |
| lp_Nmech | Leistungsbilanz LP-Welle mit Fan und LPC |
| hp_Nmech | Leistungsbilanz HP-Welle mit HPC und 250 hp Entnahme |
| NpMap und PRmap der HPT | Korrigierte Drehzahl und korrigierter Durchsatz entsprechen den skalierten Kartenwerten |
| NpMap und PRmap der LPT | Dieselben zwei Gleichungen für die LPT |
| FAR | Eine der folgenden Lastbedingungen oder unabhängige Lastkoordinate |

Drehzahlen, BPR und Massenströme sind abhängige Zustände. Die [Turbinenkarten](https://github.com/OpenMDAO/pyCycle/blob/867f1d6acb340d5a9840ce5a53345aa8893ce133/pycycle/elements/turbine_map.py) werden im Rangtest an ihren vier Balance-Ports geöffnet. Das ändert keine Nebenbedingung in der nichtlinearen Rechnung. Die thermochemischen Größen werden weiterhin intern bestimmt.

## Zwei Fragestellungen

**A · Schubvorgabe.** Die native Option percent_thrust erzwingt PC × Fn_max − Fn = 0 mit PC = 1 und Fn_max gleich dem gesunden lokalen Sollschub. Der Name Fn_max bezeichnet hier einen Eingang. Die Rechnung löst neun Gleichungen für neun Unbekannte. Alternativ kann man T4 als zehnte Unbekannte einführen und zusätzlich T(z) − T4 = 0 verlangen. Beide Formulierungen schließen dieselbe Last. Erst nach dieser Rechnung entscheidet die Temperaturreserve über die Zulässigkeit.

**B · Schub frei, T4 nach oben begrenzt.** Ohne Lastgleichung liefert der Rang 8 der acht Bedingungen G eine eindimensionale Lösungsmenge. Für vorgegebene FAR muss zusätzlich der 8×8-Block nach den übrigen Koordinaten invertierbar sein. Dann liefert der Satz über implizite Funktionen lokal eine eindeutige Lösung. Wenn T4 und Fn entlang der FAR-Kurve streng wachsen und keine andere Schranke früher bindet, ist die Suche auf diesem Intervall mit der Nullstelle bei T4 = 2857 °R abgeschlossen. Die HBTF-Option T4 erlaubt unmittelbar diesen Abgleich. Bei einer Umkehr müssten innere Extremstellen und gültige Intervallenden geprüft werden. Der Übergang zu einer mehrdimensionalen Optimierung würde zusätzliche unabhängige physische Stellgrößen voraussetzen.

## Prüfung des Rangs

Die [Herleitung, Gl. (1)–(7)](OPERATING_ENVELOPE_DERIVATIONS.pdf) definiert die Blöcke. Die zehn Zeilen der offenen Antwortmatrix sind T4, acht Matching-Residuen und Fn. Für ein vorgegebenes T4 enthält die erste Zeile das Residuum T − T4. Die letzte Zeile verwendet Fn − Sollwert, mit umgekehrtem Vorzeichen zum HBTF-Port. Die Spalten sind FAR und die acht anderen Zustände. Alle Spalten sind mit dem jeweiligen Zustandswert skaliert, die Zeilen mit max(1, Betrag der rechten Seite) bzw. dem lokalen Schub. Diese dimensionslosen Skalierungen gelten lokal, auch für den zusätzlich eingeführten T4-Wert. Bei logarithmischen relativen Änderungen ergibt sich für die zusätzliche Spalte −1 in Zeile 1 und sonst null.

| Test in jacobian_rank.csv | Matrix | Erforderlicher Rang |
|---|---|---:|
| free | G nach allen neun Koordinaten | 8 |
| FAR | G ohne FAR-Spalte | 8 |
| T4 | G und Temperaturzeile | 9 |
| Fn | G und Schubzeile | 9 |
| extended | Alle zehn Zeilen einschließlich der zusätzlichen T4-Spalte | 10 |

Für die neun gesunden Zustände kommen die offenen Matrizen aus den [Rohdaten von Phase 6.1](../b2_constant_thrust_physics/raw/). Die offenen Blöcke für die beiden zusätzlichen gesunden Grenzzustände und für den degradierten Kontrollfall bei STEIG_TEILLAST mit dessen zugehöriger Schubgrenze werden neu gebildet. Vor der Linearisierung gleicht die vorhandene Funktion synchronize Zustände und Residuen mit dem geschlossenen Modell ab. Die Singulärwerte bestimmen Rang mit NumPy-Standardtoleranz und Kondition in der 2-Norm. Der Test fordert jeweils vollen Zeilenrang und Kondition unter 10⁸. Die letzte Prüfung löst die acht linearen Gleichungen für eine relative FAR-Änderung von eins und prüft das Vorzeichen von Temperatur- und Schubantwort sowie eine Schubelastizität bezüglich T4 über 0,01.

**Interpretationsgrenze.** Die offene Faktorisierung fällt für den gesunden Volllastpunkt REISE_M07 in [Phase 6.1](../b2_constant_thrust_physics/raw/condition_A.csv) aus. Das ist eine Lücke im Rangnachweis. Ein Rangdefekt des geschlossenen Systems oder eine zweite Lösung lässt sich daraus nicht ableiten. Bei REF ist ein voller Rang innerhalb der ausgewählten Interpolationszelle mit einem Knick an der Zellgrenze vereinbar. Für das gesamte Raster kommen daher zusätzlich die Richtungen der Sekanten, die lokalen Lastableitungen des geschlossenen Modells und die Schrittweiten der Zustandsänderungen zum Einsatz. Isolierte Lösungszweige oder Umkehrstellen zwischen Stützstellen sind damit nicht ausgeschlossen.

[Alle Rangtests](results/jacobian_rank.csv) · [Lastpfade](results/paths.csv) · [Solver- und Grenzprüfung](SOLVER_AND_BOUNDARY_AUDIT.md)

## Numerischer Befund

Bei zwölf der 13 untersuchten Zentren sind alle fünf Blöcke berechenbar und haben den geforderten Rang. Das umfasst acht gesunde historische Punkte und die vier neuen Prüfungen. Die folgenden Bereiche gelten nur für diese zwölf Zentren, einschließlich der ausgewählten Zelle bei REF.

| Block | Kleinste Kondition | Größte Kondition |
|---|---:|---:|
| free | 305,59 | 1.729,25 |
| FAR | 384,34 | 3.150,84 |
| T4 | 403,14 | 3.105,21 |
| Fn | 313,17 | 1.783,01 |
| extended | 315,51 | 1.833,10 |

Der kleinste relative Anstieg der T4 nach FAR beträgt 0,648 und der des Schubs nach FAR 2,009. Die Schubelastizität nach T4 liegt zwischen 3,079 und 4,094. Keiner der berechenbaren Blöcke erreicht die Konditionsgrenze. Das erlaubt die lokale Parametrisierung an regulären Zentren. Auch bei einer gut konditionierten Matching-Matrix können die beiden Gesundheitsrichtungen im Ausgaberaum nahezu parallel sein. Diese beiden Konditionsfragen müssen getrennt bleiben.
