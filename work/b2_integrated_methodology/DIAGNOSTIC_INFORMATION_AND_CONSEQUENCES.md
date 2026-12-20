# Warum ein großer Informationsgewinn nur mäßig auf die Reserven wirkt

**Beobachtung.** Die schwache Richtung verläuft an allen drei Punkten fast entlang der thermischen Tangente. Die hypothetische Kalibrierung hebt den kleinsten Eigenwert stark an. Die Temperaturreserve reagiert aber hauptsächlich auf die bereits gut beobachtbare Richtung. Die folgende Rechnung gilt für sechs Kanäle und den gemeinsamen Referenzpunkt mit Gain null.

![Projektion und formaler schwacher Beitrag](figures/geometry.png)

| Punkt | Gain | λ schwach | λ stark | Schwache Richtung (Effizienz / Durchsatz) | Projektion auf thermische Normale | Projektion auf Tangente |
|---|---|---:|---:|---|---:|---:|
| START | frei | 1,369 | 10399 | −0,19377 / 0,98105 | 0,00337 | 0,999994 |
| START | kalibriert | 266,226 | 10439 | −0,18394 / 0,98294 | 0,01338 | 0,999910 |
| STEIG_MITTEL | frei | 1,462 | 11650 | −0,19216 / 0,98136 | 0,00484 | 0,999988 |
| STEIG_MITTEL | kalibriert | 275,054 | 11705 | −0,18175 / 0,98335 | 0,01543 | 0,999881 |
| STEIG_TEILLAST | frei | 1,266 | 8621 | −0,19945 / 0,97991 | 0,00227 | 0,999997 |
| STEIG_TEILLAST | kalibriert | 242,696 | 8650 | −0,18980 / 0,98182 | 0,01211 | 0,999927 |

Die Richtungen gelten bei 0,01 Faktoränderung pro skalierter Einheit und Achse. Das Vorzeichen der betragsgrößten Komponente wird positiv gewählt. Bei einem Punkt und diagonal gewichteten Fehlern entfernt der freie Gain die Nc-Zeile vollständig. Bei einem Nc-Signal mit derselben relativen Arbeits-SD wie das Kalibriersignal wird am Zentrum die Hälfte des verlorenen Rang-eins-Terms zurückgewonnen. Der schwächste Eigenwert ist damit bei START rund 194-mal so groß. Diese Zahl hängt von der kleinen Ausgangsinformation ab.

## Größenordnung am START-Zentrum

Für die folgende Tabelle gelten die Gleichungen (17)–(19) der [Herleitung](INTEGRATED_DERIVATIONS.pdf). Die ersten beiden Zahlen sind Beträge der Antwort pro skalierter Einheit. Die letzten beiden sind jeweils durch die Wurzel des zugehörigen Eigenwerts geteilt.

| Größe | Gain | schwach | stark | R schwach | R stark |
|---|---|---:|---:|---:|---:|
| M_T in K | frei | 0,03366 | 9,99399 | 0,02877 | 0,09800 |
| M_T in K | kalibriert | 0,13375 | 9,99315 | 0,00820 | 0,09781 |
| M_F in lbf | frei | 1,26805 | 376,472 | 1,08379 | 3,69174 |
| M_F in lbf | kalibriert | 5,03825 | 376,441 | 0,30878 | 3,68435 |

Die Richtung dreht sich leicht zur Normalen. Der Informationsgewinn überwiegt diese Drehung. Die formale Gesamtstreuung für M_T sinkt von 0,10214 auf 0,09815 K. Die formale Flow-SD sinkt dagegen von 0,83850 auf 0,06027 Faktor-pp. Der erste Flow-Wert überschreitet bereits die halbe Boxbreite. Eine unbeschränkte Gauß-Näherung kann deshalb die tatsächlich beschränkte Schätzung schlecht beschreiben.

Die gemeinsame Normale von Temperatur und Schub beträgt bei START (0,98039 / 0,19707), bei STEIG_MITTEL (0,98042 / 0,19691). Die geprüften Proportionalitätshebel sind 37,6699 und 17,1650 lbf/K. Die normierten Identitätsreste aus 6.2b liegen unter 2,3·10⁻⁹. In Teillast sind die thermische Normale (0,97945 / 0,20168) und die Schubnormale (0,98042 / 0,19691) ähnlich. Abseits des gemeinsamen Grenzpunkts erzwingt die Ableitung keine Proportionalität.

[Alle Eigenpaare](results/information.csv) · [Einheitsgradienten und Projektionen für beide Kanalsets und alle drei Ausgaben](results/geometry.csv) · [Operatoren für Sensor- und Kalibrierstörung](results/operators.csv) · [Geometrie am jeweiligen Fit](results/fits.csv)

## Was die Projektion nicht beantwortet

Bei START im negativen Rauschfall ohne Kalibrierung beträgt der Flow-Fehler −0,59804 pp. Gleichzeitig bewirkt die Kombination beider Faktoren nur −0,08023 K Temperaturfehler. Der Effizienzfehler von +0,11186 pp kompensiert einen großen Teil der Wirkung. Der kleine Temperaturfehler reicht bei fast verschwindender wahrer Reserve dennoch für eine falsche Ablehnung. Das Beispiel trennt Faktortrennung, physikalischen Fehlerbetrag und die diskrete Entscheidung. Die zwei Margen in die Diagnose zurückzuführen würde dieselben Faktoren ein zweites Mal verwerten.
