# Schätzunsicherheit und Trennbarkeit der HPC-Kennfeldfaktoren

**Masterarbeit B2 · Phase 2 · 5. Dezember 2026**

Im generischen pyCycle-High-Bypass-Turbofan reagieren die Sensoren verschieden auf Efficiency- und Flow-Capacity-Änderungen. Die inverse Schätzung von Flow bleibt unter den untersuchten Rauschannahmen deutlich unsicherer. Bei 0,1 % unabhängigem Sensorrauschen beträgt die lokale theoretische Standardabweichung am Referenzpunkt **0,100 Prozentpunkte für Efficiency und 0,428 Prozentpunkte für Flow**. Unterschiedliche Betriebspunkte können fehlendes `Nc` teilweise kompensieren. Gleichbleibende Messoffsets und die Verzerrung des linearen Vorwärtsmodells bleiben eigenständige Fehlerquellen.

## Versuchsaufbau

- Verwendet wurden die neun geprüften Nominallösungen und die ±0,1-%-Sensitivitäten der Phase 1. Die sieben Sensoranaloga sind T24, T30, T48, P24, Ps30, Nc und Wf. Die sieben Beobachtungen werden pro Betriebspunkt durch ihre jeweiligen archivierten Nominalbeträge geteilt. Die äußeren Flugbedingungen, T4-Sollwerte und Nominalwerte werden als bekannt vorausgesetzt.
- Aus den archivierten nichtlinearen pyCycle-Antworten stammen 53 gültige Degradationsfälle und neun Nominalfälle. Die Einzelabsenkung des Efficiency-Faktors um 3 % bei `STEIG_TIEF` bleibt wegen der in Phase 1 verletzten Wellenleistungsbilanz ausgeschlossen. Diese Abdeckung gilt ebenfalls für gemeinsame Schätzungen. Ein Fall wird nur gebildet, wenn eine gültige Wahrheit für jeden beteiligten Punkt vorliegt.
- Die Parameter sind die Änderungen der beiden pyCycle-Faktoren relativ zu ihrem Nominalwert 1. **Ein Prozentpunkt (pp)** entspricht hier einer Faktoränderung von 0,01. Jede Mehrpunkt-Schätzung verwendet ein einziges gemeinsames Faktorenpaar.
- Das Hauptszenario verwendet unabhängige zentrierte normalverteilte Fehler mit einer Standardabweichung von 0,1 % des jeweiligen Nominalwerts. Die theoretische Skalierungsreihe umfasst 0,01 %, 0,05 %, 0,1 %, 0,25 %, 0,5 % und 1 %. Die Werte sind hypothetisch.

### Gewichtung und Offsets

Für die relative Sensoränderung mit Kovarianz Σ wird ihre Cholesky-Zerlegung Σ = LLᵀ verwendet. Der gewichtete Jacobian ist Jw = L⁻¹J. Die Fisher-Information ist JwᵀJw und die lokale Parameterkovarianz ihr Inverses. Der Code berechnet die Kovarianz über die Singulärwertzerlegung. Die 95-%-Ellipsen verwenden das 95-%-Quantil der χ²-Verteilung mit zwei Freiheitsgraden. Die Tabellen enthalten außerdem beide Singulärwerte, Konditionszahl, Kovarianzeinträge, Fehlerschätzkorrelation und Ellipsenparameter.

Das heterogene Szenario setzt für T24, T30, T48, P24, Ps30, Nc und Wf jeweils 0,08 %, 0,10 %, 0,15 %, 0,12 %, 0,20 %, 0,04 % und 0,15 % Standardabweichung an. Für die korrelierten Varianten beträgt die Korrelation zwischen je zwei Temperaturen 0,60 und zwischen den beiden Drücken 0,50. Die übrigen Kreuzkorrelationen sind null. Alle verwendeten Kovarianzmatrizen sind positiv definit.

Bei den Mehrpunkt-Szenarien kommt optional je Sensor ein gemeinsamer, normalverteilter **relativer Offset** hinzu. Er hat 0,1 % oder 0,25 % Standardabweichung und bleibt über alle Punkte und Wiederholungen eines Schätzversuchs gleich. Für dieses Szenario kennt der Schätzer die Kovarianz der Offsets, ihre realisierten Werte bleiben unbekannt. Die Mehrpunkt-Kovarianz enthält dadurch gemeinsame Anteile außerhalb der Diagonalblöcke. Zusätzlich prüft ein separater Stresstest einen unbeachteten, festen Offset von **+0,1 % bei Nc und −0,1 % bei Ps30**. Angezeigte Standardabweichungen für diesen Stresstest decken die zufällige Streuung ab. Der dadurch verursachte systematische Bias wird zusätzlich angegeben.

## 1. Lokale Schätzunsicherheit

| Betriebspunkt | Efficiency-SD (pp) | Flow-SD (pp) | Korrelation der Schätzfehler |
|---|---:|---:|---:|
| REF | 0,100 | 0,428 | −0,744 |
| BODEN | **0,043** | 0,465 | −0,710 |
| START | 0,090 | 0,431 | −0,911 |
| STEIG_TIEF | 0,093 | 0,431 | −0,909 |
| STEIG_MITTEL | 0,091 | 0,425 | −0,837 |
| STEIG_TEILLAST | 0,096 | 0,453 | −0,921 |
| REISE_M07 | 0,101 | 0,435 | −0,620 |
| REISE_TEILLAST | 0,092 | 0,435 | −0,900 |
| REISE_M07_TEIL | 0,088 | **0,421** | −0,790 |

Alle Werte gelten für die zentrale Sekante und 0,1 % unabhängiges Rauschen. Der bodennahe Punkt liefert die geringste absolute Unsicherheit für Efficiency. Der Reisepunkt mit Mach 0,7 und niedrigerer T4 liefert die geringste absolute Unsicherheit für Flow. Am besten konditioniert war in Phase 1 `REISE_M07`. Die Konditionszahl misst die relative Verstärkung in verschiedenen Richtungen, während die absoluten Unsicherheiten zusätzlich von der Stärke der Sensorantworten abhängen.

Flow hat bei gleich skaliertem unabhängigem Rauschen über die neun Punkte eine **4,23- bis 10,71-mal** höhere Standardabweichung als Efficiency. Im heterogenen, korrelierten Szenario bleibt die Flow-SD rund **2,94- bis 4,62-mal** höher. Bei gleichen unabhängigen Sensorfehlern wachsen die theoretischen Standardabweichungen proportional zur angenommenen Rauschhöhe. Für den Referenzpunkt bedeutet das beim Übergang von 0,01 % auf 1 % einen Anstieg von 0,010 auf 1,002 pp für Efficiency und von 0,043 auf 4,277 pp für Flow.

### Einseitige Kontrolle am Referenzpunkt

| Linearisierung bei 0,1 % Parameter-Schritt | Efficiency-SD (pp) | Flow-SD (pp) | Fehlerkorrelation |
|---|---:|---:|---:|
| Zentral | 0,1002 | 0,4277 | −0,744 |
| Einseitig, abnehmende Faktoren | 0,0976 | 0,4246 | −0,813 |
| Einseitig, zunehmende Faktoren | 0,1018 | 0,4309 | −0,691 |

Die isolierten marginalen Standardabweichungen sind in diesem Fall ähnlich. Die gemeinsame Fehlerstruktur ändert sich sichtbar. Phase 1 zeigte am selben Punkt große Richtungsunterschiede im Jacobian und überquerte Kennfeldknoten. Die Übereinstimmung der marginalen Unsicherheiten ist daher kein Nachweis einer einheitlichen lokalen Ableitung. Die zentralen und einseitigen Werte beschreiben jeweils eine angenommene lokale Richtung oder Sekante.

## 2. Sensorverfügbarkeit und Qualität von Nc

Bei gleich genau angenommenen Sensoren und im heterogenen, korrelierten Szenario verursacht die Ablation von **Nc an allen neun Punkten die größte Vergrößerung der 95-%-Ellipsenfläche** unter den sieben Einzelablationen. Am Referenzpunkt steigt ohne Nc bei 0,1 % unabhängigen Fehlern die Unsicherheit von 0,100 auf **0,859 pp** für Efficiency und von 0,428 auf **4,010 pp** für Flow. Die Ellipsenfläche steigt um den Faktor **9,67**. Ohne Ps30 oder Wf steigt sie dort um die Faktoren 1,38 bzw. 1,37.

Bei 0,5 % Nc-Unsicherheit und unverändert 0,1 % bei allen übrigen Sensoren bleibt Nc in allen neun Fällen der wichtigste Sensor nach dem Flächenkriterium. Bei 1 % Nc-Unsicherheit gilt das noch an **sechs von neun** Punkten. Am Referenzpunkt hat dann Wf den größten Einfluss auf die Ellipsenfläche. Bei 2 % Nc-Unsicherheit liegen jeweils Ps30, Wf oder P24 vorn. Diese Rangfolge hängt von Betriebspunkt, Unsicherheitsannahmen und gewähltem Kriterium ab. Die Tabellen zeigen zusätzlich die Änderung je Zielgröße. Der eigenständige Nc-Genauigkeitssweep reicht von 0,01 % bis 5 %.

## 3. Gemeinsame Betriebspunkte und Wiederholungen

Die theoretische Auswertung umfasst alle 36 Zweierkombinationen und für jeden Punkt zwei sowie neun Wiederholungen. Bei unabhängigen Fehlern sinkt die Standardabweichung durch Wiederholung desselben Punkts um 1/√n. Mit unterschiedlich geformten Sensorantworten kann ein Mehrpunkt-Versuch darüber hinaus zusätzliche Richtungsinformation liefern.

| Design | Efficiency-SD (pp) | Flow-SD (pp) | Flow-SD ohne Nc (pp) |
|---|---:|---:|---:|
| REF | 0,100 | 0,428 | 4,010 |
| 2 × REF | 0,071 | 0,302 | 2,836 |
| REF + REISE_M07 | 0,071 | 0,304 | 2,221 |
| BODEN + REISE_M07 | 0,037 | 0,305 | 0,707 |
| 9 × REF | 0,033 | 0,143 | 1,337 |
| 9 × REISE_M07 | 0,034 | 0,145 | 0,986 |
| Alle neun Punkte | 0,025 | 0,129 | 0,267 |

Unter den Zweierkombinationen ergibt `BODEN + STEIG_TIEF` die kleinste theoretische Flow-SD (0,243 pp). Die kleinste Flow-SD einer Zweifachwiederholung beträgt 0,298 pp bei `REISE_M07_TEIL`. Für Efficiency liefert der zweimal gemessene Bodenpunkt mit 0,031 pp einen kleineren Fehler als jede Zweierkombination. Die Paaranalyse verwendet lokale Nominalinformation. Für `BODEN + STEIG_TIEF` fehlt die gültige nichtlineare Wahrheit für isolierte 3-%-Efficiency-Degradation.

Der Ausgleich fehlender Nc-Werte durch veränderte Antwortprofile ist besonders klar. Alle neun verschiedenen Punkte senken die Flow-SD ohne Nc auf 0,267 pp. Neun REF-Wiederholungen erreichen ohne Nc 1,337 pp. Mit Nc und 0,1 % zufälligem persistentem Offset steigt die Flow-SD auf **0,451 pp** für neun REF-Wiederholungen und **0,241 pp** für die neun verschiedenen Punkte. Ohne Nc erreicht das diversifizierte Design unter derselben Offsetannahme **0,280 pp**. Der starke theoretische Mehrpunktgewinn setzt die gemeinsame Faktoränderung und das angenommene Offsetmodell voraus.

Beim festen Nc/Ps30-Offset bleibt der theoretische Flow-Bias von ungefähr **−0,483 pp** bei einer und bei neun REF-Messungen bestehen. Die neun verschiedenen Punkte reduzieren ihn in diesem konkreten Test auf **−0,383 pp**. Bei nominaler Wahrheit fällt die empirische Flow-Intervallabdeckung mit dem unbeachteten Offset von 93,6 % auf 8,3 % bei neun REF-Wiederholungen und von 95,6 % auf 16,5 % bei allen neun Punkten. Mehrfachmessungen verringern die unabhängige Streuung und können eine unveränderte Verzerrung dadurch deutlicher machen.

## 4. Inverse Monte-Carlo-Schätzung

**494 Szenarien mit je 1.000 Ziehungen**, insgesamt 494.000 verrauschte Beobachtungsvektoren pro Schätzmethode. Die neun Einzelpunkte mit allen verfügbaren Wahrheiten wurden bei 0,01 %, 0,1 %, 0,5 % und 1 % unabhängigem Sensorrauschen geprüft. Gezielte Tests umfassen die drei Fokus-Betriebspunkte, ungleiche und korrelierte Unsicherheiten, hohes Nc-Rauschen, fehlendes Nc, ausgewählte Paare, Wiederholungen, alle neun Punkte und persistente Offsets. Die Hauptvergleiche nutzen identische Rauschrealisierungen und einen separaten rauschfreien Lauf. Dieselben Standardnormalzahlen werden je Gruppe und Wahrheitsfall für die jeweiligen Kovarianz- und Sensorvergleiche wiederverwendet.

| Variante | Näherung im Vorwärtsmodell | Zulässige Parameteränderungen |
|---|---|---|
| A_free | Zentral | Unbegrenzt |
| A_signed | Zentral | −4 bis +4 pp |
| A_deg | Zentral | −4 bis 0 pp |
| B_signed | Stückweise, getrennte einseitige Spalten pro Parametervorzeichen | −4 bis +4 pp |
| B_deg | Einseitige Spalten in Abnahmerichtung | −4 bis 0 pp |

A und B minimieren denselben kovarianzgewichteten quadratischen Sensorfehler. B_signed prüft die vier Vorzeichenbereiche und wählt die Lösung mit dem kleinsten gewichteten Sensorresiduum. Die Grenzen sind Studienannahmen. Das Intervall −4 bis 0 pp setzt die Richtung bereits vor der Schätzung voraus. Das Experiment umfasst simulierte Abnahmen und Nominalfälle, die Güte für tatsächliche Zunahmen wurde nicht untersucht.

Die Ergebnistabelle enthält MAE, RMSE, Bias als Schätzung minus Wahrheit, Fehler-SD, die 2,5-/97,5-%-Quantile des signierten Fehlers, das 95-%-Quantil des absoluten Fehlers, Abdeckung und mittlere Breite der theoretischen 95-%-Intervalle sowie Cross-Target- und Vorzeichenfehler. Ein Cross-Target-Fehler ist die geschätzte Änderung des wahren Nullparameters bei einer Einzelvariation. Falsche Vorzeichen zählen nur für tatsächlich von null verschiedene Faktoren. Schätzungen eines aktiven Faktors an oder nahe null werden separat erfasst. In allen A/B-Szenarien ergab sich eine numerische Lösung.

### Rauschfreier Vergleich und Cross-Target-Fehler

| Verfahren | Gesamt-MAE Eff./Flow (pp) | Cross-Target-MAE Eff./Flow (pp) |
|---|---:|---:|
| A_free | 0,095 / 0,171 | 0,035 / 0,239 |
| A_deg | 0,097 / 0,153 | 0,033 / 0,234 |
| B_signed | 0,087 / 0,136 | 0,030 / 0,222 |
| B_deg | 0,081 / 0,122 | 0,028 / 0,179 |

Das Mittel gewichtet jeden gültigen Einzelpunkt-Wahrheitsfall gleich. Die Cross-Target-Spalte mittelt nur Einzelvariationen des jeweils anderen Faktors. Beim Referenzpunkt und wahrer isolierter −1-pp-Efficiency-Änderung schätzt A_free zusätzlich eine Flow-Änderung von **−0,218 pp**. B_signed liefert in diesem Fall nahezu 0 pp Flow-Änderung. Bei gemeinsamer −3-pp-Änderung am selben Punkt erreicht B_deg für Flow die untere Grenze von −4 pp. Die zentrale freie Lösung liegt bei −4,944 pp. Solche Fehler bestehen ohne Messrauschen. Sie zeigen die begrenzte Gültigkeit einer am Nominalpunkt bestimmten linearen Approximation.

### Verrauschte Einzelpunkt-Ergebnisse

| Sensor-SD | Variante | RMSE Eff./Flow (pp) | 95-%-Abdeckung Eff./Flow | Intervallbreite Eff./Flow (pp) |
|---|---|---:|---:|---:|
| 0,01 % | A_free | 0,098 / 0,191 | 42,3 % / 54,3 % | 0,035 / 0,171 |
| 0,01 % | B_deg | 0,083 / 0,138 | 48,8 % / 64,3 % | 0,034 / 0,171 |
| 0,10 % | A_free | 0,152 / 0,517 | 78,2 % / 89,4 % | 0,346 / 1,709 |
| 0,10 % | A_deg | 0,135 / 0,409 | 80,2 % / 91,3 % | 0,346 / 1,709 |
| 0,10 % | B_deg | 0,122 / 0,388 | 81,0 % / 92,6 % | 0,344 / 1,708 |
| 0,50 % | A_free | 0,472 / 2,209 | 93,1 % / 94,6 % | 1,731 / 8,547 |
| 1,00 % | A_free | 0,900 / 4,374 | 94,6 % / 94,9 % | 3,462 / 17,093 |
| 1,00 % | B_deg | 0,477 / 1,735 | 99,7 % / 100,0 % | 3,440 / 17,082 |

Die Tabelle zeigt Mittelwerte der Metriken über 62 gültige Einzelpunktfälle pro Sensor-SD. Es werden ungekürzte lokale Wald-Intervalle je Schätzung verwendet. Bei B_signed stammt die Kovarianz aus dem ausgewählten Vorzeichenbereich. An Grenzen und bei Wechseln des Bereichs ist diese Intervallform ein Diagnosemaß mit erwartbar abweichender Abdeckung.

Im Vergleich mit identischen Grenzen verbessert B_deg bei 0,1 % Rauschen den RMSE in **29 von 62** Fällen für Efficiency und **38 von 62** für Flow. Der mittlere Vorteil ist ungleich verteilt. Bei `REISE_M07` mit isolierter −3-pp-Efficiency-Änderung steigt der Flow-RMSE beispielsweise von **0,657 auf 0,682 pp**. Bei 1 % Rauschen entsteht der größte Teil des Unterschieds zu A_free bereits durch die Grenzen in A_deg. Die breiten Intervalle bleiben dabei formal um die begrenzte Schätzung gelegt. Ihre hohe Abdeckung zeigt keine erhöhte Sensorinformation.

Bei 1-pp-Degradation und 1 % unabhängigem Rauschen hat A_free im Mittel für rund **40 %** der aktiven Flow-Fälle ein falsches Vorzeichen. B_deg unterbindet positive Schätzungen durch die Obergrenze und setzt in etwa **46 %** dieser aktiven Flow-Fälle die Schätzung effektiv auf null. Bei 0,1 % Rauschen erklärt der Linearisierungsbias einen größeren Teil der Abweichung. Für den Nominalfall am Referenzpunkt stimmen die empirischen A_free-Standardabweichungen (0,099 / 0,426 pp) mit den theoretischen (0,100 / 0,428 pp) überein. Das prüft Rauschskalierung und WLS-Implementierung unter korrekter lokaler Mitte.

## 5. Begrenzter Pilot mit direkter pyCycle-Rückschätzung

Der Vorversuch am Referenzpunkt reproduzierte in 18 direkten Vorwärtsaufrufen den rauschfreien Fall mit beiden Faktoren bei 0,97. Die Optimierung dauerte rund 263 Sekunden mit Rücksetzen auf den Nominalzustand für jeden Aufruf. Darauf aufbauend wurden nur drei Fälle an zwei Punkten geprüft, jeweils rauschfrei und mit der ersten gepaarten Ziehung bei 0,1 % Sensorrauschen. Für C wurde der gewichtete Sensorfehler mit einer Trust-Region-Least-Squares-Methode minimiert. Jedes Residuum löst das unveränderte pyCycle-Vorwärtsproblem mit den vorgegebenen Faktoren. Die numerische Jacobian-Berechnung nutzt einen relativen Schritt von 2 × 10⁻⁵ an Faktoren nahe 1. Die Parametergrenzen sind −4 bis 0 pp, die Startwerte kommen aus B_deg. Die gespeicherten Zustände bereits gültiger Läufe dienen als Startpunkte für den pyCycle-Solver.

| Fall | Sensorrauschen | Fehler A_deg Eff./Flow (pp) | Fehler B_deg Eff./Flow (pp) | Fehler C Eff./Flow (pp) |
|---|---|---:|---:|---:|
| REF · nur Efficiency −1 pp | 0 | −0,113 / −0,218 | −0,008 / 0,000 | +0,000 / −0,000 |
| REF · beide −3 pp | 0 | −0,871 / −1,000 | −0,479 / −1,000 | +0,000 / −0,000 |
| REISE_M07 · nur Flow −3 pp | 0 | −0,031 / −0,098 | −0,031 / −0,097 | −0,000 / +0,000 |
| REF · nur Efficiency −1 pp | 0,1 % | +0,058 / −0,913 | +0,158 / −0,670 | +0,152 / −0,689 |
| REF · beide −3 pp | 0,1 % | −0,918 / −1,000 | −0,505 / −1,000 | +0,056 / −0,362 |
| REISE_M07 · nur Flow −3 pp | 0,1 % | −0,056 / +0,267 | −0,056 / +0,268 | −0,058 / +0,331 |

Die sechs Optimierungen meldeten Konvergenz. Die **91 tatsächlichen pyCycle-Auswertungen** in den sechs Fits bestanden die Physikprüfungen. Nach Einrichtung und Nominallauf dauerten die Fits rund 27–87 Sekunden mit 9–27 Vorwärtsaufrufen je Fit. Der größte rauschfreie absolute Fehler von C lag unter 0,0005 pp. Unter Rauschen bessert C im gemeinsamen −3-pp-Referenzfall beide Schätzungen gegenüber A_deg und B_deg. Der Flow-Fehler ist in den beiden übrigen Stichproben größer als bei B_deg. Je Fall liegt nur eine verrauschte Ziehung vor. Für C lässt sich daraus keine belastbare RMSE-, Abdeckungs- oder Konvergenzrate über Rauschrealisierungen ableiten. Die Pilotdateien enthalten die einzelnen Fits, die zugehörigen Sensorbeobachtungen und die Prüfergebnisse der Vorwärtsläufe.


## 6. Schlussfolgerungen und Grenzen

1. **Einfluss des Messrauschens.** Die hypothetische Sensorstandardabweichung skaliert die theoretische Parameterstreuung proportional. In der Rückschätzung aus nichtlinearen Daten bleibt bei kleinem Rauschen ein substanzieller Approximationsfehler. Bei großem Rauschen gewinnen Modellgrenzen und Sensorunsicherheit an Bedeutung.
2. **Flow gegenüber Efficiency.** Die marginale Flow-Unsicherheit ist in jeder geprüften lokalen Kovarianzvariante mit vollständiger Sensorik größer. Bei Einzelvariationen ist der rauschfreie mittlere Cross-Target-Fehler des inaktiven Flow-Faktors größer als der des inaktiven Efficiency-Faktors.
3. **Rolle von Nc.** Nc ist für die meisten plausibilitätsorientierten Szenarien im Modell entscheidend. Im bewusst erhöhten Nc-Rauschraster verschiebt sich die Wichtigkeit zu Ps30, Wf oder P24. Die Skala dieses Übergangs ist hypothetisch.
4. **Günstige Betriebspunkte.** Bodennahe Bedingungen liefern im Modell die beste absolute Efficiency-Präzision, `REISE_M07_TEIL` die beste Flow-Präzision eines Einzelpunkts. Paare können bei Flow gegenüber einer gleich großen Wiederholungsstichprobe einen zusätzlichen Gewinn bringen.
5. **Mehrpunkt-Kompensation.** Ohne Nc kann eine Mischung verschiedener Betriebspunkte einen großen Teil der verlorenen lokalen Präzision zurückgewinnen. Stabile Sensoroffsets bleiben für Wiederholungen relevant. Der kombinierte Effekt hängt vom gemeinsam angenommenen Faktorenpaar und von der Offsetstruktur ab.
6. **Kennfeldgrenzen.** Einseitige Jacobians verbessern einzelne Fälle, vor allem am geknickten Referenzpunkt. Sie beseitigen den Approximationsfehler bei stärkeren Änderungen nur teilweise. Theoretische Fisher-Ellipsen gelten für die gewählte Linearisierung, bekannte Kovarianz und korrekt modellierte mittlere Sensorantwort.
7. **Phase 3.** Eine größere nichtlineare Studie ist als gezielte Prüfung sinnvoll, vor allem für gemeinsame stärkere Änderungen und zur getrennten Bewertung von Modellfehler, Messoffset und Optimierungsverhalten. Ein belastbarer Vergleich benötigt mehr gepaarte Rauschziehungen, mehrere Startzustände und eine Erfassung von Laufzeit und Konvergenz. Er kann auf den vorhandenen validierten Vorwärtsläufen aufbauen. Ein später approximiertes Vorwärtsmodell braucht neue, unabhängige pyCycle-Stützprüfungen.

Dies ist eine modellinterne praktische Identifizierbarkeitsanalyse. Unsicherheiten in den äußeren Betriebsgrößen, Modellabweichungen und reale Sensorspezifikationen liegen außerhalb der untersuchten Annahmen. Die pyCycle-Kennfeldfaktoren und N-CMAPSS-Health-Modifikatoren besitzen hier keine kalibrierte Zuordnung. Für diese Phase wurden keine DS05-Daten verwendet und keine KI-Modelle trainiert.

## Ablage und Reproduzierbarkeit

Die Ergebnisdateien, Rohschätzungen, fünf Grafiken, Prüfprotokolle und Python-Skripte liegen in `work/b2_noise_identifiability`. `AUSFUEHRUNG.md` dokumentiert die Schritte, Softwareversionen und Monte-Carlo-Dateiformate. `verification.log` dokumentiert die unabhängige Nachrechnung von 121 theoretischen Kovarianzmatrizen und 9.880 Zeilen der MAE-, RMSE- und Bias-Auswertung. In 13 Kovarianz- und Sensor-Kontrollen wurden die A/B-Lösungen zusätzlich mit einem unabhängigen Least-Squares-Solver reproduziert.
