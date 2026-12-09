# Nichtlineare inverse Schätzung der HPC-Kennfeldfaktoren

**Masterarbeit B2 · Phase 3 · 5. Dezember 2026**

**Ein geprüftes nichtlineares Surrogat verbessert im Modell die gemeinsame Schätzung beider HPC-Kennfeldfaktoren.** Bei 0,1 % angenommenem Sensorrauschen sinkt der mittlere Einzelpunkt-MAE gegenüber der einseitigen Schätzung von 0,098 auf 0,047 Prozentpunkte für Efficiency und von 0,370 auf 0,246 für Flow. Der Nutzen der Mehrpunkt-Schätzung hängt von Sensorverfügbarkeit und Fehlerstruktur ab. Bei vollständiger Sensorik und unabhängigem Rauschen unterscheidet sich die Flow-Güte von drei verschiedenen Betriebspunkten und drei Referenzwiederholungen kaum. Die Studie liefert überprüfbare Hypothesen für eine spätere DS05-Validierung.

## Versuchsaufbau

Das Experiment verwendet den in Phase 0–2 geprüften High-Bypass-Turbofan in pyCycle für `REF` (35.000 ft, Mach 0,8, T4 2.857 °R), `BODEN` (0 ft, Mach 0,001, T4 2.400 °R) und `REISE_M07` (35.000 ft, Mach 0,7, T4 2.857 °R). Die Regelungsgröße T4, Flugbedingungen, Geometrie, Kennfelder und Nominal-Kalibrierung wurden je Punkt beibehalten. Verwendet wurden die sieben Sensoranaloga T24, T30, T48, P24, Ps30, Nc und Wf. Die Sensorantwort wird relativ zum Nominalwert des jeweiligen Betriebspunkts angegeben. Absolute Vorwärtsfehler werden zusätzlich in °R für Temperaturen, psia für Drücke, rpm für Nc und lbm/s für Wf geführt. Eine Änderung eines Faktors um 0,01 entspricht einem Prozentpunkt (pp).

Die zentrale Schätzung **A** und die einseitige Schätzung **B** verwenden dieselben archivierten Sensitivitäten wie Phase 2. **C** löst das echte pyCycle-Modell innerhalb einer beschränkten Least-Squares-Optimierung. **D** minimiert dasselbe gewichtete Sensorresiduum mit einem interpolierten Vorwärtsmodell. In der Hauptanalyse sind die Grenzen für alle Methoden 0,96 bis 1,00 für beide Faktoren. Die zusätzlichen linearen Kontrollen lassen Zunahmen bis +4 pp zu oder heben im Fall von A die Grenzen vollständig auf. Dadurch lässt sich ein Vorteil durch die Vorannahme einer Abnahme von einem Vorteil der nichtlinearen Modellform unterscheiden.

### Beobachtungen und Gewichtung

- Die acht neuen pyCycle-Prüfkombinationen pro Betriebspunkt liegen zwischen den Stützstellen. Sie enthalten zwei stärkere asymmetrische Kombinationen, eine gleichmäßige Kombination, Einzelabsenkungen und drei nominalnahe Variationen. Diese neuen Läufe wurden von der Interpolation ausgeschlossen. Für den Nominalfall dient die archivierte pyCycle-Referenz als bekannter physikalischer Anker.
- Die Beobachtungen stammen aus den echten pyCycle-Antworten dieser Fälle. Für die ausgewählten Szenarien wurden je 1.000 gemeinsame normalverteilte Fehlervektoren bei 0,01 %, 0,1 % und 0,5 % nomineller Sensorstandardabweichung erzeugt. Die primären Vergleiche verwenden dieselben Beobachtungen, Kovarianzen und Boxgrenzen. Die Grenzen beziehen sich auf die absoluten Faktoren. Die berichteten Fehler beziehen sich auf die Änderung relativ zu 1.
- Der Mehrpunktvergleich hält das Faktorenpaar über alle drei Beobachtungen konstant. Die drei Referenzwiederholungen und die drei verschiedenen Betriebspunkte verwenden dieselben Standardnormalzahlen. In der Offsetkontrolle kombiniert die Kovarianz 0,1 % unabhängiges Rauschen und je Sensor einen gemeinsamen zufälligen relativen Offset mit 0,1 % Standardabweichung. Die Optimierung kennt die Kovarianz. Der realisierte Offset ist ihr unbekannt. Die Sensorablation verwirft Nc nach der gemeinsamen Ziehung.
- Je Szenario werden MAE, RMSE, Bias, Fehlerstreuung, 95-%-Quantil des absoluten Fehlers, Cross-Target-MAE, falsche Vorzeichen, Grenztreffer, Laufzeit und fehlgeschlagene Fits getrennt berichtet. Cross-Target-MAE bezeichnet den absoluten Fehler des unveränderten Faktors bei einer Einzelvariation des anderen. Nahe Null abgestellte Schätzungen tatsächlicher Abnahmen werden separat vom falschen Vorzeichen erfasst. Angegeben werden deskriptive gepaarte Fehlerdifferenzen. Die Studie berechnet keine Unsicherheitsintervalle für die geschätzten nichtlinearen Faktoren.

### Gültigkeit und vorher festgelegte Anforderungen

Auf dem 5×5-Raster werden nur validierte Stützstellen verwendet. Beide Interpolatoren benötigen alle vier gültigen Eckpunkte der jeweiligen Zelle und bleiben im untersuchten Faktorbereich. Geprüft werden bilineare Interpolation und eine feste Diagonaltriangulierung. Der globale D-Vergleich berücksichtigt alle gültigen Zellen. Für bilineare Zellen werden Innenkandidaten aus der stationären Bedingung sowie die vier Kanten ausgewertet. Für die zwei affinen Dreiecke pro Zelle werden Innenlösung und Kanten einschließlich der Diagonalen geprüft. Unabhängige numerische Kontrollen prüfen die gewichteten Zielfunktionswerte.

Die Akzeptanz verlangt je Aufbau acht gültige und abgedeckte Prüffälle, einen medianen vorwärtsgerichteten gewichteten Sensor-RMSE von höchstens 0,5 und ein Maximum von höchstens 1,0 in Einheiten der angenommenen Sensorunsicherheit. Der größte standardisierte Einzelsensorfehler darf höchstens 2,0 betragen. Zusätzlich muss der größere der zwei absoluten inversen Fehler pro rauschfreiem Prüffall im Median ≤ 0,25 pp und im Maximum ≤ 0,50 pp sein. Unter den geeigneten Interpolatoren entscheidet der kleinere gewichtete Vorwärts-RMS über die Prüffälle. Vergleiche mit nicht ausreichender Validierung sind als explorativ gekennzeichnet. Die Auswahl der Interpolationsfamilie und der anschließende Rauschvergleich nutzen dieselben physikalischen Prüffälle. Die Zufallsziehungen sind neu. Rauschfreie D-Fits verwenden den Interpolator, der für 0,1 % gewählt wurde. Die rauschfreie Schätzung dient als Approximationskontrolle. Das begrenzt Aussagen zur Stabilität auf weiteren Betriebspunkten und ungeprüften Faktorbereichen.

## 1. Reproduktion und direkte pyCycle-Optimierung

Für die Reproduktion wurden die Phase-2-Beobachtungen anhand der archivierten realen Vorwärtsläufe und Rauschseeds neu erzeugt. Der Startwert stammt aus der Schätzung B mit denselben Grenzen. Zur Startwertkontrolle wurden drei vorab festgelegte Fits mit dem festen Faktorenpaar 0,982/0,982 wiederholt. Jeder direkte Fit verwendet Trust-Region Least Squares. Die Reproduktionen und die neuen Fits an REF und BODEN verwenden numerische Differenzen. Für die neuen Fits an REISE_M07 verwendet der Schätzer die totalen Ableitungen aus OpenMDAO. In einer separaten Kontrolle bei 0,985/0,985 wichen beide Ableitungsspalten relativ um weniger als 0,004 % von numerischen Differenzen ab. Die Prüfung umfasst diesen einen Faktorpunkt. Die gewichtete Zielfunktion und die Prüfungen der physikalischen Gültigkeit entsprechen den übrigen direkten Fits. Ein fehlerhafter Vorwärtsaufruf wird mit einem nominalen Solver-Zustand erneut versucht, wenn sich dieser vom ersten Start unterscheidet. Bei einem zweiten Fehlschlag endet der Optimierungslauf. Der Fehlschlag bleibt in der Auswertung. Ein Fit, der die maximale Evaluationszahl erreicht, bleibt separat als nicht konvergiert vermerkt, auch bei kleinem Endresiduum.

Alle sechs mit B gestarteten Phase-2-Fits konvergierten erneut. Die zuvor archivierten Beobachtungen stimmten mit den rekonstruierten Vektoren überein. A und B wurden mit denselben Beobachtungen, Kovarianzen und Boxgrenzen unabhängig nachgerechnet. Die maximalen Abweichungen zwischen den alten und neuen direkten Schätzungen betragen rund 0,000005 pp für Efficiency und 0,000034 pp für Flow. Der größte Unterschied im gewichteten Residuenquadrat liegt unter 0,000001.

Zwei der drei alternativen Starts konvergierten mit praktisch denselben Residuen wie die B-Starts. Der rauschfreie isolierte Efficiency-Fall am Referenzpunkt erreichte aus dem festen Alternativstart das Evaluationslimit. Seine Schätzung lag am Ende nahe der Lösung, wird aber als nicht konvergiert gewertet. Die Diagnose enthält Schätzwerte, tatsächliche Residuen, Schrankenaktivität, Solverstatus und verfügbare Auswertungen je Start.

## 2. Unabhängige Prüfung der Interpolation

Auf dem Faktorbereich 0,96–1,00 bestanden alle **75 Rasterknoten** und alle **24 unabhängig simulierten Zwischenpunkte** die Physikprüfungen. Pro Punkt wurden sieben Rasterknoten aus Phase 1 wiederverwendet. Die 54 übrigen Stützstellen wurden neu gerechnet. Für beide Interpolatoren liegen pro Aufbau alle 16 Zellen im gültigen Bereich.

| Punkt | Methode | Rausch-SD (%) | Max. Sensor-RMSE in SD | Max. inverser Fehler (pp) | Geeignet |
|---|---|---:|---:|---:|---|
| REF | bilinear | 0,1 | 0,315 | 0,033 | Ja |
| REF | triangular | 0,1 | 0,244 | 0,045 | Ja |
| BODEN | bilinear | 0,1 | 0,048 | 0,004 | Ja |
| BODEN | triangular | 0,1 | 0,037 | 0,006 | Ja |
| REISE_M07 | bilinear | 0,1 | 0,455 | 0,139 | Ja |
| REISE_M07 | triangular | 0,1 | 0,701 | 0,334 | Ja |

Die Tabelle zeigt Maxima über die acht Prüffälle bei vollständiger Sensorik. Nach dem vorab festgelegten gewichteten Vorwärtskriterium wird bei 0,1 % und 0,5 % an REF und BODEN das dreiecksbasierte Verfahren und an REISE_M07 das bilineare Verfahren gewählt. Bei 0,01 % bleibt im Einzelpunktvergleich nur BODEN qualifiziert. Der niedrigere der beiden maximalen Sensor-RMSE erreicht dort 0,370 Sensor-SD. Am Referenzpunkt überschreitet der dreiecksbasierte Interpolator bei derselben Rauschannahme 2,44 Sensor-SD, am Reisepunkt erreicht selbst das bilineare Modell 4,55 Sensor-SD.

Die nominalnahen Kontrollen bei 0,9995 prüfen einen kleineren Bereich als das 0,01-Faktorraster. Ihr maximaler Sensor-RMSE bei 0,1 % liegt über beide Interpolatoren bei 0,010 Sensor-SD am Referenzpunkt und bei 0,044 am Reisepunkt. Die größeren Vorwärtsfehler traten bei anderen Prüffällen auf. Kennfeldzellwechsel werden in den Lauf- und Fehlertabellen protokolliert. Die Prüfung umfasst konkrete Zwischenpunkte und beweist keine gleichmäßige Genauigkeit an sämtlichen Kennfeldknoten. Bei den inversen Grenzwerten werden Unterschiede bis 10⁻¹² als Rundung behandelt. Ein rechnerisch exakter Wert von 0,500 pp liegt damit auf der zugelassenen Grenze.

## 3. Gepaarte Genauigkeit mit Messrauschen

Die Auswertung umfasst **175.000 verrauschte Beobachtungsvektoren je Schätzmethode** in 175 Szenarien und 49 zusätzliche rauschfreie Szenarien. Ergebnisse für D außerhalb des geprüften Genauigkeitsbereichs sind in den CSV-Dateien als explorativ markiert. Die folgende Tabelle vergleicht A, B und D jeweils auf denselben Einzelpunktfällen, für die das Surrogat bei der jeweiligen Rauschhöhe geeignet war.

| Sensor-SD | Einbezogene Punkte | Methode | MAE Eff./Flow (pp) | RMSE Eff./Flow (pp) |
|---|---|---|---:|---:|
| 0,01 % | BODEN | A | 0,026 / 0,062 | 0,027 / 0,071 |
| 0,01 % | BODEN | B | 0,025 / 0,062 | 0,026 / 0,070 |
| 0,01 % | BODEN | D | 0,003 / 0,029 | 0,004 / 0,039 |
| 0,1 % | REF, BODEN, REISE_M07 | A | 0,129 / 0,455 | 0,143 / 0,539 |
| 0,1 % | REF, BODEN, REISE_M07 | B | 0,098 / 0,370 | 0,113 / 0,458 |
| 0,1 % | REF, BODEN, REISE_M07 | D | 0,047 / 0,246 | 0,063 / 0,337 |
| 0,5 % | REF, BODEN, REISE_M07 | A | 0,240 / 0,985 | 0,315 / 1,320 |
| 0,5 % | REF, BODEN, REISE_M07 | B | 0,213 / 0,949 | 0,286 / 1,288 |
| 0,5 % | REF, BODEN, REISE_M07 | D | 0,185 / 0,909 | 0,254 / 1,238 |

Die Zahlen sind Mittel der fallweisen MAE- und RMSE-Werte. Bei 0,1 % Rauschen verbessert D gegenüber B den mittleren absoluten Fehler in 16 von 21 Betriebspunkt-Wahrheitsfällen für Efficiency und in 15 von 21 für Flow. Die gepaarten mittleren Differenzen betragen −0,050 pp bzw. −0,124 pp. Der Flow-Vorteil geht vor allem auf größere Fehlerreduktionen in einem Teil der Fälle zurück. D hat bei 47,9 % der einzelnen Flow-Paare einen kleineren absoluten Fehler. Bei 0,5 % steigen am Bodenpunkt die mittleren Efficiency-Fehler leicht von 0,114 pp in B auf 0,120 pp in D. Bei 0,1 % und isolierter Efficiency-Absenkung am Boden steigt außerdem der Flow-Cross-Target-MAE mit D um 0,015 pp. Über alle Einzelvariationen bei 0,1 % sinkt der mittlere Cross-Target-MAE des unveränderten Flow-Faktors von 0,228 auf 0,178 pp, während der des unveränderten Efficiency-Faktors leicht von 0,029 auf 0,031 pp steigt.

Rauschfrei sinkt der mittlere MAE auf den 21 Einzelpunktfällen von 0,080 und 0,234 pp in B auf 0,006 und 0,015 pp in D. Dies misst den verbleibenden Approximationsfehler an den ausgewählten Fällen. Bei 0,5 % wirkt die Parameterannahme stärker. Der Flow-MAE von A beträgt ohne Grenzen 1,814 pp, mit symmetrischen Grenzen 1,551 pp und mit Abnahmegrenzen 0,985 pp. D senkt ihn bei identischen Abnahmegrenzen weiter auf 0,909 pp. Die Abnahmegrenze unterbindet falsche positive Vorzeichen bereits durch die Modellannahme. Grenztreffer und bei echter Abnahme geschätzte Nullwerte sind separat protokolliert.

### Direkter Pilot auf gepaarten Rauschziehungen

Die zwölf zusätzlichen direkten Fits verwenden dieselbe vorab festgelegte Ziehung pro Fall aus der Monte-Carlo-Auswertung. **12 von 12** konvergierten. Es wurden 136 tatsächliche pyCycle-Aufrufe protokolliert. 4 Aufrufe verfehlten eine Physikprüfung und wurden aus der Zielfunktionsauswertung ausgeschlossen. Sie sind in den Laufprotokollen mit dem jeweiligen erneuten Versuch dokumentiert. Die einzelnen Fits dauerten in Codex etwa 15–206 Sekunden nach der Einrichtung. Die Zeiten hängen vom Solverzustand und der Rechenauslastung ab.

In 10 gepaarten Fällen war D ausreichend validiert und lagen gültige Schätzungen für alle vier Methoden vor. Auf genau diesen Fällen ergeben sich die folgenden mittleren absoluten Fehler.

| Methode | Mittlerer Efficiency-Fehler (pp) | Mittlerer Flow-Fehler (pp) |
|---|---:|---:|
| A | 0,161 | 0,300 |
| B | 0,092 | 0,304 |
| C | 0,102 | 0,276 |
| D | 0,107 | 0,284 |

C hat gegenüber D in 5 dieser 10 Fälle für Efficiency und in 5 für Flow den kleineren absoluten Fehler. Die vollständige Einzelfallauswertung enthält auch die gekennzeichneten explorativen D-Vergleiche. Die direkte Schätzung liegt im qualifizierten Pilot beim mittleren Flow-Fehler unter B, beim mittleren Efficiency-Fehler darüber. Bei der asymmetrischen Kombination mit stärkerer Efficiency-Abnahme in REISE_M07 steigt der absolute Flow-Fehler in der einzelnen Ziehung bei 0,1 % von 0,305 pp in B auf 0,464 pp in C. Diese kleine Stichprobe stützt eine Prüfung der Größenordnung von Surrogat- und Optimierungsfehlern. Eine belastbare Rangfolge zwischen C und D über Rauschrealisierungen würde mehr direkte Fits bei festen Bedingungen erfordern.

## 4. Drei Betriebspunkte gegenüber drei Referenzwiederholungen

Jede Schätzung verwendet drei Beobachtungen. Die folgenden Werte gelten für 0,1 % unabhängiges Rauschen, mit oder ohne zusätzlichen persistenten Offset von 0,1 %. Das Surrogat erfüllt in beiden Messdesigns die Akzeptanzkriterien. Ohne Nc erreicht die dreiecksbasierte Lösung bei 0,1 % im ungünstigsten rauschfreien Fall genau die vorab gesetzte Grenze von 0,500 pp.

| Sensorik und Unsicherheit | Methode | 3 × REF Eff./Flow (pp) | Drei Punkte Eff./Flow (pp) |
|---|---|---:|---:|
| Vollständig, unabhängig | B | 0,149 / 0,452 | 0,036 / 0,526 |
| Vollständig, unabhängig | D | 0,032 / 0,138 | 0,024 / 0,137 |
| Vollständig, mit Offset | B | 0,157 / 0,507 | 0,170 / 0,708 |
| Vollständig, mit Offset | D | 0,058 / 0,259 | 0,037 / 0,224 |
| Ohne Nc, unabhängig | B | 0,190 / 1,263 | 0,071 / 0,829 |
| Ohne Nc, unabhängig | D | 0,163 / 0,808 | 0,048 / 0,313 |
| Ohne Nc, mit Offset | B | 0,181 / 1,201 | 0,187 / 0,817 |
| Ohne Nc, mit Offset | D | 0,206 / 1,008 | 0,048 / 0,317 |

Ohne Nc senkt die Kombination der drei unterschiedlichen Betriebspunkte den Flow-MAE von **0,808 auf 0,313 pp** bei unabhängigem Rauschen und von **1,008 auf 0,317 pp** mit zusätzlichem persistentem Offset. Bei vollständiger Sensorik und unabhängigem Rauschen bleibt der Flow-MAE in der Hauptauswertung ungefähr gleich. Die lineare einseitige Schätzung zeigt in dieser Lage sogar einen Anstieg. Der Mehrpunktvorteil für Flow ist somit bedingt durch Sensorverfügbarkeit und Fehlerstruktur.

Eine zusätzliche Kontrolle verwendet für beide Messdesigns dieselbe dreiecksbasierte Interpolation. Ohne Nc fällt der Flow-MAE bei unabhängigem Rauschen ebenso von 0,808 auf 0,313 pp und mit Offset von 1,008 auf 0,334 pp. Mit vollständiger Sensorik und unabhängigem Rauschen steigt er geringfügig von 0,138 auf 0,150 pp. Das bestätigt, dass der Vorteil ohne Nc von den unterschiedlichen Betriebspunkten stammt und auch bei identischem Interpolator sichtbar bleibt. Die gemeinsame Schätzung setzt ein einziges, über die Beobachtungen stabiles Faktorenpaar voraus. Für reale Messungen sind Abdeckung, zeitliche Stabilität und Art der Korrelation separat zu prüfen.

## 5. Bedeutung für die gemeinsame Masterarbeit

Der vorläufige Titel *Physics-Guided Multi-Operating-Point Estimation of HPC Degradation under Measurement Uncertainty* kann die thermodynamische und datenbasierte Untersuchung verbinden. Der experimentelle Mehrwert muss über gleich große, faire Auswahl- und Gewichtungsbaselines belegt werden. Eine erste Literaturprüfung zeigt, dass die Auswahl von Betriebspunkten für Mehrpunkt-Gas-Path-Analysis und die nichtlineare Schätzung aus mehreren benachbarten Betriebspunkten bereits untersucht wurden. Auch Mehrpunktdiagnostik unter Messrauschen und Modellunsicherheit findet sich in der Literatur. Der mögliche eigenständige Beitrag liegt im überprüfbaren Transfer in die DS05-Healthy-Reference-Pipeline und in der getrennten Bewertung von Efficiency und Flow unter zeitlich und triebwerksweise sauberer Validierung. [Pinelli, Spina und Venturini 2003](https://iris.unife.it/handle/11392/521450), [Liu, Xu und Zhu 2024](https://doi.org/10.1115/1.4065191), [Stenfelt, Hällqvist und Kyprianidis 2025](https://www.cambridge.org/core/journals/aeronautical-journal/article/handling-of-model-uncertainties-for-underdetermined-gas-path-analysis/49C59AD1AC1F4E0067C9BFE8D518A9A4)

Als Transferhypothesen bleiben die unterschiedliche Robustheit der beiden Zielgrößen, der Nutzen des Betriebsprofilkontrasts bei fehlendem oder gestörtem Nc und der Einfluss persistenter Sensorfehler. Ein DS05-Versuch würde pro Flug mit demselben Messbudget eine gleichmäßige oder zufällige Auswahl, eine rein abdeckungsbasierte Auswahl und eine informationsbasierte Auswahl vergleichen. Für die Auswahl verwendete Abbildungen und Healthy-Referenzen wären ausschließlich in den jeweiligen Trainingsfolds zu bestimmen. Die Auswertung sollte an den sechs Development-Triebwerken im LOEO-Design mit separatem Fehler für Efficiency und Flow, Cross-Target-Fehler, Flow-Extremfällen und Störungen von Nc stattfinden. In der bisherigen empirischen DS05-Analyse waren die Zielwerte innerhalb der 390 untersuchten Flüge konstant. Das begründet, den gemeinsamen Zustand zunächst pro Flug zu testen. Zeitlich stark korrelierte Messungen eines Flugs zählen dabei nicht als unabhängige Evidenz. Keine pyCycle-Faktorwerte werden als Ziel oder als Ersatz für DS05-Health-Skalen verwendet.

**Entscheidung für den nächsten Forschungsblock.** Die nichtlineare Schätzung reduziert den systematischen Linearisierungsfehler in den abgedeckten pyCycle-Fällen deutlich. Ein validiertes Surrogat lohnt sich insbesondere bei mittlerem angenommenem Messrauschen, kombinierten Degradationen und bei weniger informativer Sensorik. Unter starkem Rauschen oder vollständiger Sensorik kann der Zusatznutzen kleiner sein. Die naheliegende Fortsetzung ist deshalb ein begrenzter, gepaarter DS05-Versuch mit gleicher Messzahl und einer einfachen, foldlokalen Regel für die Betriebspunktwahl. Weitere direkte pyCycle-Fits sind als gezielte Kontrolle sinnvoll, wenn dieser Transfer eine konkrete physikalische Unsicherheit aufwirft.

Die Ergebnisse gelten für ein generisches stationäres Vorwärtsmodell unter bekannten Betriebsbedingungen. Sensorunsicherheiten und Offsets sind hypothetisch. Modellabweichungen, zeitlich variierende Faktoren und Generalisierung auf reale Komponenten wurden in diesem Versuch nicht geprüft. Phase 3 verwendet ausschließlich pyCycle-Ausgaben. Es wurden keine DS05-KI-Modelle trainiert und keine offiziellen DS05-Testdaten verwendet.

## Dateien und Reproduzierbarkeit

Alle Tabellen, Rohschätzungen, Diagnostikprotokolle, Grafiken und Ausführungshinweise liegen in `work/b2_nonlinear_inverse`. Das vorab festgelegte Design ist in `protocol.json` dokumentiert. Die Prüfschritte und Laufbefehle stehen in `AUSFUEHRUNG.md`. Der unabhängige Audit hat 2.688 Kennzahlenzeilen aus den Rohwerten, zehn direkte numerische Kontrollen des D-Zielfunktionsminimums und die tatsächlichen gewichteten Residuen der erfolgreichen pyCycle-Fits geprüft.
