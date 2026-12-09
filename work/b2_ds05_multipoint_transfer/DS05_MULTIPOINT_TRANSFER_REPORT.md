# Übertragbarkeit der pyCycle-Hypothesen auf N-CMAPSS DS05

**Masterarbeit B2 · Phase 4 · 5. Dezember 2026**

**Nc ist für die Flow-Schätzung in DS05 besonders wichtig. Die reine Betriebspunktdiversität kompensiert seinen Ausfall in dieser Studie kaum.** Die empirische Informationsauswahl S5 liefert mit vollständiger Sensorik und acht Punkten einen niedrigeren Flow-Fehler als Zufall, zeitliche Auswahl und reine Diversität. Gegenüber der einfachen Auswahl nach Healthy-Reference-Abdeckung ist der Zusatzgewinn klein. Die bekannten schwierigen Flow-Kontraste innerhalb der Engines 1–4 bleiben bestehen. Die Ergebnisse begründen einen gezielten methodischen Anschlussversuch, während die Evidenz für eine komplexe neue Lernarchitektur noch fehlt.

## 1. Datengrundlage und fairer Vergleich

Verwendet werden die sechs Development-Engines in den ursprünglichen sechs Leave-One-Engine-Out-Folds. Der historisch festgelegte Pool umfasst 65 Flüge mit je 64 Kandidaten pro Engine. Alle Vergleiche nutzen dieselben HDF5-Zeilen und Flüge. Die ursprüngliche Stichprobenregel verwendet die Engine- und Zyklusmetadaten zur Festlegung des gemeinsamen Pools. Es wurden für diese Phase keine Zeilen anhand der Health-Werte, Modellfehler oder Ergebnisse einer bestimmten Engine ausgewählt.

Das historische Modell R verwendet vier Betriebsgrößen und 14 Sensorresiduen. Für die Healthy Reference werden in den ersten zehn Zyklen erfasste Messwerte der erlaubten Engines verwendet, mit k = 15, distanzgewichteter Regression und trainierter Standardisierung der Betriebsgrößen. Für Trainingsresiduen wird die jeweils eigene Engine aus der Referenz ausgeschlossen. Für die ausgelassene Engine dienen alle fünf Trainings-Engines als Referenz. Jede Ablation trainiert einen neuen Random Forest mit den betreffenden Residuen und denselben vier Betriebsgrößen. Jeder Forest hat 100 Bäume, Tiefe höchstens 14, Blattgröße mindestens 8, `max_features=1.0`, Bootstrap und Seed 42. Die Zielstandardisierung erfolgt innerhalb des Trainingsfolds.

Die Vorhersage eines Flugs ist der gleichgewichtete Mittelwert der ausgewählten Messpunktvorhersagen. Die Robustheitsversuche ändern Nc vor der Residuenbildung auf der ausgelassenen Engine. Die saubere Trainingsreferenz und der trainierte Forest bleiben fest. Dies simuliert eine unerkannte Störung während der Anwendung. Die getrennte Ablation mit neu trainiertem Modell simuliert einen bei der Modellentwicklung bekannten Sensorausfall.

Alle 24.960 Zeilen, die sechs Folds und beide Zielspalten stimmen mit dem Archiv überein. Alle sechs R-Fits wurden neu trainiert. Die größte Abweichung einer Einzelvorhersage beträgt **2,78 × 10⁻¹⁷** in Modifikatoreinheiten. Die archivierten zeilenbasierten Makro-MAE betragen 0,0776 pp für Efficiency und 0,1828 pp für Flow. Auf Flugmitteln aller 64 Messpunkte liegen sie bei 0,0528 und 0,1567 pp.

Für die **390 ausgewählten vollständigen Flüge** wurden alle 3.676.706 zugehörigen Development-Zeilen kontrolliert. Beide HPC-Modifikatoren stimmen innerhalb jedes dieser Flüge exakt überein. Die harten Ziele und die Auswahlmethoden passen damit zur Aggregation pro Flug. Bewertet werden die ausgewählten Flüge und die sechs Development-Engines. Die Stichprobe garantiert keine Übertragbarkeit auf andere Flugkollektive.

## 2. Sensorinformation und beobachtete Zusammenhänge

Die vier Betriebsgrößen bleiben in allen Sensorvarianten erhalten. Die sieben gemeinsamen Analoga sind T24, T30, T48, P24, Ps30, Nc und Wf. Die Analoga werden als gemeinsame Beobachtungsgrößen behandelt. Flugzustände und Modellregelung unterscheiden sich zwischen pyCycle und DS05. Insbesondere entspricht die DS05-Größe TRA keinem gemessenen T4-Wert.

| Eingaben zusätzlich zu W | MAE Eff./Flow (pp) | RMSE Eff./Flow (pp) | Bias Eff./Flow (pp) |
| --- | ---: | ---: | ---: |
| Alle 14 Sensoren | 0,053 / 0,157 | 0,083 / 0,264 | −0,006 / 0,063 |
| Sieben pyCycle-Analoga | 0,087 / 0,183 | 0,125 / 0,293 | 0,010 / 0,061 |
| Alle außer Nc | 0,083 / 0,382 | 0,139 / 0,731 | −0,007 / 0,044 |
| Analoga außer Nc | 0,099 / 0,380 | 0,161 / 0,710 | −0,005 / 0,043 |
| Alle außer Ps30 | 0,053 / 0,157 | 0,083 / 0,264 | −0,006 / 0,062 |
| Alle außer Wf | 0,053 / 0,157 | 0,084 / 0,264 | −0,006 / 0,062 |

Die Tabelle zeigt Engine-Makrowerte der Flugprognosen mit 64 Punkten und sauberen Sensorwerten. Ohne Nc steigt der Flow-MAE von **0,157 auf 0,382 pp** und der Efficiency-MAE von **0,053 auf 0,083 pp**. Der Flow-Effekt bleibt in beiden Engine-Gruppen sichtbar. Bei Engines 1–4 steigt der Fehler von 0,092 auf 0,250 pp, bei Engines 5–6 von 0,287 auf 0,646 pp. Auch mit den sieben Analoga ist Nc wichtig. Die Ablationen von Ps30 oder Wf verändern den Fehler bei den übrigen 13 Sensoren nur gering. Die sieben Analoga allein verschlechtern den Vergleich zur vollständigen Sensorik besonders für Efficiency.

Auf Flugmitteln korrelieren die Nc-Residuen gepoolt mit Flow mit Pearson r = −0,729 und mit Efficiency mit r = −0,125. Die Flow-Korrelation reicht innerhalb einzelner Engines von rund −0,969 bis +0,204. Engines 5 und 6 weisen besonders starke negative Zusammenhänge auf. Die Ziele selbst korrelieren innerhalb der Engines mit r = 0,963–0,998. Die deskriptive Teilkorrelation, die W, additive Engine-Intercepts und jeweils das andere Ziel herausrechnet, beträgt gepoolt +0,592 für Efficiency und −0,898 für Flow. Diese Vorzeichen sind mit dem pyCycle-Muster vereinbar. Sie hängen von den beobachteten Degradationstrajektorien und der Modellierung der Störgrößen ab.

Auch innerhalb desselben Flugs bleiben Beziehungen zwischen Nc-Residuen und W bestehen, etwa r = +0,374 zu T2 bei Engine 2 und r = +0,290 zu TRA bei Engine 3. Die Healthy Reference beseitigt die Betriebspunktabhängigkeit daher nur teilweise. Ablations- und Korrelationsbefunde zeigen, wo das konkrete DS05-Modell Sensorinformationen nutzt. Sie trennen keine physikalischen Ursachen.

## 3. Auswahlregeln und empirische lokale Information

| Methode | Regel bei 4, 8 oder 16 eindeutigen Messpunkten |
|---|---|
| S0 Zufall | Fünf feste Seeds. Zufallspermutation je Flug, verschachtelte Budgets. |
| S1 Zeitlich | Mittelpunkte gleich breiter Abschnitte der archivierten Zeilenfolge. Die Abstände sind innerhalb des Kandidatenpools gleichmäßig. |
| S2 Ähnlich | Punkte in der Nähe eines zentralen beobachteten Betriebspunkts des jeweiligen Flugs. |
| S3 Diversität | Farthest-Point Sampling im standardisierten Raum aus Höhe, Mach, TRA und T2, mit demselben zentralen Startpunkt wie S2. |
| S4 Gesunde Abdeckung | Vorrang für Kandidaten innerhalb der Healthy-Reference-Grenzen, anschließend kleinste Distanz zum 15. Referenznachbarn. |
| S5 Empirische Information | Greedy-Maximierung des kleinsten Eigenwerts der Summe qualifizierter lokaler Informationsmatrizen. S5 fällt bei zu wenigen qualifizierten Punkten für den ganzen Flug auf S5e zurück. |
| S5e Referenz-Proxy | Betriebsdiversität mit geringerem Gewicht in Bereichen, in denen die frühen cross-gefitteten Trainingsresiduen stärker streuen. |
| S64 Alle Punkte | Gemeinsame Referenz für alle Methoden bei 64 Messpunkten. |

Für S5 wird an jedem Kandidatenpunkt ein lokales Antwortmodell aus 512 Trainingsnachbarn in den vier foldlokal standardisierten Betriebsgrößen gebildet. Die Gewichte begrenzen den Einfluss dichter Messserien desselben Flugs. Lokale lineare W-Effekte und additive Engine-Intercepts werden auf Trainingsdaten aus den Sensorresiduen und beiden standardisierten HPC-Zielen herausgerechnet. Die gemeinsame lokale Ridge-Regression verwendet eine fest vorgegebene Regularisierung von 0,01. Die Stärken 0,001 und 0,1 dienen als Diagnostikkontrollen. Die Engine-Auslasskontrolle entfernt jeweils eine der fünf Trainings-Engines aus dem lokalen Nachbarschaftsfenster und berechnet die dazugehörigen Trainingsresiduen mit drei statt vier frühen Referenz-Engines neu. Die äußeren Skalen und das Fenster bleiben für diesen Einflussvergleich fixiert.

Die Verwendung einer lokalen Matrix setzt ausreichend Flüge und Engines, Rang zwei und Mindeststreuung beider lokalen Zielrichtungen, Betriebspunktabdeckung sowie Stabilität der Antwortspalten gegenüber Engine-Auslassung und Regularisierung voraus. Das vorab festgelegte Protokoll dokumentiert alle Schwellen. Die Kovarianz der lokalen Regressionsreste wird positiv definit regularisiert. Sie enthält Einflüsse der Referenz- und Modellabweichung sowie der simulierten Sensorvariabilität. Die resultierenden Matrizen sind Kriterien zum Ordnen beobachteter Kandidaten. Aus der Summe entsteht kein kalibriertes Unsicherheitsintervall. Die Health-Modifikatoren der ausgelassenen Engine liegen dem Schätzer und den Auswahlregeln nicht vor. Die Auswahl erfolgt rückblickend aus dem beobachteten Kandidatenpool desselben Flugs und verwendet keine späteren Flüge.

Bei vollständiger Sensorik erfüllen **16.654 von 24.960 Kandidaten (66,7 %)** sämtliche vorab festgelegten Anforderungen. Ohne Nc sind es **10.724 (43,0 %)**. Die Abdeckung schwankt deutlich. Bei Engine 4 liegt der Anteil mit vollständiger Sensorik bei 99,3 %, bei Engine 6 bei 34,7 %. Für Engine 6 beträgt die mediane lokale Zielkonditionszahl 10,34 und die mediane maximale Änderung der Antwortspalten bei Engine-Auslassung rund 69 %. Die Abdeckung im W-Raum allein liegt dort bei 97,7 %. Beobachtungen nahe an bekannten Betriebszuständen enthalten somit nicht durchgängig unabhängige Zielinformation. Die Diagnostik führt Rang, schwächsten Ziel-Eigenwert, Engine- und Flugzahlen sowie die Empfindlichkeit gegenüber beiden Ridge-Kontrollen für alle Kandidaten auf.

Bei einem Budget von acht Messungen kann S5 mit vollständiger Sensorik in **390/390** Flügen ausschließlich qualifizierte Punkte wählen. Ohne Nc gilt dies in **384/390** Flügen. Alle sechs Fallbacks liegen in Engine 6. Bei 16 Punkten sind **373/390** bzw. **315/390** Flüge ausreichend abgedeckt. Nur ein Flug weist für mehr als die Hälfte seiner Kandidaten unzureichende historische Healthy-Reference-Abdeckung auf. Die vergleichsweise gute Flugabdeckung der Reference und die eingeschränktere Stabilität empirischer Informationsmatrizen messen verschiedene Aspekte. Die Schwellen sind im Voraus gewählte Arbeitskriterien. Ein Bestehen zeigt eine für diese lokale Regression brauchbare Stützung, keine strukturelle Identifizierbarkeit.

## 4. Messbudget, Engine-Profile und Robustheit

Rauschen und Offset haben hypothetische Standardabweichungen von 0,1 % oder 0,5 % des jeweiligen unveränderten rohen Nc-Messwerts. Beim Offset gilt derselbe relative Störfaktor für alle Kandidaten eines Flugs, beim unabhängigen Rauschen erhält jeder Messpunkt einen eigenen Faktor. Sechs feste Wiederholungsseeds werden für alle Methoden und beide Störstärken gepaart. Die Auswahl bleibt bei Nc-Störungen gleich, da sie nur beobachtete W-Werte und trainierte Referenz- und Informationsprofile nutzt. Wiederholungen und Messpunkte werden als abhängige Vergleiche behandelt.

MAE, RMSE und Bias werden zunächst pro ausgelassener Engine über Flugvorhersagen berechnet. Für die ausgewiesenen Gruppen werden die Engine-Werte gleichgewichtet gemittelt, mit vorab definierten Gruppen 1–4, 5–6 und allen sechs Engines. Der Bias ist Vorhersage minus wahrer Modifikator. Tabellen in diesem Bericht verwenden Prozentpunkte der jeweiligen DS05-Skala. Es erfolgt keine Umrechnung in pyCycle-Faktoren.

| Methode | Budget | Vollständig · MAE Eff./Flow (pp) | Ohne Nc · MAE Eff./Flow (pp) |
| --- | ---: | ---: | ---: |
| S0 | 8 | 0,056 / 0,161 | 0,086 / 0,386 |
| S1 | 8 | 0,057 / 0,156 | 0,084 / 0,379 |
| S2 | 8 | 0,062 / 0,157 | 0,089 / 0,365 |
| S3 | 8 | 0,058 / 0,169 | 0,082 / 0,382 |
| S4 | 8 | 0,047 / 0,135 | 0,077 / 0,373 |
| S5 | 8 | 0,048 / 0,132 | 0,075 / 0,370 |
| S5e | 8 | 0,050 / 0,160 | 0,077 / 0,379 |
| S64 | 64 | 0,053 / 0,157 | 0,083 / 0,382 |

Bei vollständiger Sensorik gewinnt die reine Betriebsdiversität S3 gegenüber S0 bei keinem der drei Budgets für Flow. Gegenüber S1 steigt der Flow-MAE bei acht Punkten von 0,156 auf 0,169 pp. Bei 16 Punkten verbessert S3 den Efficiency-MAE leicht gegenüber S0. Das Bild ist damit ziel- und budgetabhängig.

S5 senkt mit vollständiger Sensorik den Flow-MAE gegenüber S3 bei acht Punkten um **0,036 pp**, mit Zugewinnen in allen sechs Engines. Der durchschnittliche Gewinn gegenüber S4 beträgt **0,003 pp** bei acht Punkten. Bei 4 und 16 Punkten beträgt er 0,008 bzw. 0,003 pp. Für Efficiency ist S4 bei allen drei Budgets geringfügig besser als S5. Gegenüber dem S5e-Proxy senkt S5 bei acht Punkten den Flow-MAE von 0,160 auf 0,132 pp. Der zusätzliche Nutzen des empirischen Informationsmaßes gegenüber einfachen Referenzregeln ist damit begrenzt und hängt von der Zielgröße ab.

Bei 64 Punkten ist der sauber gemessene Flow-MAE bei Engines 5–6 mit 0,287 pp deutlich höher als bei Engines 1–4 mit 0,092 pp. Der Bias wechselt von −0,037 auf +0,261 pp. Bei den zehn stark degradierten Flügen mit wahrem Flow ≤ −0,04, sechs in Engine 5 und vier in Engine 6, sinkt der Flow-MAE mit S5 bei acht Punkten gegenüber S0 von 1,182 auf **0,686 pp** und gegenüber S4 von 0,915 auf 0,686 pp. Der Efficiency-MAE dieser Flüge steigt gegenüber S0 von 0,408 auf **0,514 pp**. Ohne Nc bleibt der starke Flow-MAE von S5 bei 3,801 pp. Die Verbesserung des Flow-Mittels mit vollständiger Sensorik gilt für diese kleine, vorab definierte Teilgruppe und liefert keine unabhängige Bestätigung aus zehn Triebwerken.

### Flow-MAE mit Nc-Störungen bei acht Messpunkten

| Störung | S0 | S1 | S3 | S4 | S5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Unverändert | 0,161 | 0,156 | 0,169 | 0,135 | 0,132 |
| Nc-Rauschen 0,1 % | 0,176 | 0,170 | 0,182 | 0,149 | 0,144 |
| Nc-Rauschen 0,5 % | 0,327 | 0,323 | 0,330 | 0,318 | 0,316 |
| Nc-Flugoffset 0,1 % | 0,195 | 0,188 | 0,196 | 0,181 | 0,173 |
| Nc-Flugoffset 0,5 % | 0,408 | 0,400 | 0,399 | 0,418 | 0,417 |

Die Werte sind Engine-Makrowerte in Prozentpunkten. Bei 0,1 % unabhängigem Nc-Rauschen und beim 0,1-%-Flugoffset bleibt der Flow-Vorteil von S5 gegenüber S3 erhalten. Bei 0,5 % unabhängigem Rauschen ist die ähnliche Auswahl S2 mit 0,309 pp besser als S5 mit 0,316 pp. Beim 0,5-%-Flugoffset steigt S5 auf 0,417 pp und liegt über S3 mit 0,399 pp. Eine Auswahl anderer Punkte kann einen gemeinsamen relativen Sensoroffset nicht zuverlässig ausmitteln. Ohne Nc sinkt der saubere Flow-MAE bei acht Punkten mit S5 gegenüber S3 lediglich von 0,382 auf 0,370 pp. Die Auswahl gleicht den großen Verlust gegenüber dem Modell mit Nc damit nur zu einem kleinen Teil aus. Der in pyCycle beobachtete besonders starke Mehrpunktgewinn ohne Nc zeigt sich für diese DS05-Implementierung nicht.

## 5. Historische Matched Contrasts

Die bisherigen Paar-IDs und ihre W-Abgleichskennzeichnung bleiben fest. Zuerst werden die ursprünglichen paarweisen Messzeilenvergleiche je Richtung reproduziert. Anschließend wird die Reihenfolge der Flugmittel auf genau denselben archivierten Flugpaaren geprüft. Dieser zweite Vergleich verwendet die für jeden Flug gewählten Punkte und testet die Robustheit der Flugzustandsschätzung. Die ausgewählten Zeilen werden dabei nicht neu zwischen den zwei Flügen gepaart. Der Cross-Target-MAE ist der Fehler der Differenz des jeweils möglichst konstant gehaltenen anderen Modifikators.

Die exakte historische Wiederholung liefert für das unveränderte vollständige Modell erneut **659/689 richtige Flow-Richtungen** insgesamt und **0/26** innerhalb der Engines 1–4. Die 26 Paare umfassen 30 verschiedene Flüge. In der separaten Auswertung mit neuen Flugmitteln und Budget 8 ordnet S5 **661/689** Flow-Kontraste richtig, S3 **643/689**. Gleichzeitig steigt der Cross-Target-MAE des Efficiency-Ankers von 0,174 pp in S3 auf 0,196 pp in S5. Bei den schwierigen 26 Paaren erreicht S5 nur **1/26**, S3 erreicht 3/26 und S2 9/26. S5 löst die Schwäche dieses Teilbereichs somit nicht.

Ohne Nc erzielt der historische exakte Test in dieser Teilgruppe 14/26 richtige Flow-Richtungen, auf allen 689 Paaren aber nur 415/689. Das Entfernen von Nc kann eine Untergruppe besser ordnen und gleichzeitig die Gesamttauglichkeit verschlechtern. Bei den 355 historischen W-gestützten Efficiency-Kontrasten ordnen die vollständigen Verfahren S0, S1, S3 und S5 bei Budget 8 alle Kontraste richtig. Trotzdem bleibt der Fehler des Flow-Ankers bestehen. Die Paarergebnisse sind deskriptiv. Viele Paare verwenden dieselben Flüge.

## 6. Wissenschaftliche Entscheidung

1. **Die Rolle von Nc und die schwierigere Flow-Schätzung sind in DS05 empirisch nachvollziehbar.** Die stärkste Evidenz liefert die Neutrainierung ohne Nc. Die beobachteten Korrelationen bleiben von den Engine-Profilen abhängig.
2. **Reine Betriebsdiversität liefert keinen stabilen Vorteil.** Für Flow ist S3 mit vollständiger Sensorik an allen budgetspezifischen Zufallsvergleichen schwächer. Die Wahl der Vergleichsregeln und der Flugbereich sind entscheidend.
3. **Lokale Information liefert einen begrenzten Zusatznutzen.** S5 verbessert die Schätzung gegenüber S3 und dem Referenz-Proxy S5e. Gegenüber der einfacheren Auswahl S4 ist der Abstand klein und Efficiency profitiert nicht durchgehend. Die Informationsabdeckung muss insbesondere für Engine 6 mitberichtet werden.
4. **Bei fehlendem oder gestörtem Nc wird der Vorteil nicht systematisch größer.** Ohne Nc bleibt ein großer Flow-Fehler. Ein großer persistenter Offset kann den Vorteil gegenüber einfachen Regeln umkehren.
5. **Cross-Target-Probleme bleiben.** Die Auswahl verbessert teils Flow-Richtung und mittleren Fehler, die 26 problematischen Kontraste und der Fehler des jeweils anderen Faktors lösen sich nicht auf.
6. **Eine eigenständige Multi-Point-Learning-Studie ist als nächster begrenzter Test sinnvoll.** Die belastbare Hürde ist ein stabiles Mehr gegenüber S4, S0 und S1 bei gleicher Messzahl, mit denselben Engine-Folds, separater Flow- und Efficiency-Auswertung sowie weiterer Prüfung der schwierigen Kontraste. Die Befunde rechtfertigen aktuell keine komplexe Architektur allein aufgrund des mittleren Gewinns von S5.
7. **Offen bleiben vor allem externe Generalisierung, begrenzte unabhängige Health-Variation, Drift der Referenz, zeitliche Abhängigkeit und die Auswahlspanne in bisher seltenen Betriebszuständen.** Der direkte Vergleich mit pyCycle betrifft qualitative Mechanismen auf verschiedenen Modellskalen und mit unterschiedlichen Betriebsgrößen. Eine spätere Weiterentwicklung sollte die Entscheidungsregel für fehlende Information und persistente Offsets mitprüfen.

Die Ergebnisse gelten für die sechs Development-Engines und ihre Korrelation von Zeit, Betriebsprofil und Degradation. Die hypothetischen Nc-Störungen sind keine Angaben zu realen Sensoren. Die aus pyCycle abgeleiteten Richtungen sind Vergleichshypothesen. Die pyCycle-Jacobians wurden weder numerisch übertragen noch für die Auswahl verwendet. Die offiziellen DS05-Testdaten wurden nicht verwendet.

## Dateien und Reproduzierbarkeit

Alle Berichte, Tabellen, Diagnostiken und Skripte wurden in `work/b2_ds05_multipoint_transfer` erzeugt. Die Ausführung ist in `AUSFUEHRUNG.md` dokumentiert. Das Projektkontextdokument enthält eine Zusammenfassung zu Phase 4.
