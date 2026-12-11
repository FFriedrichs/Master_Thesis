# Diagnostische Information virtueller Sensoren

Mit acht S4-Punkten und freiem Nc-Offset senken sechs exakte virtuelle Signale den Flow-MAE von 0,497 auf 0,471 Prozentpunkte. Ohne Nc sinkt er von 0,505 auf 0,479 pp. Beide Effekte sind begrenzt. Der bereits etablierte, messbare Forest ohne Nc erreicht unter denselben historischen Offsetversuchen 0,373 pp. Bei sauberer Nc-Messung mit festem Offset verschlechtert die virtuelle Erweiterung den Flow-MAE. [Numerische Ergebnisse](inverse_summary.csv) · [Archivierte Forests](archived_forest_summary.csv)

## Vergleichsdesign

Alle Varianten verwenden dieselben 390 Development-Flüge (65 je Engine), sechs äußere Engine-Folds, dieselben acht historischen S4-Punkte und denselben 64-Punkte-Pool. A umfasst die 14 regulären Sensoren. B ergänzt P30, C W25, D beide und E zusätzlich T40, P45, W31, W32. Der Oracle-Zusatz enthält exakte virtuelle DS05-Signale ohne zusätzliches künstliches Rauschen. Die Modelle erhalten dieselben W-Größen. Die Health-Modifikatoren dienen als Trainingslabels und in der äußeren Auswertung als Referenz. Die Sensorgruppen werden zusätzlich ohne Nc ausgewertet. Das historische S4 bleibt auch ohne Nc fixiert, damit der Vergleich dieselben Zeilen nutzt. Daraus folgt keine Freigabe des ursprünglichen Selektors für eine neue Inferenz ohne Nc. [Versuchsprotokoll](protocol.json) · [Fixierte Zeilen](LOCKED_FLIGHT_DESIGN.csv.gz)

Die HDF5-Engine-IDs werden ausschließlich zur Partitionierung genutzt. KNN mit $k=15$ verwendet die ersten zehn Zyklen als näherungsweise gesunde Referenz. Held-out-Residuals greifen auf fünf frühe Trainingsengines zu. Trainingsresiduen sind engineübergreifend mit je vier Referenzengines berechnet. Für die Fehlerkovarianz wird zusätzlich in 30 inneren Splits auf vier Engines trainiert. Die Auswertung nutzt 15 % Diagonalschrumpfung und exakt dieselben Ridge-Terme wie Phase 5.1. Ridge und KNN rechnen jeden Ausgabekanal separabel, daher bleiben die Sensormodelle der Teilmengen im gemeinsamen Fit unverändert. Kein Triebwerk des offiziellen Tests ging in Auswahl, Fit oder Bewertung ein. [Fold-Audit](fold_audit.csv) · [Replay](baseline_replay.json)

Die Szenarien verwenden 0, 0,1 und 0,5 % relative SD des flugpersistenten Nc-Offsets, mit denselben sechs historischen Zufallsziehungen für die nichtnull Szenarien. Der Gain multipliziert die physische Drehzahl und bleibt analytisch außerhalb des Vorwärtsfits. Die Inversion setzt ihn entweder auf null oder profiliert ihn in ±5 %. Die Health-Box kommt aus Trainingsminima und -maxima. Die wahre Störung wird nur zur Simulation der Messung und zur nachträglichen Bewertung verwendet. Ohne Nc entfällt der Gain-Parameter vollständig. [Offsetrechnung](oracle_pilot.py)

## Ergebnisse für acht S4-Punkte

Die Angaben sind MAE in Prozentpunkten der dimensionslosen DS05-Modifikatoren. Der Makro-MAE entspricht auf dem ausgeglichenen 65-Flüge-Design dem Flug-MAE. Die vollständigen Tabellen enthalten zusätzlich RMSE, Bias, Raten von Health- und Offsetgrenzen sowie Ergebnisse für 64 Punkte, jede Engine und die starke Flow-Degradation. [Flug- und Makrotabellen](inverse_summary.csv) · [Engine-Tabelle](inverse_by_engine.csv)

| Zusatz | Eff · sauber, Gain = 0 | Flow · sauber, Gain = 0 | Eff · freier Gain bei 0,5 % SD | Flow · freier Gain bei 0,5 % SD | Flow · ohne Nc |
| --- | ---: | ---: | ---: | ---: | ---: |
| A · reguläre Sensoren | 0,0284 | 0,0625 | 0,0979 | 0,4965 | 0,5054 |
| B · P30 | 0,0278 | 0,0636 | 0,0965 | 0,4940 | 0,5036 |
| C · W25 | 0,0276 | 0,0633 | 0,0957 | 0,4897 | 0,4983 |
| D · P30 und W25 | 0,0272 | 0,0642 | 0,0948 | 0,4880 | 0,4968 |
| E · sechs virtuelle Größen | 0,0261 | 0,0661 | 0,0906 | 0,4711 | 0,4790 |

Bei 64 Punkten und freiem Gain (0,5 % SD) fällt Flow-MAE von 0,469 auf 0,423 pp (−9,8 %), Efficiency-MAE von 0,0873 auf 0,0788 pp (−9,7 %). Die theoretische lokale Flow-SD bei acht Punkten fällt von 1,713 auf 1,511 pp. Der Flow-RMSE für denselben freien Versuch sinkt von 0,894 auf 0,865 pp, während der positive Bias bei etwa +0,065 pp bleibt. Bei 0,1 % Offset-SD und Null-Offset-Schätzer beträgt der Flow-MAE 0,278 pp für A und 0,275 pp für E. Der Offset selbst wird bei 0,5 % SD mit 0,108 pp Gain-MAE (A) bzw. 0,102 pp (E) geschätzt. Die Health-Box ist in A und E bei frei geschätztem Gain in rund 62 % bzw. 60 % der achtpunktigen Flugfits aktiv. [Inverse Kennzahlen](inverse_summary.csv) · [Offset getrennt bewertet](offset_summary.csv)

![Empirischer Fehler und schwächste Messinformation](figures/oracle_flow_information.png)

## Trennbarkeit und Fehlermuster

Die mittlere Flow-Verbesserung von E mit freiem Gain und 0,5 % SD ist bei acht Punkten in allen sechs Engines sichtbar. Sie beträgt etwa 2,0–9,5 %. Bei den zehn stark flow-degradierten Flügen ($\theta_{\rm flow}\leq-0{,}04$) hängt das Ergebnis von der Engine ab. Auf Engine 5 (sechs Flüge) sinkt der MAE von 2,419 auf 2,259 pp. Auf Engine 6 (vier Flüge) steigt er von 4,468 auf 4,538 pp. Ohne Nc zeigt sich derselbe Gegensatz. Die Stichprobe enthält nur wenige Extremfälle. [Kennzahlen pro Engine und Regime](inverse_by_engine.csv)

Auf 689 historisch W-unterstützten Flow-Flugpaaren steigt mit freiem Nc-Offset (saubere Messung) die Anzahl richtig geschätzter Richtungen von 508 auf 526, und der Fehler der Differenz sinkt von 1,355 auf 1,305 pp. Ohne Nc steigt die Richtungszahl von 476 auf 523, der Kontrastfehler sinkt von 1,383 auf 1,333 pp. Bei den 26 schwierigen Paaren aus Engine 1–4 steigt die Richtungszahl nur von 8 auf 9. Der jeweils andere Health-Wert ist beim Kontrast ungefähr gematcht. Sein Differenzfehler wird zusätzlich berichtet. Bei sauberer Drehzahl und festem Null-Offset sind für A und E alle 689 Flow-Richtungen richtig, während der Flow-Kontrastfehler von 0,143 auf 0,151 pp steigt. Es handelt sich hier um **Differenzen geschätzter Flüge**, deren Paare historisch W-unterstützt sind. Die in Phase 5.1 separat invertierten, innerhalb des Paars gematchten Punktmengen waren eine andere Analyse. Die Flugpaare können sich Flugmitglieder teilen. [Kontraste](matched_flight_contrasts.csv)

## Prüfung und Grenzen

A reproduziert jeweils 10.140 archivierte Flug-/Seed-Kombinationen für J2, J2 ohne Nc und freie Inversion. Maximale Abweichungen liegen bei $7{,}74\cdot10^{-16}$, $1{,}98\cdot10^{-15}$ und $1{,}32\cdot10^{-8}$ in nativen Modifikatoreinheiten. 3.900 Kombinationen aus Flug, Budget und Variante ohne Nc liefern über sämtliche Gain-Szenarien exakt dieselbe Ausgabe. Alle 152.100 Health-Vorhersagen sind endlich. 1.080 Engine-Kennzahlzeilen stimmen mit unabhängiger Neuberechnung überein. Für 60 Profile stimmten die Zielfunktionswerte mit einem unabhängigen beschränkten Mehrstart-Solver bis auf einen relativen Abstand von höchstens $1{,}65\cdot10^{-12}$ überein. Die lokalen Schur-Komplemente wurden unabhängig abgeglichen. Der Prüfumfang liefert kein allgemeines Optimierungszertifikat. [Replay](baseline_replay.json) · [Validierung](verification.json)

Die virtuelle Information stammt aus demselben Simulator wie die Labels. Das zeigt, was diese Zustände im Modellvergleich beitragen könnten. Für einen realen Sensor gelten ein eigenes Rauschmodell, mögliche Kalibrierdrifts und eine andere Betriebspunktabdeckung. Die Ergebnisse enthalten sechs Engines aus einer simulierten Development-Population. Ein genau vorhergesagter virtueller Sensor erzeugt aus denselben realen Eingangsmessungen keine neue unabhängige Information. [Folgerung für 5.2b](AI_ARCHITECTURE_DECISION.md)
