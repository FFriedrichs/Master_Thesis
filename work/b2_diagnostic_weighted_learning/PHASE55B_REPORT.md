# Phase 5.5b · Kalibrierungsbewusstes Lernen mit Diagnose-Loss

**Entscheidung: No-go für den diagnostisch gewichteten Ansatz in dieser Versuchsform.** Der Zusatzterm erhöht den Flow-MAE gegenüber dem Sensor-Loss um **7,8 % bei acht** und **3,0 % bei 64 Messpunkten**. Der Efficiency-MAE verbessert sich gegenüber dem Sensor-Loss leicht, liegt aber um **10,2 % bzw. 14,3 %** über der kalibrierten klassischen Inversion. Die vorab festgelegten KI-Kriterien werden bei beiden Budgets verfehlt. [Rechnerische Entscheidung](results/decision.json)

## Kontrollierter Versuchsaufbau

| Entscheidung | Umsetzung |
| --- | --- |
| Daten und Split | 390 historische DS05-Development-Flüge, sechs äußere LOEO-Folds, festgelegte acht S4-Punkte und alle 64 Archivpunkte. |
| Architektur und Optimierung | Historisches Phase-5.2-Netz mit zwei 16er-Tanh-Schichten, 14 Baseline-Ausgängen und zwei Health-Spalten je Sensor. Adam mit 60 Epochen, 16 Flügen je Batch, Lernrate 0,003, Seed 52 und historischer L2-Strafe 0,0001. Pro Netz 1.260 Updates. |
| Unterschied zwischen den Netzen | Ausschließlich $\lambda=0$ bzw. $0{,}1$ im gleichen aufgehellten Sensor-Loss. Die beiden Budgetterme sind je Flug zu gleichen Teilen gewichtet. Initialisierung, Batchfolge, Datenskalen und Optimierer sind identisch. |
| Gewichtung | Konstante historische A-Kovarianz. Der Diagnoseoperator wird für jede innere Trainings-Engine ohne diese Engine und ohne den äußeren Holdout geschätzt. Die OOF-Kovarianz dieses inneren Operators entsteht durch weitere Engine-Auslassung innerhalb der verbleibenden vier Engines. Health-Skalen und Anker stammen aus dem gleichen inneren Fit. |
| Zusatzmessung und Inversion | Historische 0,5-%-Gain-Ziehungen sowie saubere Nc-Signale. Beide mit 0,01 % SD der gleichen unabhängigen Gain-Beobachtung. Die ±0,05-Gain-Prozentpunkte werden als Kalibrierbias auf dieselbe Zufallsrealisierung addiert. Beide Netze und J2 verwenden die gleiche exakte bilineare, beschränkte Gain-/Health-Inversion. Die Forest-Prognosen stammen aus Phase 5.5a und werden auf numerisch identische Kalibrierwerte geprüft. |

Die Netze schätzen die **Vorwärtsantwort** für gegebene Flugbedingungen und einen variablen Health-Vektor. Die unbekannten Health-Werte des äußeren Triebwerks gehen ausschließlich in die Auswertung ein. Healthy Reference, Skalierung, Kovarianz und Lernoperatoren stammen aus dem zulässigen Training. Die Inversion für die äußere Engine verwendet den historischen foldlokalen Healthy-Referenzfit und die gemeinsame A-Kovarianz. Die Gain-Szenarien verwenden dieselben Flugdaten und Störziehungen wie Phase 5.5a. Die offiziellen DS05-Testdaten wurden nicht geöffnet. [Eingefrorenes Protokoll](protocol.json) · [Trainings- und Ausschlussaudit](results/operator_audit.csv)

## Loss, Dämpfung und numerische Prüfung

Die zusätzliche Gewichtung hat die quadratische Matrix $I/m+\lambda K^TK/2$. Sie bevorzugt Sensorabweichungen, die in der lokalen kalibrierten Inversion einen größeren Health-Fehler auslösen würden. Die Dämpfung begrenzt den Operator auch bei fast unidentifizierbaren Richtungen. Der größte gemessene Operatorbetrag in den inneren Splits beträgt 0,729. Der größte Eigenwert der Verlustmatrix beträgt 0,0355 bei acht und 0,00439 bei 64 Punkten. Die jeweiligen Eigenwertböden sind $1/112$ und $1/896$. [Herleitung und Provenienz](DIAGNOSTIC_LOSS_DERIVATION.md)

Vor dem Training beträgt der diagnostische Zusatz im Median **17,8 %** des Sensor-Losses bei den identisch initialisierten Netzen (5,0–90,1 % über 30 innere Prüfblöcke). Die Norm seines Parametergradienten beträgt im Median **26,7 %** der Sensor-/L2-Gradientennorm (7,3–142,8 %). Die Gewichte wurden aus diesen Prüfungen nicht angepasst. Nach 60 Epochen fällt der mittlere unskalierte Diagnoseterm im Training von 0,009171 auf 0,009013, während der Sensor-Loss von 0,062253 auf 0,062643 steigt. Die Optimierung verschiebt damit die Trainingslösung in der erwarteten Richtung. Das Verhalten auf gehaltenen Engines muss separat beurteilt werden. [Preflight](results/preflight.csv) · [Trainingskurven](results/training_trace.csv)

Der maximale Abgleichfehler des Operators gegen eine unabhängige SVD beträgt $1{,}95\cdot10^{-16}$. Der größte normalisierte Fehler der gerichteten Gradientenprüfung liegt bei $5{,}66\cdot10^{-10}$. Die 65.520 Prognosen und alle 72 unabhängigen Mehrstartprüfungen der Profile sind endlich. Der größte relative Abstand zum unabhängigen Profil-Objective beträgt $9{,}29\cdot10^{-11}$. Beide neuronalen Health-Designs behalten den lokalen Rang zwei in sämtlichen Flügen und Budgets. Die unabhängige Kalibrierbeobachtung stimmt in allen 16.380 Archivfällen mit beiden Vergleichsschätzern überein. Der neu gelöste J2-Schätzer reproduziert das Archiv mit maximal $1{,}18\cdot10^{-8}$ Differenz in nativen Modifikatoreinheiten. Ein Wiederholungslauf ohne das optionale OOF-Archiv reproduzierte die Checkpoints von Fold 1 bytegenau. Alle 768 triebwerksbezogenen MAE-, RMSE- und Bias-Tabellenzeilen wurden aus den ausgegebenen Prognosen nachgerechnet. [Numerischer Audit](results/verification.json)

## Primärer Health-Vergleich

Die Angaben sind DS05-Modifikator-Prozentpunkte. Makro-MAE, -RMSE und Bias mitteln die jeweilige Kennzahl pro Engine. Das primäre Szenario hat 0,5 % Gain-SD und 0,01 % Kalibrier-SD ohne hinzugefügten systematischen Bias.

| Budget | Methode | Eff. MAE / RMSE / Bias [pp] | Flow MAE / RMSE / Bias [pp] |
| --- | --- | ---: | ---: |
| 8 | J2 kalibriert | 0,0293 / 0,0398 / −0,0122 | 0,0735 / 0,1215 / +0,0229 |
| 8 | Forest kalibriert | 0,0470 / 0,0800 / −0,0119 | 0,1355 / 0,2413 / +0,0569 |
| 8 | Sensor-Loss | 0,0330 / 0,0443 / −0,0122 | **0,0689** / 0,1170 / −0,0118 |
| 8 | Diagnose-Loss | 0,0323 / 0,0433 / −0,0108 | 0,0742 / 0,1238 / −0,0169 |
| 64 | J2 kalibriert | 0,0298 / 0,0417 / −0,0098 | 0,0761 / 0,1222 / +0,0214 |
| 64 | Forest kalibriert | 0,0528 / 0,0832 / −0,0061 | 0,1571 / 0,2644 / +0,0623 |
| 64 | Sensor-Loss | 0,0348 / 0,0476 / −0,0033 | **0,0742** / 0,1178 / +0,0061 |
| 64 | Diagnose-Loss | 0,0341 / 0,0465 / −0,0023 | 0,0764 / 0,1193 / −0,0032 |

![Makro-MAE für Efficiency, Flow und starke Flow-Fälle](figures/diagnose_mae.png)

Der diagnostisch gewichtete Fit gewinnt gegenüber J2 bei **3/6 Engines** mit acht und **4/6** mit 64 Punkten. Gegenüber dem Sensor-Loss gewinnt er bei 1/6 bzw. 2/6 Engines. Bei starker Flow-Degradation (zehn Flüge, $\theta_{\rm flow}\le-0{,}04$) erzielt die Gewichtung **0,511 bzw. 0,368 pp**. Der Sensor-Loss erreicht **0,470 bzw. 0,320 pp** und J2 **0,449 bzw. 0,398 pp**. Der 64-Punkte-Fit mit Diagnose-Loss verbessert die starken Flow-Fälle gegenüber J2, liegt aber auch dort hinter dem identisch aufgebauten Netz mit Sensor-Loss. Der größte beobachtete Nachteil des Diagnose-Losses bei acht Punkten entsteht in Engine 6, deren starker Flow-MAE von 0,470 auf 0,552 pp steigt. [Vollständige Fehler je Engine](results/health_metrics.csv) · [Gepaarte Änderungen](results/paired_engine_changes.csv)

![Gepaarte Änderung des Flow-MAE pro Engine](figures/flussfehler_je_engine.png)

## Trennbarkeit, Grenzen und Kalibrierbias

Alle drei inversen Methoden treffen im primären Regime mit beiden Budgets alle **26 schwierigen historischen Flow-Kontraste** bei jeder Störziehung. Der mittlere Fehler der Flow-Differenz ist bei J2 mit **0,136/0,155 pp** am kleinsten. Die Gewichtung senkt den Kontrast-MAE gegenüber dem Sensor-Loss von **0,185/0,213** auf **0,182/0,204 pp**. Der Forest erreicht bei den schwierigen Paaren im Mittel 1,0 bzw. 1,7 richtige Richtungen. Die Paarstruktur dient der retrospektiven Diagnose und enthält wiederkehrende Flüge. [Historische Flow-Kontraste](results/historical_contrasts.csv)

Im primären Regime ist mindestens eine Health-Grenze beim Diagnose-Loss in **7,1 %/10,8 %** der Fälle aktiv. Die Werte sind **6,4 %/11,4 %** für den Sensor-Loss und **13,3 %/15,9 %** für J2. Die Gain-Grenze ist hier inaktiv. Die Gain-MAE bleiben für alle Methoden ungefähr im Bereich **0,008–0,009 pp**. Weniger Health-Grenzen gehen in diesem Pilot nicht verlässlich mit besseren Schätzungen einher. [Gain-Schätzung und Bounds](results/gain_metrics.csv)

Bei sauberem Nc bleibt die Kalibrierbeobachtung mit 0,01 % SD aktiv. Der Flow-MAE mit Diagnose-Loss beträgt dort **0,0730/0,0758 pp**, gegenüber **0,0682/0,0738 pp** mit Sensor-Loss. Unter einem systematischen Bias von −0,05 Gain-Prozentpunkten verschlechtert die Gewichtung den Flow-MAE gegenüber dem Sensor-Loss von **0,250/0,230** auf **0,256/0,240 pp** im 0,5-%-Störregime. Bei +0,05 pp liegt das gewichtete Netz leicht vor dem Sensor-Loss (**0,150/0,154** gegenüber **0,152/0,158 pp**). Der Richtungswechsel legt einen Vorzeichen- und Bounds-abhängigen Effekt in dieser Population nahe. Er ist keine robuste Verbesserung über beide Bias-Richtungen. Die CSV enthält auch den Bias-Test bei sauberem Nc. [Stressresultate](results/health_metrics.csv)

![Einfluss eines systematischen Nc-Kalibrierbias](figures/kalibrierbias_flow.png)

## Vorwärtsfehler und wissenschaftliche Interpretation

Bei acht Punkten fällt der mittlere aufgehellte Sensor-RMSE durch die Gewichtung geringfügig von **0,20470 auf 0,20460**. Der durch denselben, äußeren trainingsseitig geschätzten Ridge-Operator projizierte mittlere absolute Flow-Sensorfehler steigt zugleich von **0,05486 auf 0,06251** in standardisierten Health-Einheiten. Bei 64 Punkten steigt diese diagnostische Größe von **0,07012 auf 0,07450**. Die medianen Kosinuswerte der gelernten Flow-Spalte gegenüber Ridge liegen für beide Netze nahe 0,995–0,997. Rangverlust erklärt den negativen Befund in diesem Versuch nicht. Ein kleiner gewichteter Trainingsfehler lässt Raum für größere Fehler in der diagnostisch relevanten Richtung auf neuen Engines. Die lokalen Projektionen liefern eine Diagnose des beobachteten Problems. Aus ihnen ergibt sich keine eindeutige kausale Zerlegung zwischen Referenz-, Forward- und Bound-Effekten. [Vorwärts- und Geometriediagnostik](results/forward_summary.csv)

## Historische und neue Entscheidungskriterien

**Phase 5.5a, unabhängige Kalibrierung.** Bei 0,005 % und 0,01 % Kalibrier-SD bestehen beide Budgets. Die ursprünglichen Kriterien umfassten den Vergleich gegen die beste unkalibrierte Methode (mindestens 15 % Flow-Gewinn), den gleich kalibrierten Forest (mindestens 5 %), mindestens vier Engine-Gewinne gegen den Forest ohne Nc, starke Flow-Fälle, schwierige Kontraste und saubere Toleranzen für beide Ziele. Diese historische Entscheidung betrifft die Kalibrierinformation. [Archivierte Phase-5.5a-Gates](results/phase55a_calibration_gates.csv)

| Vorab festgelegtes KI-Kriterium im Primärregime | 8 Punkte | 64 Punkte |
| --- | --- | --- |
| Flow-MAE kleiner als Sensor-Loss | Verfehlt | Verfehlt |
| Flow-MAE mindestens 5 % unter kalibriertem J2 | Verfehlt | Verfehlt |
| Mindestens vier Flow-Gewinne gegen J2 | 3/6 · verfehlt | 4/6 · erfüllt |
| Efficiency-MAE höchstens 5 % über J2 | Verfehlt | Verfehlt |
| Starke Flow-Fälle höchstens 5 % über J2 und Sensor-Loss | Verfehlt | Verfehlt |
| Endliche Prognosen und voller lokaler Rang | Erfüllt | Erfüllt |

**No-go für die Fortführung dieser diagnostischen Loss-Variante.** Kalibriertes J2 bleibt der Maßstab für die gemeinsame Schätzung und den präzisen Betrag schwieriger Kontraste. Die getestete Gewichtung verändert die Lernpriorität innerhalb derselben verfügbaren Beobachtungen. Die Resultate gelten für diese sechs Development-Engines, diese hypothetische Kalibrierung und die eine eingefrorene Modellkonfiguration. Es wurde keine Architektur- oder Hyperparametersuche gestartet. [KI-Gates](results/ai_success_gates.csv) · [Mathematischer Formelkatalog](../../MATHEMATICAL_FORMULA_CATALOG.md)
