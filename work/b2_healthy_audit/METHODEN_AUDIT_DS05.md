# Methodenaudit der Healthy-Reference-Auswertung auf N-CMAPSS DS05

**Stand:** 2. Dezember 2026  
**Gegenstand:** vier Varianten A, B, R und AR auf derselben Stichprobe der sechs DS05-Development-Triebwerke.

## Kernergebnis

Die gespeicherten Vorhersagen ergeben für R gegenüber der Rohsensor-Baseline A **55,37 % weniger MAE für `HPC_eff_mod`** und **55,81 % weniger MAE für `HPC_flow_mod`**. Die Kontrollrechnungen bestätigen alle Metriken und archivierten Validierungsresiduen. Im geprüften Datenpfad gibt es keinen Hinweis auf direkte Zielwertleckage oder einen Fit auf dem zurückgehaltenen Triebwerk.

**Die äußere Trennung ist beim Fit sauber. Bei der Stichprobenplanung gilt eine Einschränkung.** Die gemeinsame Stichprobengröße wurde vor dem LOEO-Split mit Flugmetadaten aller sechs Development-Triebwerke bestimmt. Die Ergebnisse sind als gepaarter Vergleich auf der festen Development-Stichprobe interpretierbar. Ein strikt foldunabhängiger Stichprobenentwurf und eine Bestätigung auf zusätzlichen Triebwerken sind damit nicht belegt.

## Prüfstatus

| Frage | Bewertung | Befund |
|---|---|---|
| 1. Äußere LOEO-Trennung | **Bestätigt für Fits. Problematisch für eine vollständig foldunabhängige Stichprobe.** | Die sechs Fits schließen je eine Engine aus. Die Zahl der ausgewählten Zyklen hängt vom Minimum über alle sechs Engines ab. |
| 2. Healthy-Referenz der Validierungs-Engine | **Bestätigt** | Die Referenz verwendet ausschließlich Stichprobenzeilen mit `cycle ≤ 10` aus den fünf Trainings-Engines. |
| 3. Trainingsresiduen | **Bestätigt** | Jede der fünf Trainings-Engines erhält eine Referenz aus den jeweils vier anderen. Vier Referenz-Engines im Training und fünf bei der Validierung erzeugen einen möglichen Verteilungsunterschied. |
| 4. Eingaben und Datenleckage | **Bestätigt für den geprüften Datenpfad** | `unit` und `cycle` dienen als Metadaten. Die zwei HPC-Parameter sind Ziele. `hs`, RUL und virtuelle Sensoren gehen in keinen Trainings- oder Auswahlpfad ein. Für die globale Stichprobenregel gilt Punkt 1. |
| 5. Vorverarbeitung | **Bestätigt für alle gelernten Transformationen** | Betriebspunkt-Scaler und kNN-Referenz lernen auf den zugehörigen frühen Trainingszeilen. Der Zielwert-Scaler lernt auf dem äußeren Trainingsfold. Die Physikmerkmale haben feste Formeln. |
| 6. Fairness A, B, R und AR | **Bestätigt für den gepaarten Vergleich** | Gleiche Rohzeilen, Folds, Ziele und Forest-Einstellungen. R und AR verwenden keine zusätzlichen HDF5-Zeilen. Sie nutzen die frühen Sensormessungen aus derselben Stichprobe zusätzlich als Zielgrößen eines Referenzmodells. |
| 7. Reproduzierbarkeit der Kennzahlen | **Bestätigt für die Nachrechnung. Vollständiger historischer Trainingsreplay noch nicht überprüfbar anhand der gespeicherten Modelle.** | Alle 48 Engine-Kennzahlzeilen, 324 Teilgruppen-Kennzahlzeilen und acht Makrozeilen stimmen mit der Nachrechnung aus den CSVs exakt überein. Historische Forest-Objekte und Trainingsresiduen gehören nicht zu den gespeicherten Artefakten. |

## 1. Äußere LOEO-Trennung und Stichprobenentwurf

Die Stichprobe umfasst **24.960 eindeutige HDF5-Zeilen** mit 65 Zyklen und 64 Zeilen je Zyklus pro Engine. Jeder Fold umfasste 20.800 Trainings- und 4.160 Validierungszeilen mit disjunkten Engine- und Zeilenmengen. Für R und AR werden ausschließlich `data[train]`, `train_r` und `y[train]` an den Fit übergeben. Die Validierungsdaten werden erst für die Prognose an das gefittete Modell übergeben. A und B verwenden denselben gruppierten Fit-Pfad der Baseline. (`healthy_b2_ds05.py:89–95, 118–144` und `train_b2_ds05.py:109–125`.) B ruft diese Baseline-Funktion in `fit_physics_b2.py:77–87` auf.

Die tatsächlichen Zyklusanzahlen betragen für Engines 1–6 **80, 80, 65, 99, 100 und 67**. Der Code bestimmt die Zahl der zu ziehenden Zyklen aus dem Minimum aller sechs Engines. Auch das Zeilenbudget ist das Minimum aus der Obergrenze 64 und den Längen der gemeinsam ausgewählten Flüge. Auf dieser Stichprobe ist es 64. Ohne die Metadaten von Engine 3 ergäbe dieselbe Minimumregel **67 statt 65** ausgewählte Zyklen. Damit kann die gehaltene Engine über ihre Flugmetadaten den Stichprobenumfang für andere Engines mitbestimmen. Es wird dabei kein Zielwert und kein Sensorwert zur Auswahl verwendet. Der Einfluss dieser Metadaten auf die Effektgröße wurde nicht gemessen. (`train_b2_ds05.py:45–74, 84–106, healthy_b2_ds05.py:102–123`.)

## 2. Healthy-Referenz der Validierungs-Engine

Der Referenzindex ist `train[cycle[train] <= 10]`. Er enthält je äußerem Fold zwischen **2.560 und 2.752** Messzeilen aus genau fünf Trainings-Engines. kNN erhält vier Betriebsgrößen als Eingaben und 14 gemessene Sensorwerte als Regressionsziele. Für die ausgelassene Engine werden erwartete Sensorwerte aus deren gemessenen Betriebsgrößen vorhergesagt. Ihr jeweiliges Residuum ist **gemessener Sensorwert minus erwarteter Sensorwert**. Das Verwenden der gemessenen Sensorwerte zur Residuenbildung gehört zum Vorhersagepfad. `cycle ≤ 10` ist ein festes Frühphasen-Kriterium und ein nicht durch Gesundheitslabels verifizierter Stellvertreter für einen gesunden Zustand. (`healthy_b2_ds05.py:13–16, 21–27, 45–59, 70–85`.)

## 3. Cross-Fitting der Trainingsresiduen

Bei jeder Trainings-Engine entfernt die Schleife sämtliche Zeilen dieser Engine aus dem frühen Referenzpool. Die 30 inneren Referenzen umfassen je **1.920 bis 2.304 Messzeilen** aus vier anderen Trainings-Engines. Die äußere Validierungs-Engine fehlt in allen inneren Referenzen. Dadurch kann der kNN seine Trainingsresiduen nicht durch Nachbarn vom selben Triebwerk künstlich verkleinern. (`healthy_b2_ds05.py:45–58, 85–86, 130–135`.)

Die fünf Engines bei der Validierung können mehr Betriebspunkte abdecken als die vier Engines je innerem Modell. Außerdem können sich Skalierung und Zusammensetzung der Nachbarn unterscheiden. Der Forest lernt somit auf Residuen, die unter einer etwas anderen Referenz entstehen als die späteren Validierungsresiduen. Das ist eine **methodische Einschränkung**. Richtung und Größe ihres Einflusses auf den beobachteten Gewinn wurden in diesem Audit nicht bestimmt. Die gespeicherten Unterlagen bezeichnen den Unterschied ausdrücklich. (Konfiguration `b2_healthy/experiment_config.json:140–147`.)

## 4. Eingabepfade und Metadaten

- **Merkmale:** `X` entsteht ausschließlich aus `W_dev` und `X_s_dev`. A erhält diese 18 Spalten. B fügt vier deterministische Funktionen derselben Sensorwerte hinzu. R verwendet die vier Betriebsgrößen und 14 Residuen. AR verbindet die 18 Rohgrößen mit 14 Residuen. (`train_b2_ds05.py:35–42, 84–106, fit_physics_b2.py:10–27, 71–85, healthy_b2_ds05.py:118–135`.)
- **HPC-Ziele:** Die beiden Spalten `T_dev[:, 4:6]` werden als `y` gelesen und für die Zielskalierung und Regression auf den Trainingszeilen sowie für die Bewertung verwendet. Die Healthy-Referenz erhält sie nicht. Die globalen Gleichheits- und Endlichkeitsprüfungen bestätigen gültige Artefakte und Daten. Ein Fehler stoppt den Lauf, ohne einzelne Zeilen auszuwählen oder einen Fit anzupassen. (`train_b2_ds05.py:95–106, fit_physics_b2.py:30–47, healthy_b2_ds05.py:21–27, 108–116, 130–135`.)
- **Metadaten und offizielle Tests:** Aus `A_dev` werden nur die ersten zwei Spalten gelesen. `unit` und `cycle` steuern die Stichprobe, Gruppierung, frühe Referenzauswahl und Teilgruppenauswertung. `hs`, `X_v_*`, `Y_*` und die offiziellen `*_test`-Matrizen werden in den geprüften Pfaden nicht gelesen. Das aus den Validierungszyklen berechnete Spätphasenmerkmal bleibt eine Diagnose. Starke Flow-Degradation wird erst bei der Auswertung über den Istwert definiert. (`train_b2_ds05.py:84–106, healthy_b2_ds05.py:45–69, 130–140, report_healthy_b2_ds05.py:25–62`.)

## 5. Gelerntes Preprocessing und Fairness

Der Betriebspunkt-Scaler ist Teil des jeweiligen kNN-Modells und wird auf genau dessen frühem Trainingspool angepasst. `TransformedTargetRegressor` passt den Zielwert-Scaler beim Modellfit mit `y[train]` an. Bei Vorhersagen werden beide Ziele in die Originalskala zurücktransformiert. Bs Temperatur- und Druckumrechnungen werden vor der Gruppenteilung zeilenweise angewandt, ohne Parameter aus den Validierungspunkten abzuleiten. (`healthy_b2_ds05.py:21–27, 89–95, 130–135, train_b2_ds05.py:113–120, fit_physics_b2.py:13–27, 71–85`.)

Die Betriebspunktabdeckung nutzt einen festen äußeren Healthy-Scaler. Für die Distanzkalibrierung dürfen ausschließlich frühe Punkte anderer Trainings-Engines Nachbarn sein. Die frühe Engine, deren Punkt gerade für die Kalibrierung betrachtet wird, trägt dennoch zum äußeren Scaler bei. Diese Kalibrierung ist eine **deskriptive Abdeckungsdiagnose**. Weder die Distanzschwelle noch die Einordnung einzelner Validierungspunkte verändern den Fit oder den Vergleich auf allen Zeilen. (`healthy_b2_ds05.py:30–42, 57–69, 130–138, report_healthy_b2_ds05.py:37–61, 79–86`.)

Für A, B, R und AR stimmen die gespeicherten Zeilen, Ziele, Folds und Modellparameter überein. Der gemeinsame Forest verwendet 100 Bäume, Tiefe 14, `min_samples_leaf=8`, `max_features=1.0`, Bootstrap, Seed 42 und drei Jobs. In der Kontrollrechnung stimmten die übernommenen Vorhersagen A und B bitgenau mit ihren gespeicherten Quellspalten überein. R und AR nutzen mit der Healthy-Referenz einen zusätzlichen Lernschritt auf einer **Teilmenge derselben Trainingszeilen**. Dieser Unterschied ist in den Methoden und der Konfiguration dokumentiert. Der Vergleich prüft den Nutzen der gesamten Residuenpipeline bei gleichen Messzeilen und Forest-Einstellungen. (`healthy_b2_ds05.py:102–116, 123–151, 164–176, train_b2_ds05.py:41–42, 183–195, fit_physics_b2.py:54–85`.) (Konfiguration `b2_healthy/experiment_config.json:34–50, 140–151`.)

## 6. Nachrechnung und Reichweite des Befunds

| Zielgröße | A Makro-MAE | R Makro-MAE | R Makro-RMSE | R Makro-Bias | MAE-Gewinn |
|---|---:|---:|---:|---:|---:|
| `HPC_eff_mod` | 0,0017387801 | 0,0007760093 | 0,0013049510 | −0,0000612832 | 55,37 % |
| `HPC_flow_mod` | 0,0041355427 | 0,0018276739 | 0,0034138021 | +0,0006262584 | 55,81 % |

Geprüft wurde je Engine, Ziel und Variante mit Fehler **Prognose minus Istwert**. MAE ist der Mittelwert des absoluten Fehlers, RMSE die Wurzel des mittleren quadrierten Fehlers und Bias der mittlere vorzeichenbehaftete Fehler. Die Makrokennzahlen sind arithmetische Mittel der sechs Engine-Kennzahlen. Der Gewinn ist `100 × (1 − Makro-MAE_R / Makro-MAE_A)`. Alle nachgerechneten Werte stimmten in der verwendeten numerischen Darstellung exakt überein. (`report_healthy_b2_ds05.py:14–17, 20–62, 79–86, 121–126`.) Geprüft wurden `predictions_oof.csv`, `coverage_rows.csv`, `metrics_by_engine.csv`, `metrics_macro.csv` und `metrics_by_subset.csv` unter `b2_healthy/`.

Eine begrenzte Kontrollrechnung instrumentierte die Referenzfunktion für **sechs äußere und 30 innere** Referenzmengen. Die 24.960 × 14 archivierten Validierungsresiduen wurden exakt reproduziert. Außerdem waren vier Kernskripte und zehn geprüfte Konfigurations- und Ergebnisdateien bytegleich mit den Einträgen im vorhandenen Übergabearchiv. Die Trainingsresiduen im historischen Lauf und die Forest-Objekte lassen sich anhand dieses Archivs nicht unabhängig auslesen. Ein erneuter Forest-Fit war für die Prüfung der gespeicherten Kennzahlen nicht erforderlich.

Der beobachtete Vorteil ist ein Ergebnis **auf dem vorliegenden DS05-Development-Vergleich**, mit sechs Engines und einem Modellseed. Die Stärke der unabhängigen Generalisierung und der Einfluss des vier-gegen-fünf-Engine-Referenzwechsels bleiben offen. Für die engere Behauptung einer vollständig foldunabhängigen Datenaufbereitung müsste bei einer späteren Bestätigung insbesondere das Stichprobenbudget vorab fixiert oder ausschließlich aus dem jeweiligen Trainingsfold bestimmt werden.

Der Audit lief lesend auf den vorhandenen Experimenten. Die offiziellen DS05-Testmatrizen wurden nicht verwendet. Lernende Kontrollläufe beschränkten sich auf die dokumentierten frühen kNN-Referenzen. Der Bericht ist ein separates Dokument neben den unveränderten Modell- und Ergebnisartefakten.
