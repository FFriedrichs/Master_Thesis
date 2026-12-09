# Robustheitsprüfung der Healthy Reference auf N-CMAPSS DS05

**2. Dezember 2026 · Masterarbeit B2**

Das Residualmodell R senkt auf den sechs Development-Triebwerken den Makro-MAE gegenüber der Rohsensor-Baseline A in jeder der neun KNN-Konfigurationen. Der Gewinn liegt bei **48,82–55,39 % für HPC Efficiency** und **48,32–59,31 % für HPC Flow Capacity**. Die beiden methodischen Kontrollen liefern weiterhin Gewinne um 52–53 %. Die stärkste Ausnahme ist die Efficiency-Schätzung für Engine 5, deren RMSE bei allen neun Einstellungen steigt.

## Versuchsaufbau

- Sechs Leave-One-Engine-Out-Folds auf DS05 Development. **A** nutzt vier Betriebsgrößen und 14 Rohsensoren. **R** nutzt dieselben Betriebsgrößen und 14 Abweichungen zwischen gemessenen und erwarteten Sensorwerten. Nur die beiden Zielspalten von `T_dev` dienen dem Forest als Trainingsziele. Triebwerk und Flugzyklus dienen der Stichprobenbildung und der frühen Referenzauswahl. Die offiziellen Testtriebwerke bleiben reserviert.
- Die Referenz verwendet distanzgewichtetes euklidisches kNN in den vier standardisierten Betriebsgrößen. Je Fit werden der Scaler und kNN auf ausgewählten Zeilen aus den Zyklen 1 bis 5, 10 oder 15 der zulässigen Trainingstriebwerke gefittet. Trainingsresiduen kommen aus vier anderen Trainingstriebwerken. Für Validierungsresiduen verwendet der Hauptvergleich alle fünf Trainingstriebwerke. Der Forest nutzt 100 Bäume, Tiefe 14, mindestens acht Zeilen je Blatt, alle Features je Split, Bootstrap und Seed 42. Der Zielwert-Scaler sieht nur den jeweiligen Trainingsfold.
- Das feste Budget beträgt 65 oder 50 gleichmäßig über die Zyklusränge verteilte Flüge je Triebwerk mit 64 Zeilen je Flug. Gewählt werden die mittleren Zeilenpositionen von 64 gleich breiten Abschnitten in HDF5-Reihenfolge. Jedes Triebwerk wird separat beprobt. A und R teilen Trainings- und Validierungszeilen pro Vergleich. Die Folds haben bei 65 Flügen 20.800 Trainings- und 4.160 Validierungszeilen, bei 50 Flügen 16.000 und 3.200. Für die zusätzliche Auswertung trainiert das kleinere Modell weiterhin auf 16.000 Zeilen und prognostiziert die je Fold ursprünglichen 4.160 Zeilen.
- Der Abdeckungsindikator vergleicht den Abstand zum k-ten frühen Nachbarn mit dem 95. Perzentil der frühen, triebwerksübergreifenden Referenzabstände im Training. Der Scaler für diese Kalibrierung sieht alle frühen Zeilen des äußeren Trainingsfolds, die Nachbarsuche schließt jeweils die Engine des abgefragten Kalibrierungspunkts aus. Die Abdeckung dient der Auswertung. Für die Einzelkontrollen mit vier Referenztriebwerken gilt die jeweilige Schwelle des Piloten. Die späte Phase beginnt bei 85 % der beobachteten Zyklusspanne.
- Ein positiver Gewinn bedeutet weniger Fehler gegenüber A. Makro-MAE und Makro-RMSE sind ungewichtete Mittel der sechs Engine-Metriken. Für die Flugmittel-Auswertung wird pro Flug zuerst der mittlere signierte Fehler gebildet und auf diesen Flugfehlern je Engine MAE und RMSE berechnet. Die Auswertung zählt außerdem Flüge mit kleinerem zeilenbasiertem MAE. Bias ist Prognose minus Istwert. Alle Fehlerwerte stehen in dimensionslosen Modifikatoreinheiten.

## Bestätigte Ergebnisse

### Referenzfenster und Nachbarzahl

Prozentwerte geben die relative Fehlerreduktion von R gegenüber A an. Die Pilotzeile mit 10 Zyklen und k = 15 reproduziert die gespeicherten R-Prognosen in allen sechs Folds bis auf numerische Rundung.

| Zyklen | k | Efficiency ΔMAE | ΔRMSE | Flow ΔMAE | ΔRMSE |
| --- | --- | --- | --- | --- | --- |
| 5 | 5 | 54,88 % | 49,13 % | 51,03 % | 47,64 % |
| 5 | 15 | 51,07 % | 44,61 % | 50,09 % | 46,77 % |
| 5 | 30 | 48,82 % | 43,23 % | 48,32 % | 45,23 % |
| 10 | 5 | 55,39 % | 48,64 % | 56,57 % | 52,97 % |
| 10 | 15 | 55,37 % | 48,90 % | 55,81 % | 52,06 % |
| 10 | 30 | 53,81 % | 46,82 % | 53,18 % | 49,44 % |
| 15 | 5 | 54,70 % | 48,57 % | 59,31 % | 56,04 % |
| 15 | 15 | 55,38 % | 49,19 % | 58,76 % | 55,58 % |
| 15 | 30 | 54,73 % | 49,01 % | 58,87 % | 56,22 % |

Der Flow-MAE und der Flow-RMSE sinken in **54 von 54** Engine-Konfigurations-Paaren. Für Efficiency sinkt der MAE in **51 von 54** und der RMSE in **45 von 54** Paaren. Engine 5 erklärt sämtliche Engine-Verschlechterungen im Raster. Ihr Efficiency-MAE steigt mit 15 Zyklen je nach k um 2,87–15,32 %. Ihr Efficiency-RMSE steigt über alle neun Einstellungen um 5,54–35,41 %. Im Pilot liegt ihr später Efficiency-MAE selbst bei referenznahen Punkten höher als in A (0,003615 gegenüber 0,002304 bei 629 Zeilen).

### Ergebnisse je Triebwerk im Pilot

| Engine | Ziel | MAE A → R | RMSE A → R | Bias A → R | MAE-Gewinn |
| --- | --- | --- | --- | --- | --- |
| 1 | Efficiency | 0,001885 → 0,000651 | 0,002642 → 0,000973 | 0,000228 → −0,000069 | 65,44 % |
| 1 | Flow | 0,002931 → 0,001723 | 0,004038 → 0,002828 | −0,002912 → −0,001668 | 41,22 % |
| 2 | Efficiency | 0,002268 → 0,000810 | 0,003271 → 0,001331 | 0,000431 → 0,000198 | 64,27 % |
| 2 | Flow | 0,002982 → 0,000973 | 0,004788 → 0,001752 | −0,002386 → −0,000032 | 67,36 % |
| 3 | Efficiency | 0,001894 → 0,000552 | 0,002848 → 0,000945 | 0,000270 → 0,000088 | 70,87 % |
| 3 | Flow | 0,001984 → 0,000626 | 0,002759 → 0,000994 | −0,001235 → −0,000040 | 68,44 % |
| 4 | Efficiency | 0,001692 → 0,000532 | 0,002604 → 0,000865 | 0,000715 → 0,000057 | 68,55 % |
| 4 | Flow | 0,002222 → 0,001116 | 0,002963 → 0,001751 | −0,001337 → 0,000268 | 49,79 % |
| 5 | Efficiency | 0,001084 → 0,000997 | 0,001567 → 0,001737 | −0,000764 → −0,000905 | 7,95 % |
| 5 | Flow | 0,007726 → 0,002900 | 0,015073 → 0,005902 | 0,007015 → 0,002605 | 62,46 % |
| 6 | Efficiency | 0,001611 → 0,001113 | 0,002389 → 0,001979 | 0,000124 → 0,000265 | 30,91 % |
| 6 | Flow | 0,006968 → 0,003628 | 0,013101 → 0,007257 | 0,005507 → 0,002624 | 47,93 % |

Beim Pilot sinkt der MAE auf Flugmitteln um **66,19 %** für Efficiency und **59,68 %** für Flow. Der RMSE auf Flugmitteln sinkt um 60,68 % bzw. 58,36 %. Innerhalb der Flüge hat R den niedrigeren zeilenbasierten MAE auf **350 von 390** Flügen für Efficiency und **364 von 390** für Flow. Über das Raster liegen die Verbesserungen des Flugmittel-MAE bei 59,03–66,82 % bzw. 51,48–63,70 %. Die flugweise Aggregation kann gegenläufige Messpunktfehler ausgleichen.

### Stichprobenbudget

| Training und Validierung | Efficiency ΔMAE | ΔRMSE | Flow ΔMAE | ΔRMSE |
| --- | --- | --- | --- | --- |
| 65 → 65 Flüge | 55,37 % | 48,90 % | 55,81 % | 52,06 % |
| 50 → 65 Flüge | 51,56 % | 42,74 % | 52,99 % | 51,01 % |
| 50 → 50 Flüge | 51,46 % | 43,30 % | 51,92 % | 49,94 % |

Fest 65 × 64 reproduziert exakt alle 24.960 bisherigen HDF5-Zeilen. Mit 50 × 64 werden 19.200 Zeilen ausgewählt. Je Engine bleiben 34 bis 50 Flüge aus der ursprünglichen Stichprobe enthalten. Auf den ursprünglichen Validierungszeilen sinkt der relative Vorteil um 3,81 Prozentpunkte für Efficiency und 2,82 Prozentpunkte für Flow. Der Flow-Vorteil bleibt auf beiden Validierungsstichproben in allen sechs Folds erhalten. Bei der kleineren Stichprobe bleibt der Efficiency-RMSE von Engine 5 höher als in A, um 2,52 % auf den ursprünglichen und um 4,51 % auf den kleineren Validierungszeilen.

### Vier gegenüber fünf Referenztriebwerken

Je Fold bleibt der Forest samt Trainingsresiduen identisch. Bei der Validierung werden die Prognosen auf denselben Zeilen mit jeder der fünf möglichen Vierer-Referenzen separat berechnet. Jede Referenz stammt aus dem äußeren Training. Diese Kontrolle gleicht die Zahl der Referenztriebwerke in Training und Validierung an. Die Zusammensetzung und die Zahl der frühen Zeilen variieren zwischen den Vierergruppen.

| Referenz in der Validierung | Efficiency MAE / Gewinn | Flow MAE / Gewinn |
| --- | --- | --- |
| Fünf Triebwerke | 0,000776 / 55,37 % | 0,001828 / 55,81 % |
| Vier Triebwerke, Fehler über alle 30 Fälle gemittelt | 0,000808 / 53,54 % | 0,001940 / 53,08 % |
| Gemittelte Prognose der fünf Vierergruppen | 0,000751 / 56,82 % | 0,001848 / 55,32 % |

Jeder der 30 Vergleiche mit vier Referenztriebwerken ergibt je Ziel einen niedrigeren MAE als A. Gegenüber der Fünferreferenz steigt der MAE bei 25 von 30 Fällen für Efficiency und bei 26 von 30 für Flow. Die Prognosemittelung nutzt Informationen aus allen fünf Trainingstriebwerken und ist eine ergänzende Auswertung.

### Starke Flow-Degradation und Betriebspunktabdeckung

Bei Istwerten ≤ −0,04 ergeben sich im Pilot folgende Fehler.

| Engine | Zeilen | Flüge | MAE A → R | RMSE A → R | Bias A → R |
| --- | --- | --- | --- | --- | --- |
| 5 | 384 | 6 | 0,041909 → 0,013688 | 0,043235 → 0,016609 | 0,041909 → 0,013236 |
| 6 | 256 | 4 | 0,037746 → 0,011794 | 0,040174 → 0,017217 | 0,037278 → 0,009542 |

Über die neun Einstellungen reicht die MAE-Verbesserung von **61,07–80,49 %** für Engine 5 und **61,19–74,00 %** für Engine 6. Der Bias bleibt in beiden Engines über alle Einstellungen positiv. R schätzt die Degradation damit im Mittel zu schwach. Von Engine 5 liegen 192 starke Zeilen aus drei Flügen unter dem Trainingszielbereich. R senkt dort den MAE von 0,04992 auf 0,01649. Alle starken Zeilen von Engine 6 liegen innerhalb ihres Trainingszielbereichs.

Bei starken und referenznahen Punkten beträgt der Pilot-MAE von R 0,01351 für Engine 5 und 0,01119 für Engine 6. Für starke und referenzferne Punkte steigt er auf 0,01985 (11 Zeilen, vier Flüge) bzw. 0,04972 (vier Zeilen, zwei Flüge). A erreicht auf den vier fernen Punkten von Engine 6 einen MAE von 0,05178. Auf genau diesen vier Punkten liegt der R-MAE je nach Einstellung bei 0,02971–0,05008. Auch außerhalb der starken Fälle treten Ausnahmen auf. Beispielsweise steigt bei späten, referenzfernen Punkten von Engine 1 der Flow-MAE von A zu R um 8,38 % (neun Zeilen aus vier Flügen). Engine 3 hat im Pilot den größten Anteil später referenzferner Punkte (66 von 640), Engine 6 den größten Anteil später Punkte außerhalb mindestens einer frühen Einzelspanne (58 von 640). Die Indikatoren erfassen unterschiedliche Eigenschaften der Abdeckung.

## Verbleibende Einschränkungen

- Das Ergebnis ist robust **innerhalb der geprüften Development-Bedingungen**. Die sechs Validierungs-Engines sind dieselben wie im Pilot, die Trainingsfolds überlappen und alle Läufe verwenden Seed 42. Die Spannen sind Sensitivitätsbereiche. Eine unabhängige Bestätigung auf weiteren Engines steht aus.
- Die frühe Phase ist eine Näherung für Gesundheit. Ein längeres Fenster kann die Betriebspunkte besser abdecken und zugleich stärker veränderte Sensorzustände in die Referenz aufnehmen. Die Fehlerunterschiede trennen diese Mechanismen nicht. Das 65er-Budget ist für diese Sensitivitätsanalyse aus dem bekannten Pilotbudget festgeschrieben. Die 50er-Kontrolle ändert zugleich die Trainingsdichte, die ausgewählten Flüge und die Menge früher Referenzzeilen. Dieser Vergleich ist ein kombinierter Stichprobentest.
- Referenznähe ist eine relative Dichtediagnose der frühen Betriebszustände. Vergleichsgruppen können sich in Degradation und Flugprofil unterscheiden. Die kleinen referenzfernen Teilgruppen, der verbleibende Flow-Bias und die Efficiency-Ausnahme bei Engine 5 begrenzen die Aussage für einzelne Betriebszustände.

## Reproduktion

Vom Codex-Projektordner `/workspace/work` aus lassen sich die Läufe mit der DS05-HDF5-Datei und den geprüften Ordnern `b2_results` und `b2_healthy` wiederholen. Benötigt werden Python, NumPy, pandas, h5py, scikit-learn und Matplotlib. Die verwendeten Versionen und Parameter stehen in `b2_healthy_robustness/config.json`.

```bash
python robust_healthy_b2_ds05.py \
  --h5 N-CMAPSS_DS05.h5 --baseline b2_results --pilot b2_healthy \
  --out b2_healthy_robustness
python report_robust_healthy_b2_ds05.py --out b2_healthy_robustness
```

Der erste Befehl startet die Modellrechnung und übernimmt fertige Fold-Dateien aus `checkpoints/`. Für einen vollständigen Neuaufbau kann ein neuer Ausgabeordner angegeben werden. Der zweite Befehl erstellt Tabellen und die Grafik aus den gespeicherten Vorhersagen. Die Vorhersagen enthalten nullbasierte HDF5-Zeilen, Istwerte, Vergleichsprognosen und Abdeckungsdiagnostik. `reference_counts.csv` protokolliert die Zusammensetzung aller Referenzen. `metrics_by_engine.csv`, `metrics_by_flight.csv`, `metrics_flight_means_macro.csv` und `metrics_macro.csv` enthalten die gepaarten Fehlerkennzahlen.
