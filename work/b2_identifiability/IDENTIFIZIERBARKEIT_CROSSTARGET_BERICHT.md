# Empirische Trennbarkeit und Cross-Target-Fehler auf N-CMAPSS DS05

**Masterarbeit B2 · 2. Dezember 2026**

**HPC Efficiency und HPC Flow Capacity sind auf DS05 Development nur bedingt getrennt schätzbar.** Bei ähnlichen Betriebszuständen trifft R die Richtung aller 355 Efficiency-Kontraste und 659 von 689 Flow-Kontrasten. Der gepoolte Flow-Befund verdeckt einen Gegenbefund innerhalb der Engines 1–4, wo R keinen der 26 Flow-Kontraste richtig ordnet. Getrennte Random Forests verbessern bei R den Makro-MAE um 5,15 % für Efficiency und 5,86 % für Flow. Der Efficiency-Vorteil auf Messpunktebene erstreckt sich auf fünf von sechs Engines. Der Flow-Vorteil wird von Engine 5 und 6 getragen. Die strukturelle Identifizierbarkeit der beiden physikalischen Modifikatoren bleibt mit diesem Beobachtungsdesign unbeurteilbar.

## Daten und Vorgehen

Die Analyse verwendet die sechs DS05-Development-Triebwerke und dieselben Leave-One-Engine-Out-Folds wie der Healthy-Reference-Pilot. Je Triebwerk gehen 65 Flüge mit je 64 Zeilen ein. Alle 24.960 nullbasierten HDF5-Zeilen wurden gegen die gespeicherten A- und R-Vorhersagen, die Zielwerte, die Fold-Zuordnung und die Abdeckungsdiagnostik abgeglichen. Die feste 65er-Regel erzeugt exakt dieselben Zeilen. Die beiden Zielwerte sind innerhalb jedes der 390 Flüge exakt konstant. Zieltrajektorien und Zielkorrelationen basieren deshalb auf einem Wert pro Flug. Die offizielle DS05-Teststichprobe bleibt reserviert.

A verwendet die vier Betriebsgrößen und 14 Rohsensoren. R verwendet dieselben Betriebsgrößen und 14 Healthy-Reference-Residuen. Die erwarteten Sensorwerte stammen aus distanzgewichteten KNN-Referenzen mit 15 Nachbarn und den frühen Stichprobenzeilen der Zyklen 1–10. Jede Trainingsengine wird gegen die übrigen vier Trainingsengines referenziert. Für die gehaltene Engine werden alle fünf Trainingsengines genutzt. `unit` und `cycle` dienen Stichprobe, Gruppierung und Diagnose. Die beiden HPC-Modifikatoren dienen dem beaufsichtigten Training und der nachgelagerten Auswertung. Weitere Gesundheitswerte, RUL, virtuelle Sensoren und `Fc` bleiben außerhalb der Prädiktoren.

Der Kontrasttest verwendet Flugpaare verschiedener Engines. Die Zielgröße, die ähnlich bleiben soll, hat eine absolute Toleranz von **0,001**. Die andere Zielgröße muss sich um mindestens **0,005** unterscheiden. Diese festen deskriptiven Grenzwerte in Modifikatoreinheiten setzen den Mindestkontrast auf das Fünffache der Toleranz. Für den Betriebspunktvergleich werden `alt`, `Mach`, `TRA` und `T2` auf den fünf Trainingsengines des jeweiligen LOEO-Folds standardisiert. Für jedes Flugpaar werden beide Holdout-Richtungen getrennt geprüft. Je Richtung müssen mindestens acht eindeutige Messpunktpaare innerhalb der euklidischen Distanz **0,35** liegen. Der Grenzwert folgt dem früheren DS05-Matching. Das Verfahren maximiert die Anzahl zulässiger Paare im Flugpaar und verwendet jede Zeile pro Richtung höchstens einmal. Als zusätzliche Diagnose wird der Unterschied in der relativen Position innerhalb der beobachteten Zyklusspanne auf 0,10 begrenzt. Die Prognosen werden für jede Zeile aus dem eigenen OOF-Fold übernommen. Die Trefferquote beschreibt die Richtung der mittleren prognostizierten Differenz auf den passenden Messpunktpaaren.

Signierte Fehler werden als Prognose minus Istwert berechnet. Positive Fehler bei negativen Modifikatoren zeigen eine Schätzung näher an null. Für gepoolte Fehlerkorrelationen werden beide Fehler durch die Standardabweichung des jeweiligen Trainingsziels geteilt. Auf Flugebene wird der signierte Fehler je Flug gemittelt. Die Zielraum-Heatmap nutzt feste Grenzen bei Efficiency von −0,02 und −0,01 und bei Flow zusätzlich −0,04. Sie berichtet einen mittleren Bias nur ab fünf Flügen aus mindestens zwei Engines je Zelle. Die Coverage-Diagnostik verwendet den archivierten Schwellenwert für die Nähe zur frühen Referenz. In der starken Flow-Teilgruppe werden Istwerte ≤ −0,04 zusätzlich bei −0,05 geteilt, um Zielstärke und Abdeckung separat zu beschreiben.

Für die getrennte Regression wurden je Merkmalsvariante zwölf Single-Target-Forests trainiert. Jeder Forest hat 100 Bäume, Tiefe 14, mindestens acht Zeilen je Blatt, alle Features je Split, Bootstrap und Seed 42. Der Zielwert-Scaler wird pro Ziel aus den 20.800 Trainingszeilen des jeweiligen Folds geschätzt. Jede Validierung verwendet dieselben 4.160 Zeilen. Die neu berechneten R-Validierungsresiduen stimmen mit den gespeicherten Residuen überein. A und R gemeinsam werden aus den geprüften historischen OOF-Vorhersagen bestimmt. Makro-MAE, Makro-RMSE und Makro-Bias mitteln die sechs Engine-Kennzahlen gleichgewichtet.

## Zieltrajektorien und Abdeckung

Die Zielkorrelation ist über die 390 Flüge gepoolt **r = 0,520 und ρ = 0,930**. Bei Engines 1–4 beträgt sie **r = 0,937 und ρ = 0,963**, bei Engines 5–6 **r = 0,893 und ρ = 0,941**. Innerhalb jeder Engine sind beide Ziele zudem stark mit der relativen Zyklusposition verbunden (Spearman ρ zwischen −0,996 und −0,969). Das gemeinsame Altern und triebwerksspezifische Zieltrajektorien prägen die Korrelation. Der jeweils letzte Stichprobenflug zeigt bei Engines 1–4 relativ größere Efficiency-Verluste und bei Engines 5–6 relativ größere Flow-Verluste. Das sind beobachtete Profile der Simulator-Modifikatoren.

| Engine | Pearson r der Ziele | Spearman ρ | Efficiency-Kontrastpaare bei ähnlichem W (eigene Flüge) | Flow-Kontrastpaare bei ähnlichem W (eigene Flüge) |
|---|---:|---:|---:|---:|
| 1 | 0,980 | 0,959 | 235 (16) | 184 (32) |
| 2 | 0,998 | 0,978 | 84 (24) | 137 (33) |
| 3 | 0,990 | 0,970 | 93 (21) | 141 (29) |
| 4 | 0,996 | 0,989 | 81 (23) | 167 (35) |
| 5 | 0,963 | 0,976 | 114 (22) | 463 (23) |
| 6 | 0,984 | 0,979 | 103 (21) | 286 (43) |

Ein Paar geht in die Zeile beider beteiligten Engines ein. Aufsummieren würde es doppelt zählen.

| Variierendes Ziel | Paare im Zielraum | Paare bei ähnlichem W | Verschiedene Engines / Flüge bei ähnlichem W | Paare ohne Flugwiederverwendung bei ähnlichem W¹ | Paare bei ähnlichem W und ähnlicher Zyklusposition |
|---|---:|---:|---:|---:|---:|
| Efficiency bei ähnlichem Flow | 398 | 355 | 6 / 127 | 41 | 24 |
| Flow bei ähnlicher Efficiency | 879 | 689 | 6 / 195 | 55 | 327 |

¹ Eine deterministische Auswahl ohne Flugwiederverwendung liefert eine Untergrenze der möglichen Paarzahl. Flüge derselben Engine bleiben abhängig. Beide Matching-Richtungen zusammen enthalten 36.355 Messpunktpaare mit einer medianen Distanz von 0,263. Pro Flugpaar beträgt der Median der kleineren Zahl passender Zeilen aus beiden Richtungen 16 für Efficiency und 14 für Flow.

Bei zusätzlicher Einschränkung auf eine ähnliche Zyklusposition bleiben 24 Efficiency-Kontraste aus 33 Flügen und fünf Engines. Davon liegen 23 innerhalb der Engines 1–4. Zwischen den beiden Profilgruppen bleibt ein einziges Paar. Innerhalb von Engines 5–6 bleiben selbst ohne die Einschränkung auf ähnliche Zyklusposition **keine** W-gestützten Efficiency-Kontraste. Dort lässt sich die getrennte Änderung in Efficiency bei annähernd konstantem Flow unter diesen Regeln nicht beurteilen.

Für Flow bleiben auch bei ähnlicher Zyklusposition 327 Paare aus 144 Flügen und allen sechs Engines. Davon verbinden 289 die Profilgruppen, 26 liegen innerhalb der Engines 1–4 und 12 zwischen Engine 5 und 6. Die Daten stützen damit deskriptive Kontraste in beide Richtungen. Die Breite und die Zusammensetzung dieser Evidenz unterscheiden sich deutlich nach Zielgröße.

| Kontrast bei ähnlichem W | Paare | Richtung richtig mit A | Richtung richtig mit R |
|---|---:|---:|---:|
| Efficiency, alle Engine-Paare | 355 | 355 | 355 |
| Flow, alle Engine-Paare | 689 | 388 | 659 |
| Flow, zwischen den Profilgruppen | 577 | 328 | 573 |
| Flow, innerhalb Engines 1–4 | 26 | 2 | 0 |
| Flow, innerhalb Engines 5–6 | 86 | 58 | 86 |
| Flow, zusätzlich ähnliche Zyklusposition | 327 | 136 | 297 |

Die gepoolte Richtungsquote für Flow von R beträgt 95,6 %. Bei den 689 Paaren bildet R im Median 47,6 % der tatsächlichen Flow-Differenz ab. Innerhalb der Engines 1–4 beträgt der mediane Quotient aus geschätzter und tatsächlicher Flow-Differenz −0,191. Die 26 Paare umfassen 30 verschiedene Flüge und vier Engine-Paarungen. Auch bei zusätzlichem Abgleich der Zyklusposition verbleiben dieselben 26 Paare und dieselbe Fehlrichtung. Die starke gepoolte Quote wird hauptsächlich von Vergleichen zwischen unterschiedlichen Profilgruppen getragen. Jeder Partnerwert stammt aus dem eigenen LOEO-Fold. Die Ergebnisse sind eine gepaarte Diagnose aus überlappenden Folds mit wiederverwendeten Flügen.

## Zusammenhänge der Vorhersagefehler

Die Tabelle zeigt die Pearson-Korrelation der signierten Flugmittelfehler nach Skalierung mit der Trainingsstandardabweichung.

| Engine | Rohsensoren A | Healthy-Residuals R |
|---|---:|---:|
| 1 | −0,840 | −0,541 |
| 2 | +0,462 | +0,654 |
| 3 | +0,844 | +0,689 |
| 4 | +0,802 | +0,625 |
| 5 | −0,415 | −0,833 |
| 6 | +0,911 | +0,411 |
| Gepoolt | +0,051 | −0,207 |

Die gepoolte Spearman-Korrelation beträgt +0,371 in A und +0,147 in R. Pearson und Spearman unterscheiden sich bei R im Vorzeichen. Das gepoolte Mittel verschleiert die unterschiedlichen Muster je Triebwerk. Die stärker negative Fehlerkopplung in Engine 5 und die positiven Korrelationen in Engines 2–4 sind beschreibende Befunde. Beide können durch die gemeinsame Veränderung der Zielwerte über den Lebenszyklus und triebwerksspezifische Fehler entstehen.

Die Heatmap zeigt für R bei Engines 1–4 sechs Flüge aus drei Engines mit Efficiency ≤ −0,02 und Flow im Intervall (−0,02, −0,01]. Beide Verluste werden im Mittel unterschätzt (Bias +0,00099 und +0,00216). Bei Engines 5–6 gibt es zwölf Flüge aus beiden Engines mit Efficiency > −0,01 und Flow zwischen −0,04 und −0,02. Hier überschätzt R den Efficiency-Verlust (−0,00125) und unterschätzt den Flow-Verlust (+0,00714). A hat in derselben Zelle einen Flow-Bias von +0,01938. Insgesamt erfüllen sieben von 24 Zellen die Mindestabdeckung. Die Kombination aus sehr negativer Efficiency (≤ −0,02) und stark negativem Flow (≤ −0,04) kommt in der Stichprobe nicht vor. Die zehn stark Flow-degradierten Flüge gehören jeweils zu einer nur von einer Engine belegten Zelle.

| Starker Flow, R gemeinsam | Flüge | Flow-MAE | Efficiency-Bias | Flow-Bias |
|---|---:|---:|---:|---:|
| Engine 5 | 6 | 0,01369 | −0,00409 | +0,01324 |
| Engine 6 | 4 | 0,01179 | +0,00419 | +0,00954 |

Bei Engine 5 liegen 192 der 384 starken Zeilen unter dem Flow-Trainingsminimum. Bei Engine 6 liegen alle 256 starken Zeilen innerhalb ihres Trainingszielbereichs. Für Engine 6 beträgt der Flow-MAE innerhalb der stärkeren Teilgruppe (Istwert ≤ −0,05) bei referenznahen Punkten 0,00830 und bei referenzfernen 0,04972. Die beiden Teilsätze haben denselben mittleren Istwert (−0,05620). Die entfernten Zeilen stammen aus nur zwei Flügen und umfassen vier Messpunkte. Bei Engine 5 sind die starken fernen Punkte im Mittel weniger stark degradiert als die starken nahen (−0,04931 gegenüber −0,05714). Ihre Fehler liegen trotzdem höher (0,01985 gegenüber 0,01351). Solche Unterschiede zeigen Fehlerfälle mit schwacher Abdeckung. Der Einfluss der Abdeckung lässt sich aus den Teilgruppen nicht ursächlich ableiten.

## Gemeinsame gegenüber getrennter Regression

Die Pfeile zeigen jeweils gemeinsam → separat. Die beiden Fehlermaße und der Bias sind in dimensionslosen Modifikatoreinheiten angegeben.

| Eingaben | Ziel | Makro-MAE | Makro-RMSE | Makro-Bias | Engines mit kleinerem MAE/RMSE |
| --- | --- | --- | --- | --- | --- |
| R | Efficiency | 0,000776 → 0,000736 | 0,001305 → 0,001215 | −0,000061 → +0,000019 | 5/6 · 5/6 |
| R | Flow | 0,001828 → 0,001721 | 0,003414 → 0,003234 | +0,000626 → +0,000415 | 4/6 · 4/6 |
| A | Efficiency | 0,001739 → 0,001635 | 0,002554 → 0,002405 | +0,000167 → +0,000224 | 5/6 · 5/6 |
| A | Flow | 0,004136 → 0,004111 | 0,007120 → 0,006930 | +0,000775 → +0,000882 | 4/6 · 4/6 |

| Engine | Ziel | MAE gemeinsam → separat | RMSE gemeinsam → separat | Bias gemeinsam → separat | ΔMAE |
| --- | --- | --- | --- | --- | --- |
| 1 | Efficiency | 0,000651 → 0,000653 | 0,000973 → 0,000975 | −0,000069 → −0,000099 | −0,29 % |
| 1 | Flow | 0,001723 → 0,001650 | 0,002828 → 0,002718 | −0,001668 → −0,001591 | +4,20 % |
| 2 | Efficiency | 0,000810 → 0,000775 | 0,001331 → 0,001255 | +0,000198 → +0,000195 | +4,39 % |
| 2 | Flow | 0,000973 → 0,001348 | 0,001752 → 0,002783 | −0,000032 → −0,000444 | −38,53 % |
| 3 | Efficiency | 0,000552 → 0,000548 | 0,000945 → 0,000917 | +0,000088 → +0,000095 | +0,74 % |
| 3 | Flow | 0,000626 → 0,000678 | 0,000994 → 0,001073 | −0,000040 → −0,000045 | −8,21 % |
| 4 | Efficiency | 0,000532 → 0,000511 | 0,000865 → 0,000844 | +0,000057 → +0,000089 | +3,96 % |
| 4 | Flow | 0,001116 → 0,001112 | 0,001751 → 0,001739 | +0,000268 → +0,000285 | +0,31 % |
| 5 | Efficiency | 0,000997 → 0,000850 | 0,001737 → 0,001440 | −0,000905 → −0,000759 | +14,79 % |
| 5 | Flow | 0,002900 → 0,002551 | 0,005902 → 0,005091 | +0,002605 → +0,002230 | +12,03 % |
| 6 | Efficiency | 0,001113 → 0,001080 | 0,001979 → 0,001857 | +0,000265 → +0,000594 | +3,00 % |
| 6 | Flow | 0,003628 → 0,002984 | 0,007257 → 0,005999 | +0,002624 → +0,002058 | +17,76 % |

Bei R sinken Efficiency-MAE und -RMSE auf Messpunktebene für fünf Engines. Engine 5 erzielt die größte Verbesserung (+14,79 % MAE und +17,09 % RMSE). Auf Flugmitteln steigt der Efficiency-Makro-MAE jedoch um 1,79 %, während der RMSE um 0,77 % sinkt. Der Vorteil hängt daher auch von der Auswertungsebene ab. Bei A verbessert die separate Efficiency-Schätzung MAE und RMSE ebenfalls in fünf Folds, mit einer Verschlechterung für Engine 6.

Der R-Flow-MAE sinkt in Engines 5–6 im Mittel um 15,22 % und steigt in Engines 1–4 um 7,90 %. In Engine 2 steigen Flow-MAE um 38,53 % und Flow-RMSE um 58,82 %. Über alle Engines sinken der R-Flow-MAE auf Flugmitteln um 8,18 % und der RMSE um 10,39 %. Bei starkem Flow sinkt der R-MAE für Engine 5 von 0,01369 auf 0,01075 und für Engine 6 von 0,01179 auf 0,00691. Der Flow-Bias bleibt in diesen Fällen positiv (+0,00980 und +0,00473). Bei den vier stark degradierten und referenzfernen Zeilen der Engine 6 verbleibt ein MAE von 0,04919.

Die gepoolte Pearson-Korrelation der skalierten Flugmittelfehler von R ändert sich von −0,207 auf −0,005. In Engine 5 bleibt sie fast gleich (−0,833 auf −0,828), in Engine 6 steigt sie von +0,411 auf +0,619. Bei A steigt die gepoolte Korrelation von +0,051 auf +0,160. Auch bei getrennten Forests bleiben die Fehler je Engine teils stark korreliert. Die beiden separaten Forests enthalten insgesamt 200 Bäume. Jedes Ziel sieht 100 Bäume. Der gemeinsame Forest speichert 100 Bäume mit gemeinsam genutzten Splits und zwei Ausgaben. Der Vergleich variiert damit neben der Split-Auswahl auch die gemeinsame Modellkapazität. Er beruht auf einer festen Realisierung mit Seed 42.

Die folgende Tabelle zeigt die sekundäre Rohsensor-Kontrolle. Positive Prozentwerte bedeuten kleinere Fehler durch die getrennte Regression.

| Engine | A Efficiency ΔMAE | A Efficiency ΔRMSE | A Flow ΔMAE | A Flow ΔRMSE |
| --- | --- | --- | --- | --- |
| 1 | +6,37 % | +7,40 % | +7,54 % | +11,81 % |
| 2 | +6,79 % | +7,93 % | +1,06 % | +2,29 % |
| 3 | +13,10 % | +11,64 % | +4,95 % | +9,57 % |
| 4 | +10,12 % | +8,60 % | −10,28 % | −0,23 % |
| 5 | +6,42 % | +7,01 % | +1,76 % | +2,02 % |
| 6 | −8,72 % | −9,61 % | −1,63 % | −0,03 % |

## Einordnung für die Masterarbeit

| Status | Aussage |
|---|---|
| Bestätigt | In der beobachteten Development-Stichprobe gibt es Flugpaare verschiedener Engines mit vergleichbaren W und deutlich verschiedenen Werten eines Ziels bei ähnlichem anderen Ziel. R ordnet die beobachteten Efficiency-Kontraste richtig und zeigt bei Flow einen gruppenabhängigen Vorteil. |
| Bestätigt | Die Fehlerkopplung ändert ihr Vorzeichen zwischen Engines. R schätzt Flow in den beobachteten starken Fällen im Mittel zu wenig negativ. Die getrennte Efficiency-Regression verbessert beide zeilenbasierten Fehlermaße in fünf Folds. Die getrennte Flow-Regression nutzt vor allem Engines 5 und 6 und verschlechtert Engine 2 deutlich. |
| Hypothese | Die gemeinsame Split-Auswahl kann Fehler in einzelnen Regionen mitverursachen. Dazu passen einzelne Gewinne separat trainierter Forests. Enginetypische Trajektorien, eingeschränkter Support und Unterschiede in der Kapazität bleiben konkurrierende Erklärungen. |
| Nicht prüfbar | Bei Engines 5–6 fehlen W-gestützte Efficiency-Kontraste mit ähnlichem Flow. Es fehlen beobachtete Fälle mit gleichzeitig Efficiency ≤ −0,02 und Flow ≤ −0,04. Ein trennscharfes physikalisches Sensorsignal über den gesamten Zielraum und die Generalisierung auf unabhängige Engines bleiben offen. |

**Konsequenz.** Der B2-Beitrag kann empirische Schätzbarkeit unter dokumentierten Betriebs- und Zielbedingungen quantifizieren und gezielt die Fälle zeigen, in denen eine Vorhersage systematisch scheitert. Für eine spätere sensorbezogene Kontrastanalyse bieten sich T24, T30, Nc, Wf, P24, Ps30 und T48 in unterstützten Flugpaaren an. Ps30 ist ein statischer Austrittsdruck. Ps30/P24 ist damit ein empirischer Druckindikator. Ein totaler P30 und der tatsächliche HPC-Massenstrom sind für diese Analyse nicht als beobachtete Größen verfügbar.

**Zwei Fragen an Prof. Xiaowei**

1. Gibt es Zugriff auf einen thermodynamischen Simulator oder ein HPC-Kennfeld, in dem wir Efficiency und Flow Capacity einzeln bei festem Betriebspunkt variieren und die beobachtbaren Sensorantworten mit realistischen Messunsicherheiten vergleichen können?
2. Falls der Zugang fehlt, welche Betriebs- und Degradationsbereiche sollen den empirischen Gültigkeitsbereich der Arbeit bestimmen, und welche zusätzliche Engine-Population wäre für eine unabhängige Bestätigung nötig?

## Ergebnisdateien

`target_trajectories.png` zeigt die Zieltrajektorien und Endzustände. `target_overlap.png` zeigt die Abdeckung je Engine. `cross_target_errors.png` zeigt die signierten Fehler in unterstützten Zielraumzellen. `joint_vs_separate_rf.png` zeigt MAE- und RMSE-Änderungen je Fold. Die Tabellen enthalten außerdem Vorzeichen, Rohskalen, Fold-Normalisierung, Abdeckungszahlen und alle Modellvorhersagen. Die Eingangsprüfung steht in `config_and_data_audit.json`. Die Schritte zur Wiederholung stehen in `AUSFUEHRUNG.md`.
