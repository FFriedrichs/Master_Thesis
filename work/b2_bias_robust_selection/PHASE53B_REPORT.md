# Phase 5.3b · Bias-robuste Messpunktauswahl auf N-CMAPSS DS05

**No-go für die bias-robuste Auswahl D als neuen DS05-Standard.** Bei acht Messpunkten mit freiem Gain und 0,5 % Gain-SD steigt das robuste Informationsmaß gegenüber S4 im Flugmedian auf das **2,81-Fache**. Der Flow-MAE steigt gleichzeitig von **0,497 auf 0,511 Prozentpunkte**. Die Auswahl verbessert vier der sechs Engines, doch die Nachteile bei Engine 1 und 3 überwiegen. Der Forest ohne Nc bleibt mit 0,373 pp die stärkere Referenz. [Entscheidung](gate_decision.json) · [Gepaarter Vergleich](information_error_link.csv)

## Festgelegter Versuchsaufbau

Die sechs äußeren Leave-One-Engine-Out-Folds enthalten je 65 Development-Flüge. Alle Verfahren greifen auf dieselben 64 archivierten Kandidaten pro Flug zu. Das primäre Budget ist acht Messpunkte. Alle 64 Punkte bleiben als gemeinsamer Vergleich erhalten. A–D sowie die archivierte Phase-4-Auswahl S5 werden mit demselben Ridge-Vorwärtsmodell und derselben Health-Box geschätzt. Modellskalierung, KNN-Referenz und Sensorkovarianz entstehen ausschließlich im jeweiligen äußeren Training. Die Referenz verwendet frühere Zyklen 1–10 und $k=15$. Die Sensorkovarianz verwendet innere OOF-Fehler und 15 % Diagonalschrumpfung. [Festes Protokoll](../b2_physical_sensitivity_model/PHASE53B_PROTOCOL.md) · [Trainingsaudit](fold_audit.csv)

| Auswahl | Regel und Bedeutung |
| --- | --- |
| A · S4 | Archivierte Messpunkte mit möglichst guter Abdeckung durch die frühe Healthy Reference. |
| B · W | Größtmögliche Punktabstände im standardisierten W-Raum, beginnend am Kandidatenpunkt, der dem Trainingszentrum am nächsten ist. |
| C · nominell | Ein äußeres Health-Antwortmodell. Maximiert den kleinsten Eigenwert nach Eliminierung eines unbekannten gemeinsamen Nc-Gains. |
| D · robust | Dieselbe Geometrie über fünf innere Health-Antworten. Maximiert das schlechteste Eigenwert-Ergebnis unter den fünf Populationen. |
| Phase 4 · S5 | Archivierte lokale informationsbasierte Auswahl mit Support- und Stabilitätsprüfung. Bei zu wenigen qualifizierten Punkten greift der damalige Proxy-Fallback. |
| Alle 64 | Gemeinsamer Kontrollpool für den Budgetvergleich. |

C und D starten mit dem besten aller 2.016 Kandidatenpaare und ergänzen bis zum Budget iterativ je einen Messpunkt. HDF5-Zeilenindizes lösen Gleichstände auf. Der Hauptvergleich verwendet $Q(S)=\min_k\lambda_{\min}(F_{k,\mathrm{eff}}(S))$ mit denselben Health-Skalen des äußeren Trainingsfolds. Bei fehlendem Nc werden der Kanal und seine Kovarianzzeile vor der Gewichtung entfernt und C/D neu ausgewählt. A und B bleiben als Referenzauswahlen gleich. Für S5 wird die historische Auswahl des jeweils passenden Sensorumfangs verwendet. Schlechte Betriebsabdeckung wird als Ergebnis ausgewiesen, ohne Flüge aus dem Nenner zu entfernen. Die gemessenen äußeren Sensorsignale, injizierten Gains, Health-Labels und virtuellen Sensoren gehen nicht in die Auswahl ein. [Messpunktbank](selection.csv) · [Quellcode](selection.py)

Der Gain wirkt multiplizierend auf die absolute Drehzahl: $Nc_\mathrm{obs}=(1+b)Nc$. Die freie und die regularisierte Inversion verwenden dasselbe exakte Messmodell, dieselbe Health-Box und dieselbe Gain-Box von ±5 %. Für die regularisierte Kontrolle wird die historische fold- und budgetabhängige Gewichtung aus Phase 5.1 wiederverwendet. J2 mit festem Gain null und J2 ohne Nc bleiben separate Kontrollen. Der unveränderte Forest ohne Nc wird zusätzlich für jede Auswahl auf denselben Zeilen aggregiert. Der Hauptversuch verwendet die historischen Gain-SD 0, 0,05, 0,1, 0,25 und 0,5 % mit sechs identischen Ziehungen je Nichtnull-Stufe. Der Zustand ohne Nc ist gegenüber diesen Gains exakt invariant und wird deshalb einmal im beobachteten Versuch ausgegeben. [Gain-Analyse](gain_accuracy.csv) · [Code der Inversion](run_phase53b.py)

Der beigefügte GTM-Formelkatalog dient als fachliche Arbeitsnotiz. Er unterscheidet den gekoppelten Gesamteffekt von lokalen thermodynamischen Ableitungen und die gemessenen Sensoren von virtuellen P30 und W25. Die Projektionsformel für den Gain ist bereits in Phase 5.1 hergeleitet. Die Auswertung nutzt foldlokale empirische DS05-Antworten und überträgt keine pyCycle-Steigungen auf DS05-Health-Skalen. Das RWTH-Original bleibt für einen direkten Quellenabgleich offen. [Herleitung Phase 5.1](../b2_mathematical_framework/MATHEMATICAL_FRAMEWORK.md) · [Physikalische Herleitung Phase 5.3a](../b2_physical_sensitivity_model/PHYSICAL_MODEL_DERIVATION.pdf)

## Unterschied gegenüber Phase 4 S5

S5 schätzt für jede Zeile eine lokale Antwort aus 512 Trainingsnachbarn, partiell bereinigt um Betriebsgrößen und Engine-Interzepte. Die lokale Kovarianz ist zeilenabhängig. Nur Zeilen mit genügend Health-Variation, Betriebspunktabdeckung, Rang und Stabilität nach Engine-Auslassung zählen. S5 addiert die Matrizen der qualifizierten Zeilen und maximiert den kleinsten Eigenwert dieser Summe. Die Auswahl beginnt beim Einzelpunkt. Bei zu wenig Support wählt ein Proxy den ganzen flugbezogenen Punktsatz. Die archivierten achtpunktigen S5-Auswahlen verwenden mit voller Sensorik in 390/390 Fällen das Informationskriterium. Ohne Nc verwenden 384/390 das Kriterium und sechs den Proxy. [S5-Archiv](PHASE4_S5_ROWS.csv) · [Historische Implementierung](../b2_ds05_multipoint_transfer/evaluate_transfer.py)

D verwendet die trainingsfoldweite Kovarianz aus inneren OOF-Fehlern und fünf W-abhängige bedingte Ridge-Antworten. Im Gain-Fall zieht es vor dem Eigenwert die gemeinsame Nuisance-Komponente ab:
$$
F_{\mathrm{eff}}(S)=\sum_{i\in S}A_i^\top A_i -
\frac{(\sum_{i\in S}A_i^\top v_i)(\sum_{i\in S}A_i^\top v_i)^\top}
{\sum_{i\in S}v_i^\top v_i}.
$$
Der zweite Term hängt von der Kombination der gewählten Punkte ab und ist allgemein nicht als Summe einzelner korrigierter Punktmatrizen darstellbar. D behandelt Antwortunsicherheit als Minimum über *die ganze Flugauswahl*. S5 verwendete Engine-Auslassungen zur punktweisen Vorqualifikation. Der Vergleich mit derselben Inversion misst die Auswirkung der unterschiedlichen Zeilenauswahl. Er trennt die einzelnen Änderungen am Selektor, etwa lokale Fits, Gainprojektion, Paarstart und hartes Supportkriterium, nicht kausal voneinander. C und D unterscheiden sich gezielt nur durch die Zahl der zur Auswahl verwendeten Antwortmatrizen. [Historische Informationsschätzung](../b2_ds05_multipoint_transfer/empirical_information.py) · [Phase-5.3b-Auswahl](selection.py)

## Primäre Ergebnisse

Alle Werte sind Fehler in Prozentpunkten (pp) der DS05-Modifikatoren. Der gepoolte und der Makro-MAE stimmen bei den gleich großen Engine-Testmengen überein. Für die freien Fits sind die sechs Gain-Ziehungen pro Flug gleich gewichtet. [MAE, RMSE, Bias und Sättigung](health_summary.csv)

| Achtpunktige Auswahl | Freier Gain 0,5 % · Flow-MAE | Flow-RMSE | J2 ohne Nc · Flow-MAE | Forest ohne Nc · Flow-MAE |
| --- | ---: | ---: | ---: | ---: |
| A · S4 | 0,4965 | 0,8938 | 0,5054 | 0,3734 |
| B · W | 0,4688 | 0,7769 | 0,4773 | 0,3840 |
| C · nominell | 0,5349 | 0,9252 | 0,5422 | 0,3994 |
| D · robust | 0,5109 | 0,8626 | 0,5239 | 0,3915 |
| Phase 4 · S5 | 0,4532 | 0,8145 | 0,4445 | 0,3695 |
| Alle 64 · Vergleich | 0,4692 | 0,8236 | 0,4766 | 0,3821 |

Die Spalte Forest ohne Nc nutzt die für fehlendes Nc festgelegte Auswahl. Die vollständige Tabelle weist den Forest auch auf den zur Gain-Inversion gehörenden Zeilen separat aus. Phase-4-S5 liefert im beobachteten Versuch den kleinsten achtpunktigen Flow-MAE innerhalb derselben Inversionsfamilie. Die einfache W-Abdeckung B liegt ebenfalls vor D. D reduziert im Vergleich zu C den Flow-MAE unter freiem Gain (0,535 → 0,511 pp), und gegenüber A sinken RMSE (0,894 → 0,863 pp), Bias (+0,064 → +0,008 pp) sowie der Anteil aktiver Health-Boxen (62,1 → 52,8 %). Der primäre MAE verschlechtert sich um 2,9 %. [Vollständiger Modellvergleich](health_summary.csv)

Die sechs gepaarten Flow-MAE-Differenzen D minus A lauten für Engines 1–6 **+0,199, −0,017, +0,170, −0,029, −0,237 und −0,001 pp**. Der Engine-Schwellenwert ist formal erfüllt, wobei der Gewinn auf Engine 6 sehr klein ist. Bei sauberer Nc-Messung mit weiterhin frei profiliertem Gain sinkt der Efficiency-MAE von 0,0980 auf 0,0942 pp. D erfüllt die Efficiency-Toleranz, verfehlt aber beide primären Flow-Vergleiche. [Engine-Kennzahlen](health_by_engine.csv) · [Vorab-Kriterien](gate_decision.json)

## Formale Information und empirischer Fehler

Bei freiem Gain ist $Q_D/Q_A$ im Median 2,81 (P25–P75: 1,81–5,38), der kleinste Eigenwert des äußeren Modells steigt im Median auf das 2,65-Fache. Q steigt in **390/390 Flügen**. Der Flow-Fehler sinkt trotzdem nur in **133/390 Flügen** (34,1 %, vorher über die sechs Gain-Ziehungen gemittelt). Die Spearman-Korrelation von log(Q-Verhältnis) mit der paarweisen Flow-Fehlerreduktion beträgt **−0,106**. Die modellbasierte lokale Flow-SD sinkt im Median von 1,713 auf 1,115 pp. Bei fehlendem Nc steigt Q auf das 2,79-Fache, der Fehler sinkt bei 132/390 Flügen (33,8 %) und die Rangkorrelation ist −0,143. [Flugpaare und Fehler](paired_flight_information_error.csv) · [Informationsvergleich](information_error_link.csv)

Gegenüber der Phase-4-Auswahl S5 liefert D bei freiem Gain einen **5,38-fachen** Median von Q, aber +0,058 pp Flow-MAE. Ohne Nc liegt der Informationsfaktor bei **2,42** und der Mehrfehler bei +0,079 pp. Die Auswahl von D verteilt die Messungen stärker im W-Raum als A, zugleich liegen 11,6 % bzw. 11,4 % der gewählten Zeilen unter der Healthy-Reference-Abdeckung oder außerhalb ihrer marginalen Spanne (Gain bzw. fehlendes Nc). Für A sind es 0 %, für S5 0,10 % bzw. 0,26 %. Das ist ein beobachteter Unterschied zwischen den ausgewählten Punkten. Eine kausale Erklärung der gesamten MAE-Differenz lässt sich daraus nicht ableiten. [Betriebsabdeckung](selection.csv)

Im primären Gain-Fall liegt der Flow-MAE von D bei **0,710 pp** für die 133 Flüge mit mindestens einem schlecht abgedeckten Messpunkt und bei **0,408 pp** für die 257 übrigen Flüge. Ohne Nc betragen die entsprechenden Werte 0,705 und 0,431 pp. Scheitert mindestens eine innere Health-Antwort an der Winkel- oder Driftprüfung, beträgt der Flow-MAE von D im Gain-Fall 0,654 pp gegenüber 0,404 pp bei durchgehend stabiler Antwort. Das untere Q-Quartil innerhalb von D enthält hier sogar kleinere Fehler als die übrigen Flüge (0,430 gegenüber 0,538 pp). Die Gruppierungen beschreiben Zusammenhänge und wurden nicht als Auswahl- oder Freigaberegel verwendet. [Diagnostik nach Information, Abdeckung und Stabilität](support_diagnostics.csv)

![Formale Information und gepaarter Flow-Fehler](figures/information_vs_flow_error.png)

## Was Auswahl und was Regularisierung bewirken

Die Differenzen stammen aus zwei getrennten Eingriffen. Für Effekte der Auswahl wird die Inversion festgehalten. Für Effekte der Regularisierung werden dieselben Zeilen und dasselbe exakte Offsetmodell verwendet. [Vollständiger faktorieller Vergleich](regularization_factorial.csv)

| Gain-SD | A frei | D frei | A regularisiert | D regularisiert |
| --- | ---: | ---: | ---: | ---: |
| 0 % | 0,4966 | 0,5110 | 0,0813 | 0,1154 |
| 0,5 % | 0,4965 | 0,5109 | 0,9810 | 0,9826 |

Bei sauberer Messung stammt die große Fehlerreduktion auf denselben Zeilen aus der Gain-Regularisierung (A −0,415 pp, D −0,396 pp). Bei 0,5 % SD erhöht dieselbe Regularisierung den Flow-MAE um +0,484 bzw. +0,472 pp. Der zusätzliche Auswahleffekt D−A fällt bei der freien Inversion auf **+0,014 pp**, bei der regularisierten auf **+0,002 pp**. Das Offset-MAE beträgt bei 0,5 % SD frei 0,108 pp (A) und 0,109 pp (D) und steigt in beiden regularisierten Fällen auf etwa 0,296 pp. Die Eskalation bei starker Störung gehört zur vorgegebenen Gain-Strafe, während der kleinere Unterschied zwischen A und D der Zeilenauswahl zugeordnet werden kann. [Gain-Schätzung](gain_accuracy.csv)

![Flow-MAE nach Gain, Auswahl und Regularisierung](figures/flow_robustness_and_baselines.png)

## Sensitivitätskontrollen

Die korrelierten Störszenarien verwenden dieselben Flüge, fixierten Zeilen und marginalen Standardabweichungen wie die synthetischen unabhängigen Szenarien. Der zusätzliche Fehler hat je Messpunkt die halbe SD der inneren OOF-Arbeitskovarianz. Im korrelierten Fall gilt die Compound-Symmetry-Struktur $K=(1-\rho)I+\rho\,\mathbf 1\mathbf 1^\top$ mit $\rho=0{,}5$. Eine gemeinsame Zufallsrealisierung pro Flug wird für den gesamten 64-Punkte-Pool erzeugt und auf alle vorab festgelegten Auswahlen angewendet. Festes Gewicht lässt die ursprüngliche Inversion unverändert. Matched GLS berücksichtigt die injizierte Korrelation nur in der Gewichtung, bei unveränderten Zeilen. Die ursprünglichen Simulator- und Modellabweichungen bleiben in beiden Fällen vorhanden. Daher ist das ein Stressversuch und keine aus realen Sensorfehlern geschätzte Zeitkovarianz. [Stresstabellen](temporal_stress.csv)

Für die Antwortunsicherheit wird jede feste Auswahl mit den fünf alternativen Health-Steilheiten erneut invertiert. Äußerer Referenzzustand, Gain am Zentrum, Arbeitskovarianz und Trainingsgrenzen bleiben fix. Beim freien Gain ändert sich mit der Health-Steilheit auch der entsprechende bilineare Sensoranteil. Dieser Test variiert gezielt die gelernten Steigungen. Er bildet keine vollständige Modellfehlerverteilung ab. [Antwortunsicherheit](response_uncertainty.csv)

| Fall · acht Messpunkte | A beobachtet | D beobachtet | A korreliert und GLS | D korreliert und GLS | S5 korreliert und GLS |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gain frei, 0,5 % SD | 0,497 | 0,511 | 0,578 | 0,493 | 0,655 |
| Nc fehlt | 0,505 | 0,524 | 0,601 | 0,508 | 0,490 |

Im kontrollierten Gain-Stressvergleich sinkt der Flow-MAE für D auf festen Zeilen von 0,545 pp (korrelierte Störung und altes Gewicht) auf 0,493 pp (dieselbe Störung und GLS). Für A sinkt er von 0,619 auf 0,578 pp. D liegt damit im **synthetischen korrelierten Szenario** vor A. Ohne Nc liegt S5 mit 0,490 pp weiter vor D. Die Tabelle zum Vergleich „iid“ nutzt dieselbe marginale Fehlerstärke. Positiv korrelierte Rauschanteile können in diesem Modell bei festgehaltener marginaler Streuung Differenzrichtungen weniger verrauschen. Die GLS-Ergebnisse begründen daher keinen empirischen Vorteil bei realer, unbekannter Korrelation. Der Nc-freie Stressfall verwendet je Flug eine vollständige gemeinsame Ziehung bei Seed 0. [Gepaarte Stressvarianten](temporal_stress.csv)

Bei freiem Gain und 0,5 % SD beträgt der Mittelwert des flugweisen **schlechtesten** absoluten Flow-Fehlers über die fünf Steilheiten 1,004 pp für A und 1,000 pp für D. Die mediane Spanne zwischen bestem und schlechtestem inneren Ergebnis wächst von 0,515 auf 0,550 pp. Ohne Nc sinken diese Größen von 1,013 auf 0,996 pp bzw. von 0,524 auf 0,512 pp. Die formale Robustheit des kleinsten Eigenwerts ist deutlich größer als diese empirische Änderung. [Unsicherheit der Health-Antwort](response_uncertainty.csv)

## Starke Degradation, Trennbarkeit und Reichweite

Bei den zehn starken Flow-Fällen (Istwert ≤ −0,04) verbessert D mit freiem Gain gegenüber A den Flow-MAE auf Engine 5 von **2,418 auf 1,760 pp** (sechs Flüge) und auf Engine 6 von **4,468 auf 4,202 pp** (vier Flüge). Der Bias bleibt dort für beide Engines positiv. Ohne Nc liefert D ebenfalls kleinere Fehlschätzungen als A innerhalb derselben Inversion. Das bietet einen Grund, starke Fälle separat zu bewerten, auch wenn der Flight-Makro-MAE von D schlechter ausfällt. [Starke Fälle je Engine](health_by_engine.csv)

Auf den 689 historischen Flow-Kontrasten sinkt der Differenz-MAE bei 0,5 % Gain-SD von 1,355 pp (A) auf 1,128 pp (D). Die Zahl korrekt geschätzter Richtungen sinkt zugleich von durchschnittlich 508 auf 478. Auf den 26 schwierigen Paaren aus Engines 1–4 steigt die Richtungszahl von 8 auf 14, während der Differenz-MAE von 1,170 auf 1,341 pp steigt. S5 trifft auf den schwierigen Paaren im Mittel 18 Richtungen bei 1,124 pp. Unter fehlendem Nc verbessert D gegenüber A den Differenz-MAE über alle Flow-Paare (1,383 → 1,136 pp), trifft aber bei den 26 schwierigen Fällen weiterhin nur 14 Richtungen. Richtungstreffer und Fehlerbetrag beurteilen unterschiedliche Eigenschaften. [Kontraste je Seed](flow_contrasts_by_seed.csv)

Die sechs zurückgehaltenen Engines stammen aus einer simulierten Development-Population. Der W-unterstützte Kontrastvergleich nutzt Differenzen eigenständiger Flugschätzungen. Mindestens einige historische Kontrastpaare teilen Flüge, und starke Flow-Degradation umfasst zehn Flüge. Die Korrelationen sind deskriptiv. Arbeitskovarianz, Rang und kleinster Eigenwert begründen keine global identifizierten DS05-Komponentenparameter. Die offiziellen DS05-Testdaten wurden nicht geöffnet. Es wurde kein neuronales Modell trainiert.

## Entscheidung für den nächsten Forschungsblock

**No-go für weitere Optimierung dieses Selektors als Hauptbeitrag der Arbeit.** Das Ergebnis spricht für einen Wechsel zur **Modellierung der physikalisch relevanten Vorhersagefehler**. Ein kompakter nächster Pilot könnte einen messbaren, betriebspunktabhängigen Residualterm für die Temperatur-, Druck- und Drehzahlkanäle entwickeln und seine Unsicherheit aus inneren OOF-Flügen kalibrieren. Der physikalische Rahmen begründet, welche Residuen bei Druckverhältnisänderung, Wellenabgleich und Nc-Gain gemeinsam plausibel sind. Die geschätzten Kovarianzen und die Profilierung sollen innerhalb derselben LOEO-Folds auf Trennbarkeit und empirische Fehler der inversen Schätzung geprüft werden. Der Forest ohne Nc und dasselbe Modell ohne physikalische Fehlerstruktur bleiben Kontrollen. Priorität haben der starke Flow-Bias und die Stabilität über Engines und Betriebspunkte. Weitere Architektur- oder Selektorvarianten sind erst nach einem belegten Fehlergewinn sinnvoll.

Der Lauf enthält **322.920 endliche Flugprognosen**, 4.680 Messpunktpläne und 30 innere Splits. Es wurden insgesamt 60.060 historische Schätzungen auf S4 und 64 Punkten abgeglichen. Der größte native Unterschied beträgt 1,64×10⁻⁸. Die exakten Profile wurden an 24 unabhängigen beschränkten Mehrstart-Vergleichen geprüft. Das Codeaudit bestätigt die Paarstartregel und das Whitening der flugweisen Korrelation. [Numerischer Audit](verification.json)
