# Vorgeschlagene Ergänzung des mathematischen Formelkatalogs

Die IDs beziehen sich auf die [Herleitung Phase 5.6a](DIAGNOSTIC_RELIABILITY_DERIVATIONS.pdf). Die zentralen Katalogdateien bleiben der späteren Integration vorbehalten.

| ID | Gleichung oder Beziehung | Einordnung und Herkunft |
| --- | --- | --- |
| T1 | Kalibriertes Schur-Komplement und Gain-/Sensor-Operatoren | B2-Herleitung auf Basis der lokalen Normalgleichungen und [Phase 5.5a](../b2_calibration_aware_diagnosis/CALIBRATION_INFORMATION_FRAMEWORK.md). |
| T2 | Lokale Health-Fehlerfortpflanzung | B2-Linearisierung am geschätzten Zustand. Box-Effekte und Diskrepanz liegen außerhalb der Linearisation. |
| T3 | Lokale Arbeitskovarianz als inverses Schur-Komplement | B2-Herleitung unter unabhängiger Kalibrierstörung und Arbeitskovarianz der aufgehellten Sensoren. Identität numerisch pro Flug und Ziehung geprüft. |
| M1 | Absolutfehler in Modifikator-Prozentpunkten | Etablierte Fehlerdefinition mit projektspezifischer Wahl der Einheit. |
| A1 | Analytische nominale 90-%-Halbbreite | Modellannahme eines lokal zentrierten gaußschen Fehlers. Für die verwendete Arbeitskovarianz ist dies eine formale Breite. |
| M2 | Quantil-Check-Loss | Etablierte Quantilregression nach Koenker und Bassett. [DOI](https://doi.org/10.2307/1913643) |
| V1 | Multiplikative Halbbreitenkalibrierung pro Ziel und Budget | Vorgeschlagenes Verfahren mit einem getrennten Kalibriertriebwerk. Der geordnete Quotient ist eine empirische Skalierung. [Methodischer Bezug](https://arxiv.org/abs/1905.03222) |
| M3 | Empirische Abdeckung und mittlere Breite | Etablierte Stichprobenzusammenfassungen. Der retrospektive Vergleich bei gemeinsamer Abdeckung ist eine B2-Auswertungsentscheidung. |
| G1 | Mindestfehler durch Distanz eines Istwerts zur Health-Box | Etablierte Geometrie, hier auf beschränkte J2-Schätzung angewendet. Der Health-Istwert wird ausschließlich rückblickend verwendet. |
| V2 | Selektives Risiko als MAE der Beobachtungen mit den kleinsten Halbbreiten | Vorgeschlagene Regressionsevaluation mit Ranggleichstandsbehandlung. [Methodischer Bezug](https://arxiv.org/abs/1705.08500) |

Die empirischen Beobachtungen sind im [Ergebnisbericht](RELIABILITY_RESULTS_REPORT.md) und in den [Entscheidungstabellen](results/decision_gates.csv) ausgewiesen. Modell- und Kalibrierungsentscheidungen ändern weder die Zahl unabhängiger Sensorbeobachtungen noch die strukturelle Identifizierbarkeit.
