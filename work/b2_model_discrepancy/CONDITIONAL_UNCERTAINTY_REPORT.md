# Phase 5.4a · Bedingte und physikalisch gruppierte Fehlerkovarianz

**Die physikalisch gruppierte Variante C verschlechtert die Flow-Schätzung.** Die einfache volle, W-bedingte Kovarianz B verbessert Flow-MAE in mehreren Fällen geringfügig, bleibt bei freiem Gain und bei fehlendem Nc aber hinter dem Forest ohne Nc. Die Referenz, die Ridge-Health-Antwort, Gain-Gleichung, Parametergrenzen und Messpunkte sind für A, B und C fest. [Inferenzmodelle](MODEL_DISCREPANCY_FRAMEWORK.md) · [Makrokennzahlen](results/health_macro.csv)

## Gleiche Messpunkte und verschiedene Nc-Zustände

Alle Fehler in der Tabelle sind Health-Modifikator-Prozentpunkte. Die Werte sind über die sechs Engines gemittelt. Bei Störung werden die sechs historischen Gain-Ziehungen eines Flugs gleich gewichtet.

| S4/64 | Nc-Zustand und Inversion | A konstant | B bedingt, voll | C bedingt, gruppiert | Forest-Vergleich |
| --- | --- | ---: | ---: | ---: | --- |
| 8 | Sauber, Gain null | 0,062 | **0,058** | 0,102 | R 0,135 |
| 8 | Gain frei, 0,5 % SD | 0,497 | 0,484 | 0,537 | R 0,418 · R ohne Nc **0,373** |
| 8 | Nc fehlt | 0,505 | 0,492 | 0,537 | R ohne Nc **0,373** |
| 64 | Sauber, Gain null | 0,061 | **0,058** | 0,088 | R 0,157 |
| 64 | Gain frei, 0,5 % SD | 0,469 | 0,459 | 0,554 | R 0,402 · R ohne Nc **0,382** |
| 64 | Nc fehlt | 0,477 | 0,466 | 0,559 | R ohne Nc **0,382** |

Bei acht Punkten verbessert B den Flow-MAE im primären Gain- und im fehlenden Nc-Fall jeweils um rund **2,6 %** gegenüber A und in **sechs von sechs Engines**. Bei freiem Gain beträgt der Makro-RMSE für Flow A/B/C **0,821/0,807/0,898 pp**, der Bias **+0,064/+0,075/+0,089 pp**. Die entsprechenden Efficiency-MAE sind **0,098/0,095/0,105 pp**. C gewinnt gegenüber A in beiden primären Fällen nur bei Engine 4. In der sauberen J2-Auswertung überschreitet C die 5-%-Toleranz für Flow bei beiden Budgets. [MAE, RMSE und Bias aller Engines und Szenarien](results/health_by_engine.csv)

| Acht Punkte, primärer Fall | Engine | A | B | C |
| --- | ---: | ---: | ---: | ---: |
| Freier Gain, 0,5 % SD | 5 · 6 starke Flüge | 2,418 | 2,447 | 2,932 |
| Freier Gain, 0,5 % SD | 6 · 4 starke Flüge | 4,468 | 4,431 | 4,594 |
| Nc fehlt | 5 · 6 starke Flüge | 2,493 | 2,527 | 2,963 |
| Nc fehlt | 6 · 4 starke Flüge | 4,513 | 4,481 | 4,613 |

Die gepoolten zehn stark degradierten Fälle haben ungleiche Fallzahlen je Engine. Die primäre Entscheidung nutzt den Mittelwert der beiden Engine-MAE. Bei C steigt dieser im Gain-Fall von **3,443 auf 3,763 pp**, ohne Nc von **3,503 auf 3,788 pp**. Der kleine durchschnittliche B-Vorteil bleibt in den starken Fällen fast neutral und ist kein Grund, den Forest zu ersetzen. [Gepaarte Unterschiede nach Engine und Schwere](results/paired_by_engine.csv)

![Flow-MAE bei persistentem Gain, sauberer Sensorik und fehlendem Nc](figures/flow_mae_messregime.png)

## Physikalische Gruppen und statistische Fehler

Die OOF-Fehlerkorrelation liegt im Median bei **0,939 innerhalb** der vorgeschlagenen Gruppen und **0,872 zwischen** den Gruppen. Die mediane mittlere Korrelation der Verdichtergruppe beträgt 0,942 (Spanne über innere Splits 0,914–0,977). Die entsprechenden Werte für Eintritt/LP-System liegen bei 0,684 (0,596–0,781) und für die Wellen-/Verbrennungs-/Turbinenkanäle bei 0,856 (0,827–0,942). Gemeinsame Fehler quer über die Gruppen sind also substanziell. Das Blockmuster in C lässt die globale Kopplung bestehen und beschneidet den regimeabhängigen Teil. Die Antwort der inversen Schätzung zeigt, dass diese konkrete Annahme für Flow ungünstig ist. Allein aus den Korrelationen lässt sich keine physikalische Ursache zuordnen. [Sensorpaarweise Korrelationen](results/sensor_correlations.csv)

Auf den 30 strikt inneren Validierungs-Engines verbessert B den mittleren marginalen Gauß-Log-Score von A (kleiner ist besser) in **26/30** Splits, C in **0/30**. Die mittleren Scores A/B/C betragen **7,236/7,064/9,387** ohne gemeinsame additive Konstante. Das ist eine Vorwärtsdiagnose der Arbeitskovarianz bei bekannten Ist-Health-Werten. Die Zeilen innerhalb eines Flugs sind abhängig. [Innere Kovarianzvalidierung](results/inner_covariance_scores.csv)

![Fehlerkorrelationen und deren Stabilität über innere Splits](figures/innere_fehlerkorrelationen.png)

Bei Budget acht liegen alle ausgewählten Messpunkte innerhalb beider verwendeten W-Abdeckungsregeln. Bei 64 Punkten bleiben 97,6 % aller Zeilen im Kovarianz-Support und 95,5 % im Healthy-Support. Eine vollständig abgedeckte 64-Punkte-Auswahl ist für 230 bzw. 191 der 390 Flüge verfügbar. Der Rückfall auf A arbeitet punktweise. Unterschiede bei Budget acht können in diesem Versuch also auch innerhalb der ausgewiesenen Betriebsabdeckung auftreten. [Abdeckung](results/coverage_performance.csv)

## Flugkorrelation und Mittelwertkorrektur

Die unabhängige Punktgewichtung ist der Hauptvergleich. Eine zusätzliche, ausschließlich aus inneren OOF-Flügen geschätzte austauschbare Gewichtung senkt den Flow-MAE von A mit freiem Gain bei 64 Punkten **0,469 → 0,402 pp** und bei fehlendem Nc **0,477 → 0,411 pp**. Bei acht Punkten ist der Effekt klein und bei fehlendem Nc leicht negativ. Im sauberen 64-Punkte-J2-Fall steigt der Flow-MAE von A **0,061 → 0,107 pp**. Das zeigt, wie stark die Wirksamkeit einer Arbeitskovarianz vom Gain-Regime und vom Messbudget abhängt. Bei den primären Störungen bleibt R ohne Nc vorn. [Geschätzte Flugkorrelation](results/temporal_parameters.csv)

Die W-lineare, auf die diagnostischen Richtungen begrenzte Mittelwertkorrektur D besteht die innere Validierung in **0/6 Folds**. Die relative Änderung beim approximierten Flow-MAE beträgt je äußerem Fold zwischen rund −0,35 % und +0,29 % Verbesserung. Das standardisierte Sensor-MSE verschlechtert sich in allen Folds. Die Inversion mit D wurde folglich in keinem äußeren Fold freigegeben. Diese Entscheidung wurde ohne die äußeren Health-Werte getroffen. [Mittelwert-Gate](results/mean_gate.csv)

## Information, Grenzen und Gain

Der kleinste Health-Eigenwert von C im Vergleich zu A beträgt bei acht Punkten im Median **0,828** bei freiem Gain und **0,843** ohne Nc. B bleibt mit **0,994** bzw. **0,991** näher an A. Bei C und freiem Gain sinkt der Flow-Fehler allerdings nur in 20,3 % der Flüge. Die Korrelation der logarithmischen Informationsänderung mit der Fehlerreduktion beträgt **−0,049**. Alle lokalen Health-Designs bleiben numerisch von Rang zwei. Die Health-Box ist in C bei freiem Gain in **67,2 %** der Fälle aktiv, gegenüber **62,1 %** in A. Die verwendeten Arbeitskovarianzen und die feste Mean-Policy ergänzen keine freien Flugparameter. Der formale Informationsverlust ist hier ein Verlust in der Arbeitsmetrik, kein Nachweis struktureller Nichtidentifizierbarkeit. [Information je Flug](results/information.csv) · [Informationsbezug](results/information_error_link.csv) · [Gain-Schätzung](results/gain_metrics.csv)

Der Gain-MAE liegt in diesem Fall bei **0,108 pp** (A), **0,105 pp** (B) und **0,117 pp** (C). Die Gain-Schätzung wurde separat bewertet, weil eine gute Schätzung des gemeinsamen Drehzahlfehlers auch mit einem erheblichen Fehler in der schwachen Health-Richtung vereinbar bleibt. [Gain-MAE, RMSE und Bias](results/gain_metrics.csv)
