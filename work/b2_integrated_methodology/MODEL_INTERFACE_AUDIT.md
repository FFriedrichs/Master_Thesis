# Welche Bausteine sind übertragbar?

Gelesene Stände sind [main](https://github.com/FFriedrichs/Master_Thesis/tree/84cd5a9ce54698a9eacc8f40095e75d9427a8e1f), [AI 5.6a](https://github.com/FFriedrichs/Master_Thesis/tree/550aac4af0c10bc209ef4021f162beb6aa31591b/work/b2_ai_diagnostic_reliability) und [Physics 6.2b](https://github.com/FFriedrichs/Master_Thesis/tree/4a4dab2e532192140eec34f6e8e1c4f2e3990f5d). Die historischen AI-Verzeichnisse bis 5.5b stimmen auf main und der Physikbasis überein. 5.6a wurde über Git-Objekte gelesen. Kein Merge oder Cherry-Pick. Gemeinsame Definitionen stehen in [Projektkontext §§14–28](../../PROJECT_CONTEXT.md) und [Formelkatalog G01–D02](../../MATHEMATICAL_FORMULA_CATALOG.md).

## Bestandsaufnahme und Auswahl

Zahlen dieser Tabelle sind archivierte Beobachtungen. Jeder Zahlenvergleich gilt im damaligen Protokoll.

| Arbeit | Befund | Übernahme und Ausschluss |
|---|---|---|
| [Trennbarkeit 5.1](../b2_mathematical_framework/OFFSET_AWARE_INVERSE_REPORT.md) | Bei acht S4-Punkten bleiben nach freier Gain-Projektion median 1,7 % der schwächsten Information. | Exakte Multiplikation von absolutem Nc, [beschränkte Profilierung](../b2_mathematical_framework/profile_inverse.py) und Schur-Matrix übernehmen. Der unbekannte Gain ist keine additive konstante Drehzahl. |
| [Strukturierter Vorwärtsansatz 5.2](../b2_structured_forward_pilot/STRUCTURED_FORWARD_PILOT_REPORT.md) | Trotz kleinerem Sensor-RMSE steigt sauberer Flow-MAE bei acht Punkten von 0,062 auf 0,077 Modifier-pp. | Die explizite Health-Antwort und der externe Gain bleiben nützlich. Weder Netz noch Umschaltregel ersetzen J2. |
| [Auswahl 5.3b](../b2_bias_robust_selection/PHASE53B_REPORT.md) | D erhöht die formale Information auf das 2,81-Fache, Flow-MAE bei freiem Gain steigt von 0,497 auf 0,511 pp. | Information und Schätzfehler getrennt prüfen. Keine adaptive Auswahl D. S4/64 nur im DS05-Vergleich. |
| [Fehlerprojektion 5.4a](../b2_model_discrepancy/DIAGNOSTIC_ERROR_PROJECTION_REPORT.md) | Median 3,65 % der Fehlerenergie im schwachen Modus. Signierte Projektion und Flow-Fehler korrelieren mit ρ = 0,813. | Projektion und Boxdiagnostik übernehmen. Gruppierte Kovarianz C (0,537 pp) und Korrektur D ausscheiden. Die ungruppierte Variante B bleibt historischer Vergleich. |
| [Kalibrierinformation 5.5a](../b2_calibration_aware_diagnosis/CALIBRATION_INFORMATION_FRAMEWORK.md) | Bei 0,5 % Gain-SD und 0,01 % Kalibrier-SD erreicht J2 0,07354/0,07608 pp Flow-MAE für 8/64 Punkte. | [Profil, Präzision und Fehleroperator](../b2_calibration_aware_diagnosis/calibration.py) in dieselben skalierten Normalgleichungen übertragen. Weder Arbeitskovarianz noch Ergebniswerte übertragen. |
| [Loss 5.5b](../b2_diagnostic_weighted_learning/PHASE55B_REPORT.md) | Flow-MAE bei acht Punkten steigt von 0,06890 auf 0,07425 pp. | Keine Gewichtung D01/D02, kein Training. Das archivierte Sensor-Loss-Netz bleibt ein relevanter Flow-Vergleich. |
| [Zuverlässigkeit 5.6a](https://github.com/FFriedrichs/Master_Thesis/blob/550aac4af0c10bc209ef4021f162beb6aa31591b/work/b2_ai_diagnostic_reliability/RELIABILITY_RESULTS_REPORT.md) | Nur Flow bei acht Punkten erfüllt alle Kriterien. 95,8 % Abdeckung bei 8,1 % geringerer Breite. | T1–T3 als lokale Identitäten. Keine allgemeine Quantilkorrektur, keine Deckungsgarantie, keine zweite unabhängige Health-Beobachtung. |
| [pyCycle-Betriebspunkte](../b2_operating_identifiability/OPERATING_IDENTIFIABILITY_REPORT.md) und [Rauschen](../b2_noise_identifiability/NOISE_IDENTIFIABILITY_REPORT.md) | Rang zwei an neun Punkten, erhebliche Abhängigkeit von Nc. | Portdefinitionen und Sensitivitätsprüfung übernehmen. Historische Sekanten bei fester T4 werden nicht für die Diagnose bei festem Fn verwendet. |
| [Gleichgewicht 5.3a](../b2_physical_sensitivity_model/SENSITIVITY_VERIFICATION_REPORT.md) und [6.1](../b2_constant_thrust_physics/CONSTANT_THRUST_RESULTS_REPORT.md) | Gemeinsamer Faktorverlust 1 % kostet unter gleichem Schub 0,276–0,826 % Brennstoff. | Off-Design-Matching, FAR-Balance, implizite Totale, physikalische Prüfungen. Freie T4 beim Schubabgleich. |
| [Grenze 6.2a](../b2_thermal_operating_envelope/OPERATING_ENVELOPE_REPORT.md) | 45 positive, vier aktive, 32 unerfüllbare Anforderungen. | Getrennte Lastgleichungen, Ast und Nullbänder. Kein allgemeines Materiallimit. |
| [Fehler 6.2b](../b2_operating_margin_uncertainty/HYPOTHESIS_TEST_RESULTS.md) | Fünf offene Entscheidungen unter 1080 Fällen. Kleine Tangentialeffekte. | Geprüfte Zentren, feste Ziele, FD-Endpunkte, nichtlineare Wahrheit und Folgenableitungen. Keine Übernahme der Vierpunktverteilung. |

## Sensorgrenze im HBTF

Die Totale entsteht durch erneute [Fn-Rechnung](sensors.py) mit PC = 1, Fn_max gleich eingefrorenem Bedarf und gemeinsamem Abgleich aller übrigen Zustände. Die [Portliste](../b2_physics_feasibility/run_hpc_sensitivity.py) legt die Reihenfolge fest. Alle sieben Kanäle sind idealisierte Modellausgänge.

| Kanal | Port im untersuchten Off-Design-Punkt | Einheit und Bedeutung |
|---|---|---|
| T24 | lpc.Fl_O:tot:T | °R, LPC-Austritt vor dem Kanal zum HPC |
| T30 | hpc.Fl_O:tot:T | °R, HPC-Austritt |
| T48 | hpt.Fl_O:tot:T | °R, HPT-Austritt |
| P24 | lpc.Fl_O:tot:P | psia, Totaldruck |
| Ps30 | hpc.Fl_O:stat:P | psia, statischer Druck. Ps30/P24 ist kein Totaldruckverhältnis. |
| Nc | balance.hp_Nmech | rpm, mechanische HP-Drehzahl, keine korrigierte Kennfelddrehzahl |
| Wf | burner.Wfuel | lbm/s, Zusatzkanal bei angenommener unabhängiger Messung. Faktor 0,45359237 für die Folge in kg/s. |

Wf als Messung und Verbrauch als Folge teilen eine Modellgröße. Der Zusatzversuch ist keine unabhängige Validierung des Verbrauchs. Der Schubbedarf ist eine vorgegebene Last. Entnahmen, Design, Hardware, ISA und CEA Jet-A(g) bleiben unverändert. Kein interner Wirkungsgrad, keine Verdichterarbeit, kein Kennfeldfaktor und keine Reserve wird als Sensor verwendet.

## Paralleler DS05-Weg, ausschließlich als Methodenabbildung

1. Im vorhandenen Development-Protokoll sechs äußere Engine-Holdouts, 390 ausgewählte Flüge, 65 je Engine, S4 mit acht bzw. alle 64 Punkte. W enthält Höhe, Mach, TRA, T2. Die 14 X_s-Kanäle sind die Messbasis. A gruppiert Engine und Zyklus. Die Zielspalten T_dev 4 und 5 sind Trainingslabels bzw. Auswertungswahrheit. Keine virtuellen X_v, RUL oder gehaltenen Labels im Inversen.
2. Historische [J2-Definition](../b2_joint_inverse_pilot/JOINT_INVERSE_PILOT_REPORT.md) mit KNN-Referenz der ersten zehn Zyklen, 15 Nachbarn, Ridge mit Alpha 1 und W-, W-Quadrat-, W-Paar-, Health- und W×Health-Termen. Bei festem W ergibt sich eine affine Health-Antwort. Die Referenz wird für die Verstärkung des absoluten Nc berücksichtigt. Ein gemeinsames Health-Paar und ein Gain gelten pro Flug. Für den Schur-Schritt die Zeilen zuerst stapeln.
3. [Trainingsgrenzen und Skalen](../b2_calibration_aware_diagnosis/results/fold_configuration.csv) sind foldlokal. Für Engine 1 betragen die Trainings-SD etwa 0,004899 und 0,010928. Die Arbeitskovarianz A beruht auf inneren, enginegetrennten Vorwärtsfehlern. Externe Gain-Messung nur im Szenario, in dem sie verfügbar ist. [Gates](../b2_calibration_aware_diagnosis/results/empirical_precision_gates.csv) und [5.6a-Vergleich](https://github.com/FFriedrichs/Master_Thesis/blob/550aac4af0c10bc209ef4021f162beb6aa31591b/work/b2_ai_diagnostic_reliability/results/decision_gates.csv) bleiben historische Development-Ergebnisse.
4. Eine quantitative Übertragung würde korrespondierende Kennfeldparameter samt Referenz, Vorzeichen und Skalierung, abgestimmte Messstationen und Einheiten, Geometrie, Entnahmen, Schub- und Reglerbedingungen sowie ein gemeinsam abgedecktes Betriebsgebiet erfordern. Dann wären eine lokal ranggeprüfte Transformation samt Unsicherheit und unabhängige Vergleiche der Sensorantwort, der Lastableitungen und der absoluten Folgen an zurückgehaltenen Paaren nötig. TRA allein spezifiziert keinen identischen Fn. Gemeinsame Namen belegen keine solche Transformation.

Der DS05-Weg endet hier bei der Diagnose. Es wurden weder Development-Flüge erneut geschätzt noch offizielle Testdaten geöffnet oder DS05-Energiegrößen berechnet.
