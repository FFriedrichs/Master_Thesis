# Numerische Prüfung · 6.3a

**Ergebnis.** Alle 42 Schätzungen und die 84 zugehörigen HBTF-Endzustände sind verifiziert. Dazu kommen drei erneut gerechnete Bezugszustände. Ein abgelehnter Erstversuch bleibt im Roharchiv. Die lokale Modellgüte und die Richtigkeit der Diagnose sind eigene Fragen. [Maschinenlesbarer Prüfbericht](results/verification.json) · [Ausführung](AUSFUEHRUNG.md)

## 1 · Unabhängigkeit der Messdaten

Die drei verdeckten Simulationszustände stammen aus den archivierten 6.2b-Fällen START_edge_023, STEIG_MITTEL_edge_023 und STEIG_TEILLAST_control_023. Geprüft werden tatsächliches Faktorenpaar, positive Zulässigkeit, gleiche Kennfeldzelle, Fallnummer, Fn-Modus und exaktes Soll. Die Sensorwerte kommen aus dem nichtlinearen Zustandsarchiv. Die synthetische Vierpunktverteilung aus 6.2b wird nicht verwendet.

[prepare.py](prepare.py) erzeugt Messungen in der eingefrorenen Reihenfolge. [inverse.py](inverse.py) nimmt nur den Referenzvektor, die skalierte Sensorantwort, die Beobachtung und gegebenenfalls das unabhängige Kalibriersignal entgegen. Wahrheitswerte in der Beobachtungstabelle dienen dem Audit. Der Solver startet bei Null in den skalierten Koordinaten. Beide Methoden erhalten denselben Vektor. Die siebte Komponente wird nur im getrennten Wf-Vergleich angefügt. Der Mittelwert der antithetischen Messungen ergibt kanalweise das unverrauschte Signal mit dem injizierten Gain.

## 2 · Abgleich der Ableitungen

[sensors.py](sensors.py) stellt die drei mit Fn_max geführten Referenzen erneut her. Übereinstimmung mit den archivierten Zustandsgrößen bei relativer Toleranz 2·10⁻⁸ und absoluter Toleranz 10⁻⁶ in nativen Einheiten. Die Ableitungen des Nettoschubs verschwinden bis auf höchstens 1,14·10⁻¹³ lbf je Faktoreinheit. T4- und Wf-Ableitungen stimmen nach Vorzeichen- und Einheitenumrechnung mit 6.2b überein. OpenMDAO meldet die Behandlung der nichtlinear gekoppelten Gruppen als atomare Einheiten für die Relevanzanalyse.

Alle 42 Einträge der [konstanten Schubantwort](results/derivatives.csv) bestehen die protokollierten Prüfungen. Die größten mit dem jeweiligen Kanalwert normierten Unterschiede betragen 9,313·10⁻⁷ zwischen Totaler und kleiner zentraler Sekante, 1,109·10⁻⁶ zwischen den Schrittweiten und 2,918·10⁻⁴ zwischen linker und rechter Sekante, jeweils aufgerundet. Die Endpunkte wurden in 6.2b mit identischem Sollschub separat gelöst. Der Elterncheck prüft auch die damaligen Rang-, Differenzen- und Astbedingungen. Die lokale Freigabe erfasst die drei Zentren und gilt nicht automatisch für die gesamte Schätzbox.

## 3 · Schätzung und Information

- Analytischer Residual-Jacobian für beschränkte kleinste Quadrate in SciPy. Gegenrechnung mit dem [historischen Gain-Profil](../b2_mathematical_framework/profile_inverse.py). Bei fixem Gain wird die zweidimensionale Box über innere Lösung und Randflächen minimiert. Nach dem Raster mit 41 Stützstellen folgen 34 Intervallverfeinerungen. Der lineare Gain-Term wird wie in 5.5a um Präzision mal Ablesung verschoben. Die vollständigen Zielfunktionen beider Ergebnisse differieren um höchstens 1,30·10⁻¹⁰. Das ist eine unabhängige numerische Kontrolle ohne globales Optimalitätszertifikat.
- [verify_pilot.py](verify_pilot.py) rekonstruiert den Zielfunktionswert aus der absoluten Sensorprognose. Es prüft die Nc-Verstärkung der Messungen, die Paarung, den Bias und die Freiheitsgrade des Versuchs. Die acht aktiven Boxgrenzen betreffen ausschließlich den Durchsatz in den freien gestörten Randfällen bei beiden Kanalsätzen.
- Die zwölf [Referenzmatrizen](results/information.csv) und die Matrizen am Fit haben Rang zwei und getrennte Eigenwerte. Die direkt eliminierte Information wird gegen das augmentierte projizierte Design geprüft. Die Operator-Kovarianz unter der Modellannahme stimmt mit der Lösung des Informationssystems überein. Die spektrale Zerlegung wird gegen das quadratische Funktional geprüft. Analytische Kontrollen decken einen vollständig verdeckten Faktor bei freiem Gain, die wiederhergestellte Identifikation durch Kalibrierung und einen mehrfachen Eigenwert ab. Ein singulärer Test gibt keinen endlichen Fehleroperator zurück.

## 4 · Nichtlineare Nachrechnung

Die SHA-256-Prüfsumme der gesamten Schätztabelle verbindet die Modellprobleme mit den vorher fixierten Fits. [downstream.py](downstream.py) nutzt die Initialisierung aus 6.2b. Interpolation dient ausschließlich dem Startvektor. Auch bei null äußeren Schritten bleiben die physikalischen und numerischen Prüfungen aktiv. Beim ersten Fn-Versuch für START_7_plus_stress erreichte die OD_part_pwr-Residualnorm 1,3982·10⁻⁶. Die Wiederholung vom Zentrum bestand die ursprünglichen Kriterien. [Rohversuche](raw/engine_START.csv)

| Größter Betrag akzeptierter Zustände | Wert | Schranke |
|---|---:|---:|
| Residualnorm | 9,602·10⁻⁷ | ≤ 10⁻⁶ |
| Relativer Sollschubfehler | 4,126·10⁻¹⁰ | ≤ 10⁻⁷ |
| Temperaturabgleich | 7,571·10⁻⁷ °R | < 10⁻⁶ °R |
| HP / LP Wellenbilanz | 7,965·10⁻⁵ / 2,247·10⁻⁵ hp | jeweils < 10⁻⁴ hp |
| Komponentenvergleich beider Wellen | 2,065·10⁻⁴ hp | < 0,002 hp |
| HPC / Gesamtmassenbilanz | 1,777·10⁻¹⁴ / 1,137·10⁻¹³ lbm/s | < 10⁻⁷ / < 10⁻⁶ lbm/s |
| HPC, Brennkammer, HPT und LPT | höchstens 7,276·10⁻¹² Btu/s | jeweils < 10⁻⁵ Btu/s |

Geprüft sind auch alle 15 Kennfeldachsen, physikalische Vorzeichen, Wirkungsgrade, Designskalierungen, Drehzahlen, die lokale 10-%-Astprüfung und die Ordnung bzw. Koinzidenz von Bedarf und Grenze. Kleinstes SMN 9,208 %, am HPC 25,014 %. Höchstens vier äußere Iterationen. Die zwei Zellwechsel in Teillast bleiben innerhalb des Gitters. Sie sind im [Stressbericht](METHOD_ABLATION_AND_LIMITATIONS.md) ausdrücklich getrennt.

## 5 · Wiederholung

Eine zweite Ausführung der drei Referenzrechnungen, aller Sensorableitungen, Schätzungen und beider HBTF-Lastrechnungen je Fit in einem separaten Verzeichnis ergab bytegleiche Rohdaten, Auswertungen und PNG-Dateien. Beide Läufe verwendeten dieselben 6.2b-Startvektoren, dieselbe Software und dieselben Seeds. Damit ist die Wiederholbarkeit in dieser Umgebung belegt. Es handelt sich um dieselben drei Wahrheiten und dieselbe Rauschrealisierung.
