# Physikalisch strukturierte Sensitivitäten

## Kontrollierte pyCycle-Experimente

Die archivierten Phasen 1–3 liefern neun nominale HBTF-Betriebspunkte, 36 gültige zentrale Stützstellen bei ±0,001, 51 gültige nichtlineare Phase-1-Fälle und 24 separat simulierte Phase-3-Fälle. Eine fehlgeschlagene Phase-1-Lösung bei \`STEIG_TIEF\` (isolierter 3-%-Effizienzverlust) bleibt als ungültig gekennzeichnet. Die Phase-3-Punkte sind zusätzliche Off-Design-Fälle und keine zweite Architektur. Für die im Archiv fehlende HPT-Leistungs- und Drehmomentaufschlüsselung wurden am REF-Punkt genau vier neue, gültige Fälle gerechnet. Die Nominalantwort stimmt mit dem Archiv überein. [Archivaudit](pycycle_archive_audit.csv) · [Neue REF-Rohwerte](targeted_pycycle_runs.csv)

Fixiert sind am REF-Punkt 35.000 ft, Mach 0,8, 0 °R atmosphärische Temperaturabweichung und 2.857 °R T4-Sollwert. Die Designskalierungen und die übrigen vorgesehenen Off-Design-Skalierungen sind unverändert. Der Solver gleicht gekoppelte Komponenten und die Welle aus. Der Schub und die Drehzahl sind Lösungen. Der nominelle Schub beträgt 5.900 lbf. In der kombinierten Variante sinkt er um 1,58 %. [Phase-1-Protokoll](../b2_operating_identifiability/OPERATING_IDENTIFIABILITY_REPORT.md) · [Kontrolltabelle](pycycle_controlled_changes.csv)

| REF-Ausgang | Effizienzfaktor −1 % | Kapazitätsfaktor −1 % | Beide −1 % |
| --- | ---: | ---: | ---: |
| Tatsächlicher HPC-Wirkungsgrad | −0,839 % | −0,199 % | −1,029 % |
| Korrigierter HPC-Massenstrom | −1,328 % | −0,265 % | −1,551 % |
| Tatsächlicher HPC-Massenstrom | −1,251 % | −0,265 % | −1,525 % |
| HPC-Druckverhältnis | −1,260 % | −0,249 % | −1,462 % |
| Spezifisches HPC-Werk | −0,049 % | +0,017 % | −0,021 % |
| HPC-Wellenleistung | −1,299 % | −0,247 % | −1,546 % |
| HPT-Leistung | −1,272 % | −0,242 % | −1,514 % |
| HPT-Enthalpieabfall (Stationen) | −0,023 % | +0,023 % | +0,010 % |
| HPT-Druckverhältnis | +0,065 % | +0,017 % | +0,082 % |
| Kerndrehzahl | −0,402 % | +0,157 % | −0,240 % |

Alle Prozentwerte sind relative Änderungen gegenüber REF. Das Betragsdrehmoment der HPC-Welle sinkt im Effizienzfall um 0,900 % bei 1,299 % weniger Leistung, im Kapazitätsfall um 0,403 % bei 0,247 % weniger Leistung. Das Verhältnis $P/|\tau|=\omega$ zeigt unmittelbar das entgegengesetzte Drehzahlvorzeichen. Die HP-Wellenbilanz bleibt mit dem konfigurierten Leistungsentzug von etwa 250 hp bis auf maximal $5{,}4\cdot 10^{-5}$ hp geschlossen. Der HPC-Betriebspunkt verschiebt sich auf der Karte unterschiedlich. Im Effizienzfall sinkt Rline von 2,050 auf 2,025, im Kapazitätsfall steigt Rline auf 2,107. Der geringere Durchsatz erklärt in beiden Fällen fast die gesamte Leistungsreduktion. Der Betriebspunkt ändert Druckverhältnis, Wellenlast und Turbinenanpassung gleichzeitig. Die Gegenzeichen gelten für das gelöste, T4-geführte Gleichgewicht. Eine Aufteilung in unabhängig verursachende Teilschritte würde weitere Eingriffe am gekoppelten Modell erfordern. [REF-Rohwerte](targeted_pycycle_runs.csv)

Die archivierten anderen Betriebspunkte bestätigen beim isolierten −1-%-Eingriff −0,464 bis −0,358 % Nc für Effizienz und +0,148 bis +0,185 % für Kapazität. Der kombinierte Eingriff reduziert Nc um 0,191 bis 0,286 %. Eine Zuordnung dieser Zahlen zu DS05-Health-Skalen oder zu einem anderen Regler ist nicht begründet. [Alle kontrollierten Fälle](pycycle_controlled_changes.csv)

![Relative Komponenten- und Wellenantworten bei festem T4-Sollwert](figures/pycycle_hpt_hpc_responses.png)

## Analytische Kette in pyCycle

Als primitive Zustände dienen die Logarithmen von tatsächlichem HPC-Eintrittsgesamtdruck, Eintrittsgesamttemperatur, HPC-Massenstrom, tatsächlicher Komponenten-Effizienz und Druckverhältnis. Die Ableitung dieser Zustände nach den beiden Faktorperturbationen wird zentral mit $h=0{,}001$ bestimmt. Die analytische Matrix aus der Herleitung bildet auf Auslassgesamtdruck, korrigierten Durchsatz, Austrittstemperatur, spezifisches Werk und Wellenleistung ab. Unabhängig davon werden dieselben Log-Ausgangsänderungen direkt aus dem Vollmodell differenziert. [Herleitung](THERMODYNAMIC_DERIVATIONS.pdf) · [90 Ableitungsvergleiche](pycycle_chain.csv)

| Ausgang | Relativer Fehler der Ableitung, Median | Maximum |
| --- | ---: | ---: |
| Gesamtdruck an 30 | <0,000001 % | <0,000001 % |
| Korrigierter Massenstrom | <0,000001 % | <0,000001 % |
| HPC-Wellenleistung | 0,63 % | 1,90 % |
| Austrittstemperatur | 11,82 % | 249,10 % |
| Spezifisches Werk | 14,86 % | 63,52 % |

Die ersten beiden Vergleiche reproduzieren Definitionsgleichungen. Die Leistungsableitung kann trotz nennenswertem relativen Fehler beim spezifischen Werk stimmen, weil die Massenstromantwort dominiert. Der Temperatur-Maximalfehler liegt auf einer kleinen Referenzableitung. Median des absoluten dimensionslosen Ableitungsfehlers für Temperatur ist 0,00303 in $\mathrm d\ln y/\mathrm d f$. Variable Stoffwerte, Nebenströme und numerische Ableitungen an Kennfeldknoten begrenzen das vereinfachte Modell. Es wird keine vollständige kausale Vermittlung der Wellen- oder Turbinenantwort aus diesen fünf Zuständen angenommen. [Vergleichstabelle mit absoluten Fehlern](pycycle_chain.csv)

## Empirische Kette in DS05

Für jede äußere Engine wurden KNN-Referenzen und standardisierte Ridge-Terme ausschließlich mit Trainingsengines bestimmt. Die Kette verwendet die sechs virtuellen Residualzustände $(P30,W25,T40,P45,W31,W32)$ als $q$. Als Ausgänge dienen die 14 gemessenen Sensorresiduen. Kein gemessener Ausgang wird in $q$ algebraisch wiederverwendet. Alle Teilmodelle verwenden dieselbe quadratische W-Basis mit linearen Zustands-/Health-Termen und Interaktionen. Beobachtete Health-Labels bzw. virtuelle Zustände des ausgelassenen Triebwerks sind in diesem **Vorwärtsfitvergleich** Diagnosegrößen für kontrollierte Eingabevergleiche. Sie stehen bei der späteren inversen Health-Schätzung nicht als Eingabe zur Verfügung. [Implementierung](structured_sensitivity.py)

| Vorwärtsweg, S4 mit acht Punkten | Mittlerer RMSE in Sensor-Trainings-SD |
| --- | ---: |
| Direkte Health-Antwort $W,\theta\mapsto y$ | 0,4520 |
| Reine Vermittlung $W,\theta\mapsto \hat q\mapsto \hat y$ | 0,5204 |
| Vermittlung mit explizitem Health-Anteil | 0,4432 |
| Beobachtete virtuelle Zustände $W,q$ | 0,1235 |
| Beobachtete virtuelle Zustände und Health $W,q,\theta$ | 0,0732 |

Die rein vermittelte Ableitung weicht je nach Ziel um median 46 % bzw. 61 % im relativen Normabstand von direktem Ridge ab. Die Kosinuswerte sind 0,895 und 0,813. Mit explizitem Anteil sinken die Normdifferenzen auf 3,8 % und 6,3 %. Die einzeln geschätzten Pfade in der gemeinsamen Regression können im Betrag größer als die Gesamtantwort sein und sich gegenseitig aufheben. Das ist mit stark gekoppelten Simulatorzuständen und korrelierten Health-Trajektorien vereinbar. Der kleine Fehler der Vorwärtszerlegung mit beobachtetem $q$ belegt weder einen inkrementellen Nutzen aus realer Sensorik noch identifizierte physikalische Teilableitungen. [Fehler je Sensor und Fold](empirical_forward_scores.csv) · [Ableitungen](empirical_chain_gradients.csv) · [Trainingskorrelationen](empirical_collinearity.csv)

Ein separat gefitteter Ridge-Kontrollfit rekonstruiert die sechs virtuellen Residuen aus gemessenen Residuen und W ohne Nc mit etwa 0,003–0,008 Trainings-SD auf sauberen äußeren Daten. Diese Normierung bezieht sich auf die Streuung des jeweiligen virtuellen Residualsignals. Eine genaue Rekonstruktion des dominanten Signals kann kleine diagnostisch relevante Restanteile verfehlen. Die Werte stammen aus derselben DS05-Simulatorpopulation und gelten nicht für reale Engines oder unbekannte Sensorfehler. [DS05-Rekonstruktionskontrolle](virtual_recoverability.csv)

## Lokale Informationsgeometrie

Die geschrumpfte innere Fehlerkovarianz wird zur Gewichtung pro Messpunkt verwendet. Das gewichtete und über S4- oder 64-Zeilen gestapelte Design ist $A=\operatorname{stack}(L^{-1}J_{y\theta,k}\operatorname{diag}(\sigma_\theta))$. Der Gain-Vektor $u$ entsteht aus dem absoluten Nc-Wert am foldlokalen Health-Zentrum und der Referenzgröße 0,001. Bei freiem Gain gilt $F=A^\top(I-uu^\top/(u^\top u))A$. Bei festem Offset ist es $A^\top A$. Gemeinsames Whiten mischt Sensorachsen, deswegen enthält die separate Kanaltabelle marginal durch Fehler-SD standardisierte Steigungen. In dieser Darstellung ist der RMS der Flow-Ableitung für Nc im Foldmedian 0,661, für W25 0,058 und für P30 0,056. Für Effizienz ist T50 mit 0,843 der stärkste einzelne Kanal in dieser Skalierung. [Kanalsteigungen](weighted_channel_slopes.csv) · [Informationsmatrizen und Singulärwerte](geometry_summary.csv)

Bei acht Punkten verbessert E gegenüber A den medianen schwächsten Eigenwert unter freiem Nc-Offset um 24,3 %. Der relative Anteil an der jeweiligen Information mit bekanntem Offset steigt nur von 1,70 % auf 1,88 %. Die theoretische lokale Flow-SD sinkt von 1,713 auf 1,511 pp. Die Konditionszahl steigt zugleich von 10,99 auf 11,75, weil die stärkere Richtung ebenfalls gewinnt. Alle Health-Designs sind numerisch von Rang zwei. Mit Nc ist auch das um Gain erweiterte Design von Rang drei. [Geometrieübersicht](geometry_summary.csv)

Bei Anwendung der Eltern-Indikatorgewichte auf die fünf alternativen inneren Engine-Populationen steigt der stabile Anteil von 94,4 % auf 96,5 %. Stabil bedeutet minimaler Spaltenkosinus ≥0,7 und maximale relative Spaltenabweichung ≤0,75. Die P95-Kreuzantworten $|\mathrm{Flow}\to\mathrm{Eff}|$ und $|\mathrm{Eff}\to\mathrm{Flow}|$ fallen von 0,458/0,562 auf 0,426/0,514 in standardisierten Health-Einheiten. Auch am lokal formal entkoppelten Elternmodell können die Fehler beider Ziele bei unbekannter Population zusammenhängen. [Stabilität je Fold](inner_geometry_by_engine.csv)

Das theoretische Streuungsmaß folgt einer lokalen, über Messpunkte blockdiagonalen Arbeitskovarianz und einer unbeschränkten Linearisierung. Die empirische Inversion arbeitet mit der Health-Box aus Trainingsminima und -maxima sowie der Gain-Box. Theorie-SD und inverser MAE messen unterschiedliche Größen. Weder die Kovarianz noch der empirische Vergleich kalibrieren reale Flug-Konfidenzintervalle. [Herleitung und Modellannahmen](THERMODYNAMIC_FRAMEWORK.md) · [Empirische Auswertung](VIRTUAL_SENSOR_INFORMATION_REPORT.md)
