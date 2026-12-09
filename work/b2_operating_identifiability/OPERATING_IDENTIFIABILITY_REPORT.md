# Betriebspunktabhängige Trennbarkeit der HPC-Kennfeldfaktoren

**Masterarbeit B2 · Phase 1 · 4. Dezember 2026**

**Im pyCycle-Referenzmodell ist die Trennbarkeit betriebspunktabhängig.** Bei fester T4-Regelung haben die zentralen ±0,1-%-Sekanten an allen neun gültigen Betriebspunkten Rang 2. Die Konditionszahl reicht von **5,62 bis 15,28**. Der kleinste Singulärwert variiert deutlich weniger. Nc reagiert auf die einzeln abgesenkten Faktoren in allen gültigen 1-%- und 3-%-Fällen mit entgegengesetztem Vorzeichen. Am ursprünglichen Punkt liefern kleinere Schritte und kontrollierte Wiederholungen dieselbe zentrale Sekante, während sich die beiden einseitigen Steigungen stark unterscheiden.

## Versuchsaufbau

Das Experiment verwendet den offiziellen High-Bypass-Turbofan in pyCycle 4.4.0 mit OpenMDAO 3.45.2, Python 3.12.14 und NumPy 2.3.5. Die beiden separaten Multiplikatoren aus dem Machbarkeitstest wirken auf die Verbindungen von Design zu `OD_full_pwr.hpc.s_eff` und `OD_full_pwr.hpc.s_Wc`. Der Design-Punkt, die Kennfelder, die Querschnitte sowie die unveränderten HPC-Faktoren für Druckverhältnis und Drehzahl bleiben im ursprünglichen Modellzustand. Numerische Kontrollen prüfen die übertragenen Faktoren und die Konstanz der Designskalierungen. Der zweite Off-Design-Punkt bleibt als Hilfspunkt des offiziellen Decks im Modell und folgt der Schubreferenz aus dem Full-Power-Punkt. Die Auswertung verwendet nur `OD_full_pwr`. [High-Bypass-Turbofan, offizieller Quellcode](https://github.com/OpenMDAO/pyCycle/blob/4.4.0/example_cycles/high_bypass_turbofan.py)

Acht weitere Betriebspunkte orientieren sich an Höhen und Machzahlen des offiziellen Flugrasters. Die gewählten niedrigeren T4-Sollwerte bilden modellseitige Lastvergleiche bei gleicher Flugumgebung. Die Fälle tragen deshalb keine Typzulassungs- oder realen Leerlaufbezeichnungen. Innerhalb jedes Nominal-/Degradationsvergleichs bleiben Höhe, Machzahl, ISA-Abweichung (0 °R) und T4-Sollwert fest. Brennstofffluss, Schub und innere Zustandsgrößen werden vom Modell neu berechnet. Die Eingangsbedingungen waren vor den Läufen festgelegt.

Es gelten die Prüfgrenzen des Machbarkeitstests für die Residualnorm (10⁻⁶), die HPC-Massenbilanz (10⁻⁷ lbm/s), die HPC-Energiebilanz (10⁻⁵ Btu/s) und die HP-/LP-Wellenleistungsbilanz (10⁻⁴ hp). Wirkungsgrad, positive Ausgänge, T4-Sollwert und die Hauptkennfeld-Koordinaten von Fan, LPC, HPC, HPT und LPT werden ebenfalls geprüft. Bei Solverproblemen kann ein zusätzlicher Anlauf über vier Zwischenstände erfolgen. Die Randbedingungen werden nach Wiederherstellung des Startzustands gesetzt und nach der Rechnung unabhängig geprüft. Nur akzeptierte Punkte und Läufe gehen in die quantitative Auswertung ein.

Verwendet werden die sieben DS05-Analoga T24, T30, T48, P24, Ps30, Nc und Wf. T24 und P24 liegen am LPC-Austritt. Temperatur und Gesamtdruck am HPC-Eintritt hinter dem Übergangskanal stehen separat in der Lauftabelle. Ps30 ist der berechnete statische HPC-Austrittsdruck. HPC-Eintritts- und Austrittsgesamtdruck, Druckverhältnis, Wirkungsgrad, korrigierter Massenstrom, Verdichterleistungsbedarf, Nettoschub und Kennfeldkoordinaten dienen der physikalischen Interpretation. Für die Sensitivitätsmatrix werden ausschließlich die sieben Sensoranaloga verwendet. [Stationsdefinitionen nach N-CMAPSS, Tabelle 5](https://doi.org/10.3390/data6010005)

Am Referenzpunkt wurden beide Faktoren getrennt um ±0,1 %, ±0,25 %, ±0,5 % und ±1 % variiert. Die eigenständige Startzustandskontrolle startet jeden ±0,1-%-Lauf im konvergierten Zustand des jeweils anderen Vorzeichens. Für die Toleranzkontrolle wird die absolute Newton-Toleranz des primären Off-Design-Punkts von 10⁻⁸ auf 10⁻⁹ gesenkt. Die relativen Änderungen der Sensitivitätsvektoren werden jeweils bezogen auf ihre Norm beim kleinsten Schritt ausgewertet. Das operative Kriterium für die weitere Auswertung war höchstens 5 % Änderung zwischen 0,1 % und 0,25 % und höchstens 1 % Änderung in beiden Wiederholungskontrollen. Die beidseitige Richtungsabweichung wird separat ausgewiesen.

Der zentrale Sekanten-Jacobian nutzt die Differenz zwischen Plus- und Minus-Rechnung geteilt durch das Doppelte der Schrittweite. Die einseitigen Varianten verwenden jeweils die Differenz zum Nominalzustand. Alle Zeilen werden durch den Betrag des nominalen Sensorwerts am jeweiligen Punkt geteilt. Das ist eine dimensionslose **relative Normierung ohne kalibrierte Messunsicherheitsgewichtung**. Größere Minderungen von 1 % und 3 % werden einzeln und kombiniert gerechnet. Die Abweichung von der linearen Prognose ist die Norm des Fehlers relativ zur Norm der tatsächlichen Sensoränderung. Für kombinierte Fälle wird auch die Summe der beiden einseitigen Abwärtsprognosen geprüft.

Beim Zusammenführen mehrerer Betriebspunkte werden die Sensitivitätsmatrizen vertikal gestapelt. Dies setzt in allen Punkten dieselben zwei Parameteränderungen und gleiche Gewichte pro relativ normiertem Sensorkanal voraus. Der Vergleich von σ₂ pro Quadratwurzel der Anzahl der Punkte trennt einen Teil der Verbesserung durch mehr Beobachtungen von der geometrischen Ergänzung der Antwortprofile. Die Ablation lässt jeweils ein Sensoranalog weg. Eine kleinere Konditionszahl allein bedeutet dabei keinen Informationsgewinn.

## Reproduktion und Schrittweiten am Referenzpunkt

Der Referenzpunkt bei 35.000 ft, Mach 0,8 und T4 2.857 °R reproduziert alle sieben archivierten Sensorwerte innerhalb einer relativen und absoluten Prüftoleranz von je 10⁻⁹. Auch der frühere ±0,5-%-Befund wird reproduziert (κ₂ = 6,36, σ₂ = 0,2332 und Kosinus = 0,736).

| Schritt ± % | σ₁ zentral | σ₂ zentral | κ₂ zentral | κ₂ einseitig − | κ₂ einseitig + | Kosinus zentral | Richtungsabweichung Eff / Flow |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0,10 | 1,5178 | 0,2302 | 6,59 | 7,74 | 6,02 | 0,744 | 65,2 / 59,2 % |
| 0,25 | 1,5173 | 0,2303 | 6,59 | 7,71 | 6,02 | 0,744 | 64,8 / 59,1 % |
| 0,50 | 1,4827 | 0,2332 | 6,36 | 7,73 | 5,79 | 0,736 | 77,1 / 59,0 % |
| 1,00 | 1,4555 | 0,2367 | 6,15 | 7,71 | 5,61 | 0,719 | 86,5 / 60,0 % |

Die zentralen Vektoren ändern sich zwischen ±0,1 % und ±0,25 % um **0,040 % für Efficiency** und **0,015 % für Flow**. Die beiden einseitigen Vektoren sind bei gleichem Vorzeichen ebenfalls stabil. Ihre Änderung zwischen diesen Schrittweiten beträgt höchstens 0,193 %. Engere Solver-Toleranz und entgegengesetzte Startzustände verändern die zentralen Vektoren bei ±0,1 % um höchstens 0,000062 %. Diese Kontrollen zeigen weder eine für den Befund relevante Solver-Toleranzabhängigkeit noch Hinweise auf unterschiedliche Lösungen unter den getesteten Startzuständen.

Die **einseitige Asymmetrie** bleibt am Referenzpunkt bei ±0,1 % bei **65,2 % für Efficiency und 59,2 % für Flow**. Bei P24 beträgt die einseitige relativ normierte Efficiency-Steigung beispielsweise +0,00013 auf der negativen Seite und −0,72275 auf der positiven Seite. Beide Perturbationsrichtungen überqueren am Referenzzustand Knoten in Fan-, LPC-, HPT- und LPT-Kennfeldern, unter anderem `fan.RlineMap = 2,2` und `lpc.NcMap = 1,0`. Das ist direkt aus den berechneten Koordinaten bestätigt. Die standardmäßige stückweise lineare Interpolation erklärt, warum unterschiedlich steile Abschnitte plausibel sind. Welches Kennfeld welchen Anteil am Knick hat, wurde nicht isoliert. Die zentrale Sekante wird daher als reproduzierbarer Vergleich bei fester Schrittweite ausgewertet. [Verdichterinterpolation im pyCycle-Quellcode](https://github.com/OpenMDAO/pyCycle/blob/4.4.0/pycycle/elements/compressor.py#L389-L405) · [Turbineninterpolation](https://github.com/OpenMDAO/pyCycle/blob/4.4.0/pycycle/elements/turbine.py#L417-L429)

## Betriebspunkte und physikalische Antwort

| Betriebspunkt | Höhe (ft) | Mach | T4 (°R) | Nettoschub (lbf) | σ₁ / σ₂ | κ₂ | Kosinus | Norm Eff / Flow |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| REF | 35000 | 0,800 | 2857 | 5900 | 1,518 / 0,230 | 6,59 | 0,744 | 1,495 / 0,350 |
| BODEN | 0 | 0,001 | 2400 | 11476 | 3,277 / 0,214 | 15,28 | 0,710 | 3,270 / 0,305 |
| START | 0 | 0,200 | 2857 | 16804 | 2,752 / 0,228 | 12,07 | 0,911 | 2,703 / 0,563 |
| STEIG_TIEF | 10000 | 0,400 | 2750 | 10547 | 2,622 / 0,227 | 11,52 | 0,909 | 2,572 / 0,557 |
| STEIG_MITTEL | 20000 | 0,600 | 2857 | 8884 | 2,035 / 0,231 | 8,80 | 0,837 | 2,002 / 0,430 |
| STEIG_TEILLAST | 20000 | 0,600 | 2500 | 5421 | 2,727 / 0,217 | 12,58 | 0,921 | 2,676 / 0,569 |
| REISE_M07 | 35000 | 0,700 | 2857 | 5941 | 1,277 / 0,227 | 5,62 | 0,620 | 1,264 / 0,293 |
| REISE_TEILLAST | 35000 | 0,800 | 2600 | 4360 | 2,525 / 0,226 | 11,18 | 0,900 | 2,480 / 0,527 |
| REISE_M07_TEIL | 35000 | 0,700 | 2700 | 5096 | 1,880 / 0,234 | 8,02 | 0,790 | 1,854 / 0,388 |

Alle acht zusätzlichen Nominalpunkte und alle zugehörigen ±0,1-%-Läufe erfüllten die Prüfgrenzen. **53 von 54 endlichen Degradationsvergleichen sind gültig.** Der reine Efficiency-Lauf mit −3 % bei `STEIG_TIEF` hat zwar konvergiert, sein Hochdruckwellen-Rest betrug aber −1,124·10⁻⁴ hp bei einer zulässigen Abweichung von 1,0·10⁻⁴ hp. Er bleibt in der Lauftabelle und ist von den quantitativen Vergleichen ausgeschlossen. Insgesamt wurden 118 Datensätze protokolliert, darunter Solver- und Startzustandskontrollen. 117 bestehen alle Prüfungen.

Geringere T4-Sollwerte führen in den drei Vergleichen bei gleicher Höhe und Machzahl jeweils zu niedrigerem Nettoschub und höherer Konditionszahl. Bei 35.000 ft und Mach 0,8 sinkt der Nominalschub von 5.900 auf 4.360 lbf, während κ₂ von 6,59 auf 11,18 steigt. Bei 20.000 ft und Mach 0,6 sinkt der Schub von 8.884 auf 5.421 lbf und κ₂ steigt von 8,80 auf 12,58. Die ähnlichsten Spalten liefert `STEIG_TEILLAST` mit Kosinus 0,921. `REISE_M07` hat mit 0,620 den niedrigsten Kosinus und mit 5,62 die niedrigste Konditionszahl. `BODEN` hat trotz eines weniger ähnlichen Spaltenwinkels (Kosinus 0,710) das größte κ₂ von 15,28. Hier ist der Efficiency-Vektor mit Norm 3,270 viel stärker als der Flow-Vektor mit Norm 0,305. κ₂ erfasst sowohl den Winkel als auch diese unterschiedlichen Antwortstärken.

Der schwächere Singulärwert bleibt über alle Punkte zwischen **0,214 und 0,234**. Der größere reicht von 1,277 bis 3,277. Die Betriebspunktabhängigkeit betrifft in diesem Raster daher vor allem die Stärke der dominanten Richtung und die Ähnlichkeit der Spalten.

**Die stärksten relativen Antworten und die trennenden Antworten liegen in unterschiedlichen Signalen.** Ps30 und Wf sind meist stark sensitiv und fallen bei beiden Einzelminderungen. Bei `REISE_M07` hat P24 für Efficiency die stärkste relative Antwort. Der zentrale P24-Efficiency-Eintrag wechselt über die Betriebspunkte das Vorzeichen. T48 bleibt bei beiden Variationen schwach (größter relativ normierter Betrag < 0,008). Die dargestellte schwache Temperaturempfindlichkeit gilt für die gewählte T4-Regelung.

**Nc unterscheidet die isolierten Variationen.** Bei −1 % Efficiency sinkt Nc je nach Punkt um 0,358–0,464 %. Bei −1 % Flow steigt Nc um 0,148–0,185 %. Auch bei −3 % gilt das Vorzeichenmuster in allen gültigen Einzelfällen. Bei den −1-%-Läufen verschiebt sich die HPC-Rline bei Efficiency in allen neun Fällen nach unten und bei Flow in allen neun Fällen nach oben. Der korrigierte Zustrom und der Verdichterleistungsbedarf sinken bei beiden Fällen. Die unterschiedlichen Drehzahl- und Kennfeldantworten treten also trotz der gleichgerichteten Änderung weiterer innerer Größen auf. Ein vollständiger thermodynamischer Ursachenanteil einzelner Sensorantworten wurde mit diesem Aufbau nicht isoliert.

## Linearisierung, mehrere Betriebspunkte und Sensor-Ablation

| Reduzierter Faktor | Reduktion (%) | Gültige Fälle | Median zentral | Median einseitig − | Median Nichtadditivität |
| --- | --- | --- | --- | --- | --- |
| Efficiency | 1 | 9 | 6,37 % | 1,06 % | – |
| Efficiency | 3 | 8 | 12,30 % | 12,25 % | – |
| Flow | 1 | 9 | 0,60 % | 0,53 % | – |
| Flow | 3 | 9 | 13,24 % | 8,88 % | – |
| Beide | 1 | 9 | 7,85 % | 2,48 % | 1,77 % |
| Beide | 3 | 9 | 12,48 % | 10,27 % | 3,93 % |

Die Prozentwerte sind relative Vektorfehler zur tatsächlich simulierten Änderung. Die Nichtadditivität misst zusätzlich die Abweichung der kombinierten Antwort von der Summe der beiden simulierten Einzelantworten in Relation zur kombinierten Antwort. Sie bleibt im Median bei etwa 1,77 % für die 1-%- und 3,93 % für die 3-%-Fälle. Diese Medianwerte verdecken einzelne deutlich größere Fehler der linearen Prognose. Der größte zentrale Fehler der kombinierten 3-%-Fälle beträgt 47,88 %. Einseitige Abwärtsvektoren sind für 1 % im Median besser, reichen bei 3 % aber ebenfalls nicht für eine verlässliche lineare Näherung in allen Punkten aus.

Der gemeinsame Stack über alle neun Punkte liefert **σ₂ = 0,766** und **κ₂ = 9,28**. Pro Quadratwurzel der Punktzahl bleibt **σ₂/√9 = 0,255**, gegenüber maximal 0,234 im besten Einzelpunkt nach diesem Kriterium. Die schwächere Richtung gewinnt damit moderat über den reinen Mengeneffekt hinaus. Die Kondition ist schlechter als im am besten konditionierten Einzelpunkt (`REISE_M07`, κ₂ = 5,62). Unter den Zweierkombinationen ist `REF` mit `REISE_M07` nach κ₂ am günstigsten (6,11). Das ist eine deskriptive Auswertung der geprüften Paare.

Bei Weglassen von **Nc** bleiben je Einzelpunkt nur **5,5–14,6 %** des ursprünglichen kleinsten Singulärwerts erhalten. Im Stack über neun Punkte verbleiben **48,2 %** und die Konditionszahl steigt auf **19,05**. Unterschiedliche Punkte liefern also auch zusätzliche Information, wenn der stärkste trennende Sensor weggelassen wird. Bei Weglassen von Ps30 oder Wf sinkt die gestapelte Konditionszahl zwar auf 7,22 bzw. 7,43, gleichzeitig verlieren beide Varianten rund 6 % des kleinsten Singulärwerts. Eine Bewertung allein anhand von κ₂ würde diesen Verlust übersehen.

## Bewertung für B2

| Frage | Befund |
|---|---|
| Ist der Machbarkeitstest reproduzierbar? | Ja. Nominalwerte und ±0,5-%-Sensitivitätskennzahlen stimmen mit dem bisherigen Test überein. |
| Sind die lokalen Sensitivitäten stabil? | Die kleinen zentralen und seitengetrennten Sekanten am Referenzpunkt sind wiederholbar. Ihre starke Richtungsabweichung bleibt. An den acht zusätzlichen Punkten betrug die Richtungsabweichung bei ±0,1 % höchstens 7,8 %. Ein vollständiger Schrittweitenvergleich wurde am Referenzpunkt durchgeführt. |
| Ändert sich die Trennbarkeit über die Betriebspunkte? | Ja, hauptsächlich in der dominanten Antwortstärke und in der Spaltenähnlichkeit. Der schwächere Singulärwert bleibt im geprüften Raster vergleichsweise ähnlich. |
| Welche Interpretation ist physikalisch gestützt? | Die beiden Eingriffe ändern die Lage im HPC-Kennfeld und die Hochdruckwellendrehzahl unterschiedlich. Kraftstoff- und Druckantworten fallen dagegen häufiger gleichgerichtet aus. Bei fester T4 können Durchsatz, Wirkungsgrad, Wellenleistung und Schub gemeinsam reagieren. |
| Was ist für DS05 relevant? | Die Ergebnisse begründen einen gezielten Vergleich von Nc, Ps30, Wf und P24 bei abgestimmter Betriebsumgebung und Regelung. Sie liefern keine Gleichsetzung der pyCycle-Faktoren mit den N-CMAPSS-Health-Modifikatoren. Der Versuch enthält ausschließlich Referenzmodell-Ausgaben. |
| Ist inverse Schätzung unter Messunsicherheit sinnvoll? | Ja als begrenzter Folgetest im Referenzmodell, mit expliziter Sensorfehler-Kovarianz, mehreren Regelungs- oder Lastpunkten und einer stückweisen oder nichtlinearen Vorwärtsrechnung. Rang 2 und die relative Normierung allein reichen für eine Übertragung auf DS05 oder reale Schäden nicht aus. |

## Ablage und Reproduzierbarkeit

Die sechs angeforderten CSV-Tabellen, die fünf Grafiken, ergänzende Tabellen zu Kennfeldknoten, Kombinationen und Linearisierungsfehlern sowie der Code liegen in `work/b2_operating_identifiability`. Die Schritte stehen in `AUSFUEHRUNG.md`. Die frühere Machbarkeitsrechnung wird aus ihren archivierten Dateien gelesen. Die offiziellen DS05-Testdaten bleiben reserviert.

Die Startzustandswiederherstellung überschrieb in den ersten Batch-Versuchen gesetzte Flugbedingungen. Die Randbedingungsprüfung hat diese Versuche verworfen. Die Reihenfolge wurde korrigiert und die Betriebspunkte wurden erneut mit geprüften Bedingungen gerechnet. Ein Serialisierungsfehler in der ersten Referenzzusammenfassung wurde aus den bereits gespeicherten 26 Läufen behoben. Beide Fehler und der erfolgreiche Neustart sind in den Ausführungsprotokollen nachvollziehbar.
