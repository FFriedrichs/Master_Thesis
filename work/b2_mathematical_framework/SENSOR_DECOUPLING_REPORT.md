# Phase 5.1 · Mathematische Trennbarkeit und Sensorindikatoren

**Masterarbeit B · 9. Dezember 2026**

Ein frei geschätzter persistenter `Nc`-Offset nimmt der Health-Schätzung insbesondere Information über Flow Capacity. Auf DS05 bleibt das erweiterte lineare System bei voller Sensorik auf allen 390 Flügen numerisch von Rang drei. Bei acht Messpunkten bleiben unter der korrelierten Arbeitskovarianz im Median dennoch nur **1,7 % der Information in der jeweils schwächsten Health-Richtung** relativ zum Fall mit bekanntem Offset. Voller Rang und praktische Trennbarkeit führen hier zu unterschiedlichen Aussagen.

## Thermodynamischer Kontrollversuch

Die Auswertung verwendet die neun archivierten pyCycle-Betriebspunkte und zentrale bzw. degradationsseitige ±0,1-%-Sensitivitäten. Die sieben Kanäle sind T24, T30, T48, P24, Ps30, Nc und Wf. Die Unterschiede werden auf das Betriebspunktnominal bezogen. Die Haupttabelle nimmt 0,1 % unabhängige relative Sensor-SD an. Kontrollen umfassen 0,01 %, heterogene Unsicherheit mit und ohne Korrelation, gleiche SD mit Korrelation und erhöhtes Nc-Rauschen. Die angenommenen Kovarianzen stammen aus Phase 2.

| Messdesign, volle Sensorik | Offset bekannt, lokale Flow-SD (pp) | Offset frei, lokale Flow-SD (pp) | Faktor |
|---|---:|---:|---:|
| Ein REF-Punkt | 0,428 | 4,010 | 9,38 |
| Neun REF-Wiederholungen | 0,143 | 1,337 | 9,38 |
| Neun unterschiedliche Betriebspunkte | 0,129 | 0,265 | 2,06 |

Die Zeilen mit neun Beobachtungen behandeln deren verbleibende Messfehler als unabhängig. Bei gleichem Messbudget liefert die Variation der Betriebspunkte mehr Information quer zum Offset als reine Wiederholung. Mit heterogener korrelierter Kovarianz beträgt die Flow-SD bei freiem Offset 1,181 pp für neun REF-Wiederholungen und 0,405 pp für neun unterschiedliche Punkte. Bei einer einzigen Beobachtung führt die freie Offsetkorrektur exakt zum Informationsstand ohne Nc. Oberhalb von Rang zwei können nur zusätzliche unabhängige Richtungskomponenten zur Health-Trennung beitragen.

Am REF-Punkt mit bekanntem Offset liefert `Nc + Ps30` bereits eine Flow-SD von 0,444 pp gegenüber 0,428 pp mit allen sieben Kanälen. `P24 + Ps30 + Wf` ohne Nc erreicht dagegen 7,424 pp. Eine einzelne Messgröße bei einem einzelnen Punkt kann zwei Health-Parameter nicht separat identifizieren. Das Ablesen von Einzelkorrelationen oder das Addieren marginaler Sensitivitätsstärken genügt auch bei mehreren Sensoren nicht. Die Beiträge hängen von Messkombination, Kovarianz und Offsetmodell ab.

### Kontrollierte nichtlineare Antworten

Verglichen wurden alle 53 gültigen archivierten Fälle aus Phase 1 mit 1 % oder 3 % Einzel- bzw. Kombinationsdegradation und 24 separat simulierte Kontrollfälle aus Phase 3. Die Indikatoren erhalten die tatsächlichen simulierten Sensoränderungen. In der Offsetkontrolle kommt ein gemeinsamer relativer Nc-Offset von 0, ±0,1 oder ±0,5 % hinzu. Die Tabelle zeigt rauschfreie Abweichungen des Indikators, der mit der Kovarianz für 0,1 % hypothetische Sensor-SD konstruiert wurde.

| Phase 1, voller Sensorsatz, Offset null | Flow-MAE bei 1 % (pp) | Flow-MAE bei 3 % (pp) |
|---|---:|---:|
| Zentraler, bekannter-Offset-Indikator | 0,050 | 0,355 |
| Degradationsseitiger, bekannter-Offset-Indikator | 0,025 | 0,281 |
| Zentraler, exakt offsetfreier Indikator | 2,579 | 17,229 |
| Degradationsseitiger, exakt offsetfreier Indikator | 1,040 | 12,108 |

Die hohen Werte sind Ausgaben unbeschränkter linearer Indikatoren. Sie sind keine plausiblen physikalischen Schätzergebnisse. Der exakt offsetfreie Einzelpunktindikator beseitigt die additive Offsetwirkung an diesem Kanal, verstärkt aber Modellabweichungen stark. Bei kombinierten Absenkungen beträgt der mediane relative Fehler der zentral linearisierten Sensorantwort rund 7,85 % bei 1 % und 12,48 % bei 3 %. Mit 24 separaten Phase-3-Fällen liegen die rauschfreien Flow-MAE bei 0,294 pp mit zentraler bekannter-Offset-Gewichtung und 15,847 pp mit zentraler Offsetprojektion. Die degradationsseitigen Ableitungen helfen in diesen Gruppen, beseitigen aber die Verstärkung nicht.

## Transfer auf DS05

Die 390 Flüge, äußeren LOEO-Folds und Punktbudgets stammen aus Phase 4.2. Die S4-Punktlisten bei Budget acht bleiben fix. Die äußere Ridge-Antwort wurde reproduziert. Die Kovarianzen und alternative Sensitivitäten kommen aus jeweils fünf inneren Engine-Auslassungen. In der folgenden Tabelle ist die Health-SD in pp der DS05-Skala angegeben. Die Konditionszahl verwendet die foldlokalen Health-Skalen. Mediane werden pro Spalte gebildet.

| Acht S4-Punkte, korrelierte Arbeitskovarianz | Konditionszahl | Flow-SD (pp) | Fehlerkorrelation |
|---|---:|---:|---:|
| Vollständig, Offset bekannt | 1,38 | 0,222 | +0,047 |
| Vollständig, Offset frei | 10,99 | 1,713 | −0,953 |
| Vollständig, Offset geschrumpft | 1,90 | 0,223 | +0,032 |
| Ohne Nc | 11,19 | 1,755 | −0,955 |

Die Flow-SD steigt nach Freigabe des Offsets im medianen **gepaarten Verhältnis** um Faktor 7,33. Mit diagonaler Sensorgewichtung bleiben 7,2 % der Information in der schwächsten Richtung erhalten. Mit korrelierter Sensorgewichtung sind es 1,7 %. Die zu den Health-Koordinaten gehörenden diagonalen Informationsanteile bleiben dort zu 75,1 % für Efficiency und zu 22,7 % für Flow erhalten. Der leichte Vorsprung der vollständigen Offsetprojektion gegenüber dem Weglassen von Nc zeigt, dass die Unterschiede zwischen Betriebspunkten einen kleinen unabhängigen Nc-Beitrag tragen. Rang zwei mit nur Nc über mehrere Punkte liefert ebenfalls keinen brauchbaren Einzelschätzer. Die mediane rechnerische Flow-SD beträgt bei acht Punkten und freiem Offset rund 21,7 pp.

### Modellstabilität und empirische Kontraste

Die exakten Gewichte erfüllen auf dem eigenen lokalen Design die Sollantworten 1 für den interessierenden und 0 für den jeweils anderen Health-Parameter. Der Offsetterm verschwindet beim exakten Indikator. Dies ist eine algebraische Eigenschaft. Ersetzt man das Design durch die aus einer anderen inneren Trainingspopulation geschätzte Antwort, liegt das 90. Perzentil der absoluten Kreuzsensitivität **Efficiency → Flow** bei 0,387 für den offsetfreien und 0,016 für den bekannten-Offset-Indikator. Für **Flow → Efficiency** sind es 0,293 und 0,035. Die Zahlen messen vorzeichenlose Abweichungen in skalierten Koordinaten. Die Offset-Spalte bleibt wegen derselben kontaminierten Messkoordinate fast vollständig unterdrückt. Die beiden Health-Schätzfehler sind im angenommenen linearen Modell trotzdem stark negativ korreliert.

| Acht S4-Punkte, ungestört · 689 historische W-gestützte Flow-Paare | Richtung korrekt | Flow-Kontrast-MAE (pp) | Efficiency-Anker-MAE (pp) |
|---|---:|---:|---:|
| Direktes R aus den Healthy-Reference-Residuen | 658 | 0,515 | 0,190 |
| Lineare Indikatoren, Offset als null behandelt | 689 | 0,108 | 0,055 |
| Lineare Indikatoren, ohne Nc | 523 | 2,002 | 0,368 |
| Lineare Indikatoren, Nc mit freier Offsetprojektion | 530 | 1,951 | 0,358 |
| Exakte, beschränkte Inversion, freier Offset | 508 | 1,355 | 0,237 |
| Exakte, beschränkte Inversion, geschrumpfter Offset | 687 | 0,192 | 0,064 |

Bei den 355 archivierten Efficiency-Kontrasten senkt der bekannte-Offset-Indikator den Flow-Anker-MAE von 0,519 auf 0,109 pp und behält die 355 richtigen Richtungen. Der offsetfreie Indikator erreicht 336 Richtungen und einen Flow-Anker-MAE von 1,826 pp. Auf den 26 schwierigen historischen W-Zeilenpaaren erreicht der bekannte-Offset-Indikator 26 Richtungen. Der offsetfreie Indikator erreicht 10, ebenso die exakte freie Inversion. Das direkte R erreicht 0 mit Nc bzw. 14 ohne Nc. Die 816 ursprünglichen Zeilenverknüpfungen bleiben dabei erhalten. Die archivierten Paare nutzen Flüge teils mehrfach und wurden anhand bestimmter Zielabstände ausgewählt.

`sensor_signal_associations.csv` liefert deskriptive Spearman-Korrelationen der W-zentrierten Residualmittel je Kanal und Ziel. Sie erlauben einen Rohsignalvergleich. `diagnostic_indicator_weights.csv` enthält die marginal über die gewählten Zeilen zusammengefassten linearen Koeffizienten, und die Zeilentabelle ergänzt die genauen nativen Koeffizienten für 36 vorab festgelegte Engine-/Flug-/Budgetkombinationen. Die Rechenregeln und Fehler der offsetbewussten Inversion sind im [OFFSET_AWARE_INVERSE_REPORT.md](OFFSET_AWARE_INVERSE_REPORT.md) dokumentiert.

## Wissenschaftliche Einordnung

Das Schur-Komplement, die Minimum-Varianz-Gewichte und die Projektionsdarstellung sind etablierte lineare Methoden. Die Gegenüberstellung von schwächster Information, Offsetanfälligkeit und gehaltenen Engine-Kontrasten ist ein empirisches Ergebnis dieser Studie. Die DS05-Sensitivitäten können statistische Unterschiede zwischen den sechs simulierten Degradationsverläufen aufnehmen. Deshalb sind sie ohne unabhängige kontrollierte Variation keine validierten thermodynamischen Ableitungen. Für Phase 5.2 ist ein kompakter struktureller Vorwärtsmodell-Pilot vertretbar, wenn Offsetinformation und Rückfall auf robuste direkte Modelle von Anfang an mitgeprüft werden.
