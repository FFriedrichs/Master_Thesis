# Phase 6.3a · Hilft die Kalibrierung bei der getrennten HPC-Diagnose?

**Bedingtes Go als Methodenstudie.** Mit sechs Messkanälen senkte die zusätzliche simulierte Nc-Kalibrierung in allen sechs gestörten Paaren beide absoluten Faktorfehler. Der mittlere Durchsatzfehler sank von 0,34057 auf 0,02708 Faktor-Prozentpunkte. Die zwei falschen Ablehnungen blieben bestehen. Auf den vier gemeinsam zulässigen Paaren stieg der mittlere absolute Brennstofffehler um rund 21 %. Eine bessere Trennung der Faktoren und eine bessere Vorhersage jeder einzelnen Folge sind unterschiedliche Prüffragen.

[Versuchsplan](PHASE63A_PROTOCOL.md) · [Methodik](INTEGRATED_METHODOLOGY.md) · [Herleitung als PDF](INTEGRATED_DERIVATIONS.pdf) · [Schnittstellen und DS05](MODEL_INTERFACE_AUDIT.md) · [Reproduktion](AUSFUEHRUNG.md)

## Kontrollierter Vergleich

Die drei Bezugspunkte verwenden die inneren Faktoren (0,99 / 0,99) und dieselben Schubforderungen wie 6.2b. Die verdeckten Wahrheiten sind die zuvor nichtlinear gerechneten positiven Tangentialschritte mit Radius 0,001. Das entspricht 0,1 Faktor-pp Abstand vom Schätzstart. Die Richtung ist gezielt gewählt. Der Schätzer kennt nur das lokale Sensormodell, die Messungen und gegebenenfalls das Kalibriersignal.

| Punkt | Sollschub in lbf | Verdeckte Faktoren, gerundet | Wahre Reserve in K | Wahre Reserve in lbf |
|---|---:|---|---:|---:|
| START | 16359,5424 | 0,989803 / 0,990980 | 0,000064 | 0,002416 |
| STEIG_MITTEL | 8703,1760 | 0,989803 / 0,990980 | 0,000072 | 0,001239 |
| STEIG_TEILLAST | 5421,1299 | 0,989798 / 0,990979 | 187,28892 | 3281,97264 |

Die beiden ersten **Zentren** liegen am aktiven Limit. Die beiden **Wahrheiten** liegen knapp auf der zulässigen Seite, außerhalb beider Nullzonen. Alle drei Wahrheiten sind zulässig. Eine bedingte Fehlfreigaberate bei wahrem Defizit ist damit nicht schätzbar.

Je Zentrum werden eine saubere Messung und zwei gegenläufige Rauschrealisierungen desselben Zufallsvektors verwendet. Im gestörten Fall beträgt der wahre Gain +0,2 %. Die synthetische Sensor-SD beträgt jeweils 0,01 % des Referenzsignals. Der zusätzliche unabhängige Gain-Messwert hat eine hypothetische SD von 0,01 %. Die beiden Fits eines Vergleichs erhalten dieselben Sensordaten. Mit sechs und sieben Kanälen sowie dem separaten Biasversuch entstehen aus neun Beobachtungsvektoren 42 Fits. Die Wiederholungen sind abhängig.

![Gepaarte Diagnose- und Reservefehler nach Flugpunkt](figures/paired.png)

## Primärbefund mit sechs Kanälen

Mittlere absolute Fehler. Ein Faktor-pp entspricht einer Änderung um 0,01 im Kartenmultiplikator. Die Projektion bleibt für beide Methoden auf derselben freien schwachen Achse. Die letzte Spalte bezieht sich auf den Brennstoffstrom am gemeinsamen Sollschub.

| Methode | Effizienz pp | Durchsatz pp | Schwache Projektion | M_T in K | M_F in lbf | Brennstoff in mg/s |
|---|---:|---:|---:|---:|---:|---:|
| Gain frei | 0,06318 | 0,34057 | 0,34636 | 0,05287 | 1,44721 | 9,890 |
| Mit Kalibrierung | 0,00548 | 0,02708 | 0,02763 | 0,04057 | 1,13083 | 11,981 |
| Umfang je Methode | 6 | 6 | 6 | 6 | 6 | 4 |

Bei der jeweiligen eigenen schwachen Achse beträgt der mittlere absolute kalibrierte Fehler 0,02762. Vier der sechs freien Fits erreichen die Durchsatzgrenze, kein kalibrierter Fit erreicht eine Grenze. Der beobachtete Vorteil hängt damit auch vom gewählten zulässigen Suchbereich ab.

- Bei START und STEIG_MITTEL werden beide Reserven in beiden Rauschrichtungen genauer. Die freie Inversion hat hier im Mittel jeweils genau 0,500 pp Durchsatzfehler, weil sie gegenüberliegende Boxgrenzen erreicht.
- Bei STEIG_TEILLAST verbessert sich der Durchsatz von 0,02171 auf 0,00476 pp. Der Temperaturfehler wächst geringfügig von 0,00590 auf 0,00627 K. Der Schubfehler sinkt von 0,11099 auf 0,10439 lbf.
- Unter den vier vergleichbaren Brennstoffpaaren steigt der Fehler im positiven Fall bei START von 23,21 auf 28,88 mg/s und bei STEIG_MITTEL von 13,15 auf 16,15 mg/s. In Teillast sinkt er in beiden Fällen leicht. Die gegenläufigen Änderungen von Effizienz und Durchsatz können sich in der Verbrauchsantwort unterschiedlich kompensieren. Das ist ein Fehler der Verbrauchsschätzung und keine zusätzliche Betriebsstrafe.

## Zulässigkeit und zusätzlicher Näherungsfehler

A bezeichnet die simulierte Wahrheit, B das direkt abgeglichene Modell am geschätzten Paar und C die vom Zentrum aus linear prognostizierte Klasse. Die getrennten Nullzonen betragen ±10⁻⁵ °R und ±10⁻⁷ des Sollschubs. Beide in der Nullzone bedeuten aktiv und zulässig. Uneinheitliche Klassen bleiben offen.

| Vergleich | N | Treffer | Falsche Ablehnung | Falsche Freigabe | Offen |
|---|---:|---:|---:|---:|---:|
| A→B primär, frei | 6 | 4 | 2 | 0 | 0 |
| A→B primär, kalibriert | 6 | 4 | 2 | 0 | 0 |
| A→B insgesamt | 42 | 34 | 8 | 0 | 0 |
| B→C insgesamt | 42 | 42 | 0 | 0 | 0 |

Die acht Ablehnungen betreffen dieselben zwei negativen Rauschfälle bei jeweils zwei Kanalsets und zwei Methoden. Für sie ist der geschätzte Betrieb unter 2857 °R unerreichbar. Der Brennstoffvergleich entfällt. Alle 42 Klassen sind numerisch verifiziert. Ein genereller linearer Entscheid am Rand bleibt angesichts des einseitigen Wahrheitsdesigns und der [offenen Fälle aus 6.2b](../b2_operating_margin_uncertainty/FEASIBILITY_DECISION_REPORT.md) ungesichert.

Der mittlere absolute Rest der linearen **Fehlerfortpflanzung** beträgt im Primärvergleich frei bzw. kalibriert 0,001127 bzw. 0,0000355 K und 0,03023 bzw. 0,00108 lbf. Beim Verbrauch sind es 0,349 bzw. 0,0141 mg/s. Der hiervon verschiedene Rest der **absoluten Prognose** vom Zentrum steht in center_R. Die Unterscheidung ist wesentlich, weil die verdeckte Wahrheit vom Zentrum abweicht. Zwei Zellwechsel im [Biasversuch](METHOD_ABLATION_AND_LIMITATIONS.md) kehren die Richtung der thermischen Änderung gegenüber der linearen Prognose um.

[Einzelfälle](results/cases.csv) · [Paarweise Differenzen](results/paired.csv) · [Mittelwerte und Maxima](results/summary.csv) · [Geometrie](DIAGNOSTIC_INFORMATION_AND_CONSEQUENCES.md) · [Numerische Prüfung](NUMERICAL_VERIFICATION.md) · [Wissenschaftliche Entscheidung](SCIENTIFIC_CONTRIBUTION_ASSESSMENT.md)
