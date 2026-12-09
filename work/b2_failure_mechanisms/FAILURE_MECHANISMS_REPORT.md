# DS05-Fehlermechanismen und Machbarkeit einer gemeinsamen HPC-Schätzung

**Masterarbeit B2 · Phase 4.1 · 5. Dezember 2026**

**Bei acht Messpunkten stammt der kleine Flow-Vorteil von S5 vor allem aus Engine 5 und wenigen stark degradierten Flügen.** In den 26 schwierigen historischen Paaren weist das Nc-Residual meist in die erwartete Richtung. Trotzdem ordnen die getrennten R-Modelle kein Paar richtig. Ein diagnostisches gemeinsames Modell für beide Paarseiten ordnet 21 von 26 richtig. Zusammen mit der lückenhaften lokalen Zielabdeckung spricht das dafür, Fold-Effekte und Referenzabweichungen getrennt zu prüfen, bevor eine inverse Methode bewertet wird.

## Datengrundlage

Die Auswertung verwendet denselben archivierten Kandidatenpool aus 390 Flügen und 24.960 Messpunkten der sechs Development-Engines. S4 und S5 werden ausschließlich anhand der vorhandenen Phase-4-Flugprognosen verglichen. Es wurden weder neue Auswahlregeln gesucht noch die Sensorstörungen neu gezogen. Die einzige zusätzliche RF-Kontrolle bewertet die beiden Seiten historischer Paare mit demselben, auf den jeweils anderen vier Engines trainierten Modell. Die Forest-Einstellungen bleiben unverändert. Separate globale Ridge-Modelle prüfen die Machbarkeit des Vorwärtsproblems. Es wurde keine inverse Parameterschätzung durchgeführt.

In den Ergebnistabellen stehen die Health-Fehler im ursprünglichen DS05-Modifikatorformat. Der Bericht gibt sie gegebenenfalls in Prozentpunkten (pp) an. Nc-Roh- und Residualdifferenzen sind in rpm angegeben. Sensor- und Flugzustandseinflüsse werden hier im simulierten Daten- und Modellrahmen untersucht.

## 1. Gepaarter Vergleich S4 gegen S5

Für jeden Flug, jedes Budget, jede Sensorvariante und jede archivierte Störziehung gilt die Differenz `|Fehler S5| − |Fehler S4|`. Ein negativer Wert begünstigt S5. Störreplikationen werden für deskriptive Teilgruppentabellen zuerst je Flug gemittelt. Das primäre Makroergebnis gewichtet alle sechs Engines gleich. Weglassen einer Engine ändert nur die Ergebnisaggregation. Dafür wurden keine Modelle erneut trainiert.

| Messpunkte · volle Sensorik | Δ Efficiency-MAE (pp) | Δ Flow-MAE (pp) | Δ Flow ohne Engine 5 (pp), nur diagnostisch |
|---:|---:|---:|---:|
| 4 | +0,00026 | −0,00770 | −0,00311 |
| 8 | +0,00091 | −0,00302 | +0,00276 |
| 16 | +0,00106 | −0,00265 | +0,00429 |

Bei Budget acht verbessert S5 den Flow-MAE in drei Engines. Engine 5 verbessert sich von 0,19876 auf 0,16683 pp. Ihr Beitrag zum Makro-Δ beträgt **−0,00532 pp**, also 176 % des Netto-Gewinns. In Engines 1–3 steigt der Flow-Fehler, wodurch sich die Beiträge teilweise aufheben. Das Weglassen von Engine 5 kehrt den Unterschied für acht und 16 Messpunkte um. Bei vier Punkten bleibt ein kleiner Vorteil erhalten. Auf den 390 Flügen ist der Median der gepaarten Flow-Differenz bei Budget acht +0,00015 pp. Das 5.–95. Perzentil reicht von −0,05950 bis +0,08596 pp. S5 verbessert 188 Flüge.

| Saubere volle Sensorik, Budget 8 · Flow-Teilgruppe | Flüge | Mittlere Δ (pp) | Median Δ (pp) |
|---|---:|---:|---:|
| Stark · Istwert ≤ −0,04 | 10 | −0,21640 | −0,12255 |
| Übrige Degradation | 380 | +0,00260 | +0,00018 |
| Innerhalb des marginalen Flow-Trainingsbereichs | 384 | −0,00121 | +0,00018 |
| Mehrheit der Kandidaten mit lokalem Zielpaar- und W-Support | 309 | +0,00271 | +0,00011 |
| Drei Fälle unterhalb des Flow-Trainingsminimums | 3 | −0,2337 | −0,1964 |

Damit konzentriert sich der Nutzen auf wenige stärkere und schwächer abgedeckte Fälle. Der kleine In-Range-Gewinn in der marginalen Achsenprüfung verschwindet bei der gemeinsamen Zielpaarprüfung in der besser abgedeckten Fluggruppe. Die zehn starken Fälle stammen ausschließlich aus Engines 5 und 6. Für Efficiency steigt ihr mittlerer Fehler bei Budget acht zugleich um 0,052 pp. Die Strata für Betriebsabdeckung werten die historische Referenzgrenze pro Kandidat aus. Bei 356 Flügen mit höchstens acht referenzschwachen Kandidaten liegt die mittlere Flow-Differenz bei −0,0060 pp. Bei 33 Flügen mit neun bis 32 liegt sie bei +0,0187 pp. Die Informationsabdeckung von S5 wird separat nach Budget und Ausfall geführt. Bei acht Punkten hat das vollständige Modell auf allen 390 Flügen genügend Kandidaten, ohne Nc fehlen sie bei sechs Flügen von Engine 6.

Bei den archivierten Nc-Störungen bleibt der Flow-Vorteil von S5 gegenüber S4 bei Budget acht im Bereich von −0,0011 bis −0,0075 pp. Der Efficiency-Fehler steigt in jeder dieser Bedingungen. Die geringe Differenz zwischen S4 und S5 unter einem starken Offset kann neben dem großen absoluten Fehler stehen. Beispielsweise liegen bei 0,5 % Flugoffset beide Flow-MAE-Werte nahe 0,42 pp. Die Ergebnisse begründen keine allgemeine Überlegenheit der Informationsauswahl.

## 2. Die 26 historischen Flow-Kontraste

Die 26 Paar-IDs und alle **816 ursprünglichen W-gematchten Zeilenverknüpfungen** blieben unverändert. Beide ursprünglichen Matching-Richtungen gehen gleichgewichtet ein. Die tatsächliche Flow-Differenz B minus A ist in allen Paaren negativ und reicht von −1,189 bis −0,513 pp. Die Efficiency-Differenz als Anker liegt zwischen −0,094 und +0,091 pp. Der mittlere W-Abstand beträgt 0,251 in den jeweiligen standardisierten W-Räumen. Alle Paare erfüllen zusätzlich die archivierte Bedingung für ähnliche relative Zykluspositionen. Die mittlere Abweichung der Paare ist damit nur innerhalb dieses schon eingeschränkten Bereichs zu interpretieren.

| Vergleich auf denselben Paar-IDs | Flow-Richtung richtig | Flow-Kontrast-MAE (pp) | Efficiency-Anker-MAE (pp) |
|---|---:|---:|---:|
| Historische W-Zeilen · R vollständig, getrennte LOEO-Modelle | 0/26 | 0,835 | 0,033 |
| Historische W-Zeilen · neu trainiert ohne Nc | 14/26 | 0,635 | 0,074 |
| Selektierte Flugmittel · vollständig, S4 mit acht Punkten | 1/26 | 0,817 | 0,055 |
| Selektierte Flugmittel · vollständig, S5 mit acht Punkten | 1/26 | 0,825 | 0,046 |
| Selektierte Flugmittel · ohne Nc, S4 mit acht Punkten | 15/26 | 0,710 | 0,087 |
| Selektierte Flugmittel · ohne Nc, S5 mit acht Punkten | 12/26 | 0,696 | 0,105 |
| Gleiche W-Zeilen · gemeinsamer Forest und gemeinsame Referenz | 21/26 | 0,663 | 0,042 |
| Gleiche W-Zeilen · gemeinsamer Forest, ursprüngliche getrennte Referenzen | 20/26 | 0,655 | 0,034 |
| Gleiche W-Zeilen · gemeinsamer Forest und Referenz, Nc paarweise gleichgesetzt | 19/26 | 0,655 | 0,087 |

Für selektierte Flugmittel werden die historischen Flug-IDs verwendet. Die ausgewählten Zeilen sind dabei nicht erneut gegeneinander W-gematcht. Im gemeinsamen Modell sind beide Engines eines Paares vollständig aus Training und gesunder Referenz ausgeschlossen. Vier verschiedene Engine-Paarungen bedingen vier gemeinsame Trainingsgruppen. Zusätzlich wurde für jede Gruppe ein reduziertes Modell ohne Nc angepasst. Die Variante mit ursprünglichen getrennten Referenzen verändert nur die Referenzierung der Eingaben desselben gemeinsamen Forests. Sie dient als Diagnose und kann Referenzzeilen der jeweils anderen Paar-Engine enthalten. Das künstliche Gleichsetzen der zwei Nc-Residuen hält den Forest fest, kann aber Sensorzustände erzeugen, die so im Trainingsraum nicht gemeinsam vorkommen.

**Die Richtung des gemessenen Nc-Residuals erklärt das durchgängige Versagen des getrennten R-Modells nicht.** Das rohe Nc-Delta stimmt in 19 von 26 Fällen mit dem aus pyCycle erwarteten negativen Flow-Zusammenhang überein, das Delta nach Referenzierung in 22 von 26. Sein Pearson-r mit dem tatsächlichen Flow-Delta beträgt −0,279. Da alle wahren Deltas dasselbe Vorzeichen haben, ist die Richtungskonkordanz nur eine begrenzte Plausibilitätskontrolle. Nc, Wf, Ps30 und P40 zeigen die größten typischen absoluten Residualkontraste relativ zur Trainingsstreuung. Diese Größen benennen unterscheidende Signale. Sie quantifizieren keinen kausalen Anteil am Vorhersagefehler.

Der Sprung von 0/26 auf 20/26 bei gleicher historischer Referenzierung und einem gemeinsamen Forest spricht für Unterschiede im Mapping bzw. in der Kalibrierung der getrennten Fold-Modelle. Die gemeinsame Kontrolle ändert zugleich die Trainingspopulation von fünf auf vier Engines. Welcher Anteil allein auf eine additive Fold-Verschiebung entfällt, kann der Versuch nicht isolieren. Auch das Weglassen von Nc ändert die gelernte Abbildung. Es kann einen Teil der Fehlordnung abschwächen, während der Ankerfehler steigt und die Gesamtleistung im vollständigen DS05-Flugpool abnimmt.

25 Paare enthalten Engine 1 auf Seite A. Deren genaue historische Matching-Endpunkte liegen in ihrem äußeren Fold sämtlich außerhalb des gewählten gemeinsamen lokalen W-/Zielpaar-Supports. Insgesamt sind nur 3,1 % der A-Endpunkte gegenüber 85,5 % der B-Endpunkte gemeinsam abgedeckt, gemittelt über die Paare und die ursprünglichen Richtungen. Die historische Healthy Reference kennzeichnet dagegen durchschnittlich weniger als 0,5 % der gematchten Endpunkte als referenzschwach. Ähnliche Betriebsbedingungen und wenig Referenzextrapolation können somit neben schlechter gemeinsamer Zielabdeckung bestehen. Die 26 Paare umfassen nur 30 verschiedene Flüge. Ihre Ergebnisse sind abhängig und auf wenige Engine-Kombinationen konzentriert.

## 3. Healthy-Reference-Offsets

Um das Referenzfenster zu isolieren, werden dieselben frühen Kandidaten aus Flugzyklen 1–5 pro Engine mit Referenzen aus den ersten 5, 10 und 15 Zyklen verglichen. Die ausgelassene Engine trägt zu keiner dieser Referenzen bei. Zusätzlich wurden jeder der fünf Referenzpartner einzeln und alle fünf Varianten mit je einem weggelassenen Referenzpartner auf denselben frühen Betriebsbedingungen ausgewertet. Für die W-Strata gelten Quartilsgrenzen der frühen Trainingsdaten. Mittlere und mediane Residuen werden für alle 14 Sensoren berichtet. Die frühen Abschnitte dienen als ungefähr gesunder Bezug und können bereits simulierte Veränderungen enthalten.

| Engine | Mittleres frühes Nc-Residual, Fenster 5 / 10 / 15 (rpm) | Später Flow-Bias bei Fenster 10 (pp) |
|---:|---:|---:|
| 1 | −3,94 / −1,55 / −0,50 | −0,60 |
| 2 | −18,42 / −12,84 / −7,31 | +0,16 |
| 3 | −3,78 / −1,95 / −0,90 | +0,04 |
| 4 | +1,99 / −0,79 / +0,52 | +0,33 |
| 5 | +5,29 / +0,37 / +1,40 | +1,00 |
| 6 | +9,83 / +5,00 / +6,92 | +1,14 |

Die späteren Biaswerte stammen aus den früheren, fensterspezifisch trainierten R-Modellen. Pro Engine gehen die zehn archivierten Flüge aus den letzten 15 % der Zyklusspanne ein. Bei Engine 6 reicht das frühe mittlere Nc-Residual mit der Zehn-Zyklen-Referenz über die Fünf-Variantenkontrolle vom Weglassen eines Partners von −5,17 bis +5,22 rpm. Bei Engine 2 reicht es in den vier Höhenquartilen von +0,36 bis −18,57 rpm. Die frühen Residuen hängen daher sowohl von der Referenzzusammensetzung als auch vom Betriebsbereich ab. Sie lassen sich mit diesen Daten keiner konstanten realen Sensorverschiebung zuordnen.

Die deskriptive Korrelation zwischen frühem mittlerem Nc-Residual und späterem Flow-Bias über sechs Engines liegt bei Pearson r = 0,646, 0,458 und 0,585 für die Fenster 5, 10 und 15. Beim Zehn-Zyklen-Fenster reicht r bei rein diagnostischem Weglassen je einer Engine von 0,166 bis 0,778. Das Vorzeichen bleibt hier positiv, seine Stärke ist unsicher. Ein auf frühen Beobachtungen eines neu eingesetzten Triebwerks kalibrierter Offset wäre ein eigenes, nicht mehr vollständig unbeobachtetes Anwendungsszenario. Für diesen Bericht wurde keine solche Kalibrierung in die Zero-Shot-Vorhersagen eingesetzt.

## 4. Machbarkeit eines gemeinsamen Vorwärtsmodells

Untersucht werden eine Ridge-Baseline mit W, zwei Ein-Ziel-Modelle sowie ein Modell mit beiden Health-Modifikatoren. Alle verwenden dieselben bis quadratischen W-Terme, die Health-Modelle zusätzlich lineare Health-Terme und W×Health-Interaktionen. Ridge α = 1 wurde fest vorgegeben. W, Gesundheitsziele und Sensorresiduen sind innerhalb des jeweiligen Trainingsfolds skaliert. Zielwerte ausgelassener Engines werden hier ausschließlich als diagnostisch vorgegebene Eingaben verwendet. Die Modelle besitzen keine Intercepts für die ausgelassenen Engines.

Zusätzlich zu den sechs äußeren LOEO-Folds wurden **30 innere Engine-Auslasskontrollen** durchgeführt. In jedem inneren Fold fehlen die äußere und die innere Engine aus Regression und gesunder Referenz. Für die vier inneren Trainings-Engines wird jede Trainingsengine gegenüber den anderen drei referenziert. Damit bleibt die Sensitivitätsprüfung unabhängig von Residuen, deren Referenz die gerade geprüfte Engine enthalten könnte.

### Vorwärtsfehler und inkrementelle Zielinformation

| Evaluationsbereich · 14 Sensoren | Nur W | W + Efficiency | W + Flow | W + beide |
|---|---:|---:|---:|---:|
| Äußere LOEO-Folds | 0,816 | 0,777 | 0,819 | 0,774 |
| Innere Engine-Auslasskontrollen | 0,787 | 0,755 | 0,805 | 0,777 |
| Äußere Folds · lokal W und Zielpaar abgedeckt | 0,735 | 0,710 | 0,719 | 0,705 |
| Äußere Folds · W oder Zielpaar außerhalb lokaler Abdeckung | 1,052 | 0,967 | 1,076 | 0,958 |

Angegeben ist der Mittelwert des normierten Sensor-RMSE über die Evaluationsfolds. Normiert wird durch die Sensorresidual-Standardabweichungen der jeweiligen Trainingsdaten. Das gemeinsame Modell ist bei allen Sensoren in 26 von 30 inneren Kontrollen besser als W allein und in 19 von 30 besser als W + Efficiency. Die Verluste in den übrigen Fällen überwiegen gegenüber W + Efficiency im Durchschnitt. Ohne Nc steigt der mittlere innere RMSE von 0,748 mit Efficiency allein auf 0,784 mit beiden Zielen. Die Ridge-Modelle schätzen die Sensorausgänge getrennt. Das Weglassen von Nc ändert daher nur die bewerteten Kanäle und die gemeinsame Sensitivitätsmatrix, nicht die Fits der übrigen Kanäle.

Für Nc selbst sinkt der mittlere innere normierte RMSE von 0,790 mit W auf 0,680 mit beiden Zielen. W + Flow allein erreicht 0,723. Ps30 und Wf zeigen dagegen im inneren Mittel beim gemeinsamen Modell einen höheren RMSE als mit W allein. Zudem steigt der volle Vorwärtsfehler bei äußerer Engine 6 von 1,030 mit W auf 1,077 mit beiden Zielen. Sensorvorhersage mit vorgegebenen Health-Werten ist damit teilweise machbar. Der Zusatznutzen der unabhängigen zweiten Zielrichtung ist jenseits von Nc schwach oder ungleich verteilt.

### Abdeckung und Stabilität der Antwortspalten

Für jeden äußeren Kandidaten dienen 512 Nachbarn in W aus den fünf Trainings-Engines als Vergleich. Die konvexe Hülle ihrer beobachteten Zielpaare ist eine notwendige interpolative Plausibilitätsprüfung. Sie füllt Zwischenräume zwischen Degradationstrajektorien und garantiert weder dichte Unterstützung noch unabhängige Parameteranregung. Der Bericht verwendet die archivierte W-Distanzgrenze und vergleicht zusätzlich die Entfernung zum nächsten tatsächlich beobachteten Zielpaar. Die Phase-4-Diagnose der partiellen Zielvariation und der lokalen Antwortstabilität bleibt als eigene Kontrolle erhalten.

| Äußere Engine | W und wahres Zielpaar lokal abgedeckt | Stabile globale Antwortspalten mit Nc | Ohne Nc |
|---:|---:|---:|---:|
| 1 | 48,3 % | 100,0 % | 99,2 % |
| 2 | 87,3 % | 100,0 % | 62,8 % |
| 3 | 97,3 % | 88,8 % | 54,3 % |
| 4 | 86,0 % | 100,0 % | 97,0 % |
| 5 | 74,2 % | 99,1 % | 35,8 % |
| 6 | 66,9 % | 52,4 % | 14,3 % |

Das kombinierte Abdeckungsmerkmal trifft auf 76,7 % der Stichprobenzeilen zu. Mit Nc sind 90,0 % der globalen Antwortspalten unter Engine-Auslassung gemäß Kosinus ≥ 0,7 und relativer Abweichung ≤ 0,75 stabil. Ohne Nc sind es 60,6 %. Die Sensitivitätsnorm verwendet eine positiv definite, aus Trainingsfehlern geschätzte Shrinkage-Kovarianz. Diese enthält auch Modell- und Referenzabweichungen. Der numerische Rang ist zwar überall zwei. Die kleinste gewichtete Singularzahl fällt jedoch in Engine 4 ohne Nc im Median von 1,783 auf 0,119. Die modellierten Nc-Antworten haben überall ein positives Vorzeichen für Efficiency und ein negatives für Flow. Dies ist eine empirische Eigenschaft der globalen Regression im geprüften Bereich. Die alten lokalen Schätzungen und die äußeren Fehler zeigen weiterhin Unterschiede nach Betriebs- und Zielbereich.

Der Abdeckungstest verwendet die wahren Ziele ausgelassener Engines nur für diese rückblickende Diagnose. Ein späterer Schätzer könnte für beobachtete Betriebsbedingungen eine **aus Training gebildete Menge zulässiger gemeinsamer Zielpaare** verwenden. Er darf die wahren Werte der ausgelassenen Engine weder zur Auswahl der Fälle noch zur Initialisierung, Anpassung oder Bereichsbegrenzung nutzen.

## 5. Wissenschaftliche Entscheidung

1. **Warum bleibt der S5-Zusatznutzen klein?** S4 verwendet bereits eine wirksame Abdeckungsregel. Der Gewinn gegenüber S4 entsteht überproportional bei einigen starken Fällen, insbesondere in Engine 5. Median und besser abgedeckte Flüge zeigen keinen allgemeinen Vorteil.
2. **Welche Offsets sind belegt?** Die frühen Residualmittel und -mediane variieren mit Engine, Referenzpartner und W-Bereich. Ein Teil der späteren Fehler ist damit assoziiert. Ein physikalischer Sensordrift als Ursache bleibt offen.
3. **Warum hilft das Entfernen von Nc in einigen schwierigen Paaren?** Es ändert das von R erlernte Mapping und damit die relativen Vorhersagen verschiedener Fold-Modelle. Die historischen Nc-Residualdifferenzen weisen überwiegend in die erwartete Richtung. Das gemeinsame Modell mit Nc ordnet mehr Paare richtig als die getrennten Modelle ohne Nc. Fehlrichtung von Nc allein erklärt den Befund daher nicht.
4. **Welche Mechanismen lassen sich begrenzen?** Mangelnde Healthy-W-Abdeckung erklärt die 26 Fälle kaum. Die lokale Abdeckung des Zielpaars ist häufig asymmetrisch. Getrennte Fold-Modelle liefern bei vergleichbaren W-Zuständen unterschiedliche Fehler. Der Offset der Referenz und die gemeinsame Zielkorrelation können die gelernte Abbildung zusätzlich beeinflussen.
5. **Welche Ursachen bleiben offen?** Die Daten trennen echten Sensoroffset, frühe Degradation, unvollständig modellierte Betriebsabhängigkeit und allgemeine Modellkalibrierung nicht vollständig. Die diagnostische gemeinsame Modellkontrolle ändert zugleich die Trainingspopulation und belegt keine allgemeine Kausalität.
6. **Ein kleiner Joint-Inverse-Pilot ist sinnvoll, sofern er vom Trainingssupport begrenzt wird.** Mit Nc gibt es übertragbare Vorwärtsinformation und stabile Achsen in Teilen des Betriebsbereichs. Der Pilot sollte gemeinsame Schätzungen im aus Trainingsdaten gestützten Zielbereich testen, schwach gestützte Fälle vorab erkennbar markieren und Resultate für alle sechs Engines inklusive Fehlschlägen berichten. Das Kriterium für Erfolg ist eine bessere getrennte Schätzung gegenüber dem bisherigen R-Flugmittel und einem einfachen Fold-Kalibrierungskontrollversuch. Vorwärtsfehler allein genügen dafür nicht.
7. **Bei schwacher Zielabdeckung sind einfachere Verfahren vorzuziehen.** Geeignet sind eine konservative Flow-Rangschätzung innerhalb gestützter Bereiche, eine getrennt ausgewiesene Kalibrierung anhand verfügbarer früher Flüge und eine zusätzliche kontrollierte Simulation entkoppelter Health-Variationen. Eine starke gemeinsame Trajektorienannahme sollte als Prior getestet werden. Ihr Beitrag ist getrennt von beobachtbarer Sensorinformation auszuweisen.

Die Ergebnisse verwenden ausschließlich die archivierten Development-Daten. Die offiziellen DS05-Testdaten, neue pyCycle-Läufe und eine neue neuronale Architektur waren nicht Teil der Prüfung.

## Reproduzierbarkeit

Alle Auswertungen und Grafiken liegen in `work/b2_failure_mechanisms`. `AUSFUEHRUNG.md` beschreibt Eingaben, Befehle und die Trennung von Primärauswertung und diagnostischen Kontrollen.
