# Gemeinsame inverse Schätzung der HPC-Degradation auf DS05

**Masterarbeit B2 · Phase 4.2 · 6. Dezember 2026**

**Bei vollständiger, ungestörter Sensorik gewinnt die gemeinsame inverse Schätzung mit regularisierter Sensorkovarianz deutlich.** Bei acht identischen S4-Messpunkten sinkt der Makro-MAE gegenüber dem Healthy-Reference-Random-Forest um 40,0 % für Efficiency und 53,8 % für Flow Capacity. Der Vorteil kehrt sich bei fehlendem `Nc`, bei den getesteten persistenten `Nc`-Offsets und bei diagonaler Sensorgewichtung um. Die getestete lokale Supportregel verbessert die Verlässlichkeit des Verfahrens ebenfalls nicht. Damit eignet sich die einfache kovarianzgewichtete Inversion als Referenz für vollständige, hinreichend kalibrierte Sensorik. Als allgemeine robuste Hauptmethode ist sie auf dieser Evidenz zu fragil.

## 1. Fragestellung und Versuchsdesign

DS05 simuliert zwei HPC-Kennfeldmodifikatoren. Der Pilot prüft, ob dieselbe Kombination aus Wirkungsgrad- und Flow-Modifikator die Sensorresiduen mehrerer Betriebspunkte eines Flugs erklären und dadurch beide Parameter besser rekonstruieren kann. Jeder Modifikator ist in den ausgewählten DS05-Flügen innerhalb des Flugs konstant. Ausgewertet werden 390 archivierte Development-Flüge, 65 je Engine, mit 64 archivierten Kandidaten pro Flug. Die sechs äußeren LOEO-Folds bleiben erhalten. Für Budget acht werden die archivierten S4-Zeilen für alle Varianten verwendet. Bei Budget 64 gehen alle Zeilen mit gleicher Punktgewichtung ein. S4 verwendet die Healthy-Reference-Abdeckung in W. Die Reihen bleiben bei fehlendem `Nc` und bei Störungen identisch.

| Verfahren | Modell und Verwendung |
|---|---|
| J0 | Historischer R-Forest, Mittel über 64 Punkte |
| J1 | Derselbe R-Forest, Mittel über dieselben acht S4-Punkte |
| J2 | Gemeinsame inverse Schätzung, begrenzt auf die beiden marginalen Trainingsintervalle |
| J2H | J2 mit der gemeinsamen konvexen Zielhülle der Trainingsflüge |
| J3 | Gemeinsame inverse Schätzung auf der lokalen Schnittmenge mit Prüfung der beobachteten Zielpaare und Rückfall auf J0/J1 |
| J4 | Affine Nachkalibrierung der direkten R-Flugvorhersagen |
| Diagnostische Kontrollen | Freie Inversion sowie Projektion des Trainingsmedians auf dieselbe lokale Region ohne Sensorzielterm |

### Vorwärtsmodell, Gewichtung und Kalibrierung

Das Ridge-Vorwärtsmodell aus Phase 4.1 wird mit unverändertem Alpha von 1 und denselben Termen verwendet. Es enthält lineare W-Terme, W-Quadrate, paarweise W-Produkte, beide Health-Haupteffekte und W×Health-Interaktionen. Skalierung von W, Health und Sensorresiduen erfolgt foldlokal. Die Vorhersage ist bei festem W affin im Zielpaar. Das Zielpaar pro Flug minimiert die Summe der quadrierten gewichteten Sensorabweichungen. Der Solver prüft die freie Lösung und die gesamte Polygonbegrenzung analytisch. Eine unabhängige SLSQP-Rechnung prüft repräsentative Lösungen.

Für die Healthy Reference dienen die ersten zehn Zyklen mit k = 15 und Distanzgewichtung. Die äußeren Trainingstriebwerke werden jeweils über die übrigen vier referenziert, das Validierungstriebwerk über alle fünf. Für jeden äußeren Fold werden die inneren Referenzen und Ridge-Modelle neu berechnet. Dabei wird zusätzlich je ein Trainingstriebwerk ausgelassen. Die Vorwärtsfehler dieser fünf inneren Validierungen bestimmen die Sensorkovarianz. Verglichen werden ihre Diagonale und eine feste Schrumpfung mit 85 % voller Kovarianz und 15 % Diagonale. Beide Varianten verwenden dieselben inneren Fehler. Die Kovarianz beschreibt gemeinsame Referenz- und Vorwärtsmodellfehler im DS05-Pilot. Sie ist keine empirische Kalibrierung realer Messunsicherheit.

J4 lernt je Budget und Sensorgruppe eine affine Korrektur der R-Flugmittel auf 325 inneren Out-of-Fold-Flugvorhersagen. Die Korrektur wird mit Ridge-Alpha 5 in standardisierten Zieleinheiten in Richtung Identität regularisiert. Die inneren Random Forests behalten die historischen Einstellungen mit 100 Bäumen, Tiefe 14, acht Mindestbeispielen pro Blatt und Seed 42. Für J4 und die gemeinsame Kontrolle können die gleichen 15 ungeordneten Engine-Auslasspaare erneut benutzt werden. Für ein gegebenes äußeres Triebwerk gehen nur die Prognosen der jeweils anderen, inneren Validierungsengine in die Kalibrierung und Gewichtung ein. Die 26 schwierigen Paare haben bei der Kalibrierung keine Sonderrolle.

### Supportregeln und Rückfall

Die marginale Box und die globale Hülle stammen ausschließlich aus den Zielpaaren des aktuellen Trainingsfolds. Je Messpunkt liefern die 512 nächsten Trainingszeilen in standardisiertem W eine lokale Zielhülle. Ein Punkt gilt als ausreichend in W abgedeckt, wenn er innerhalb der marginalen W-Spannen liegt und seine 512. Nachbardistanz die 95-%-Schwelle aus Trainings-Engine-Auslassungen nicht überschreitet. Wie in Phase 4 geht für diese Schwelle jede achte Zeile pro Trainingsflug ein. Die lokale Flugregion schneidet die Hüllen aller ausreichend in W abgedeckten Messpunkte. Mindestens 75 % der verwendeten, eindeutigen Messpunkte müssen dazu ausreichen. Für einen gültigen J3-Fit muss der nächste tatsächlich beobachtete Trainingszielpunkt in jedem dieser lokalen Nachbarschaftspools maximal 0,5 euklidische Einheiten entfernt sein. Dabei entsprechen die Koordinaten den jeweiligen Trainingsstandardabweichungen. Die Schwelle ist eine konservative Pilotannahme. Wird sie verletzt, reicht die W-Abdeckung nicht aus oder ist die Schnittmenge leer bzw. degeneriert, wird die budgetgleiche direkte R-Schätzung ausgegeben.

Für historische W-Matches behalten wiederholt vorkommende Zeilen ihr ursprüngliches Gewicht in der Zielfunktion. Für die geometrische Supportprüfung zählt dort jede Messzeile einmal. Alle ausgewählten Messzeilen bleiben für alle Methoden im Fit, sofern J3 eine Ausgabe akzeptiert. Eine rückblickend als abgedeckt bezeichnete Validierungsbeobachtung verwendet dagegen die wahren Zielwerte und die archivierte Phase-4.1-Diagnostik. Ein Flug erfüllt dieses Kriterium, wenn mindestens 75 % seiner verwendeten Zeilen W und das wahre Zielpaar lokal abdecken. Diese Kennzeichnung wird erst nach Abschluss der Prognosen hinzugefügt. Äußere Health-Werte, RUL, virtuelle Sensoren und Triebwerks- oder Zykluskennung dienen in keinem Schätzverfahren als Eingaben. Die offiziellen DS05-Testdaten bleiben reserviert.

## 2. Ergebnis bei vollständiger, ungestörter Sensorik

Alle Werte in der Tabelle sind Prozentpunkte des simulierten Modifikators. Die Makrokennzahlen mitteln die sechs Engine-Kennzahlen gleichgewichtet. Bias ist Schätzung minus Istwert. Ein positiver Flow-Bias entspricht hier im Mittel einer zu schwach geschätzten negativen Degradation.

| Budget | Verfahren | Eff. MAE | Eff. RMSE | Eff. Bias | Flow MAE | Flow RMSE | Flow Bias |
|---:|---|---:|---:|---:|---:|---:|---:|
| 8 | J1 Direkt R | 0,0473 | 0,0804 | −0,0120 | 0,1354 | 0,2423 | +0,0572 |
| 8 | J2 diagonal | 0,1464 | 0,2011 | −0,0784 | 0,3519 | 0,5565 | +0,0233 |
| 8 | J2 mit Kovarianz | **0,0284** | **0,0387** | −0,0117 | **0,0625** | **0,1114** | +0,0229 |
| 8 | J2H globale Hülle, Kovarianz | 0,0339 | 0,0528 | −0,0168 | 0,0772 | 0,1409 | +0,0198 |
| 8 | J3 lokale Hülle, Kovarianz | 0,0521 | 0,1099 | −0,0095 | 0,1904 | 0,4047 | +0,0894 |
| 8 | J4 Kalibrierung | 0,0515 | 0,0962 | +0,0085 | 0,1423 | 0,2854 | −0,0704 |
| 64 | J0 Direkt R | 0,0528 | 0,0831 | −0,0061 | 0,1567 | 0,2636 | +0,0626 |
| 64 | J2 diagonal | 0,1793 | 0,2286 | −0,1096 | 0,4007 | 0,6267 | +0,0492 |
| 64 | J2 mit Kovarianz | **0,0283** | **0,0387** | −0,0077 | **0,0610** | **0,1052** | +0,0153 |
| 64 | J2H globale Hülle, Kovarianz | 0,0339 | 0,0547 | −0,0129 | 0,0745 | 0,1325 | +0,0123 |
| 64 | J3 lokale Hülle, Kovarianz | 0,0512 | 0,1001 | −0,0117 | 0,1906 | 0,3825 | +0,1048 |
| 64 | J4 Kalibrierung | 0,0591 | 0,1042 | −0,0016 | 0,1455 | 0,2692 | −0,0154 |

Mit acht Messpunkten verbessert J2 mit Kovarianz den Efficiency-MAE in fünf Engines und den Flow-MAE in vier. Vier Engines verbessern sich bei beiden Zielen. Mit 64 Punkten verbessert sich Efficiency in sechs und Flow in vier Engines. Auf Flugebene verringert J2 bei acht Punkten den absoluten Fehler auf 221 von 390 Flügen für Efficiency und auf 219 von 390 für Flow. Bei 64 Punkten sind es 251 und 255. Ohne Engines 5 und 6 in der rein diagnostischen Aggregation ergibt sich bei Budget acht weiterhin eine Verbesserung von 0,0286 auf 0,0246 pp für Efficiency und von 0,0826 auf 0,0473 pp für Flow.

| Engine · 8 Punkte | J1 → J2 Efficiency-MAE (pp) | J1 → J2 Flow-MAE (pp) |
|---|---:|---:|
| 1 | 0,0294 → 0,0208 | 0,1620 → 0,0423 |
| 2 | 0,0296 → 0,0285 | 0,0436 → 0,0589 |
| 3 | 0,0236 → 0,0250 | 0,0292 → 0,0506 |
| 4 | 0,0319 → 0,0241 | 0,0958 → 0,0373 |
| 5 | 0,1080 → 0,0294 | 0,1988 → 0,0762 |
| 6 | 0,0614 → 0,0426 | 0,2828 → 0,1096 |

J4 senkt bei 64 Punkten den Flow-MAE um 7,2 %. Efficiency-MAE und die beiden RMSE-Maße steigen. J2 mit Kovarianz senkt bei 64 Punkten die MAE um 46,4 % und 61,1 % gegenüber J0. Mit ausschließlich diagonaler Gewichtung verfehlt J2 bei beiden Budgets sogar den direkten R-Vergleich. Der Kontrast zwischen den Gewichtungen ist mit korrelierten Vorwärts- und Referenzfehlern vereinbar. Der Pilot isoliert weder einen einzelnen Störmechanismus noch die optimale Schrumpfung.

### Starke Degradation, Zielabdeckung und Rückfälle

| Teilgruppe · 8 Punkte | Flüge | Direkt R Flow-MAE (pp) | J2 Flow-MAE (pp) | J3 Flow-MAE (pp) |
|---|---:|---:|---:|---:|
| Starker Flow, Engine 5 | 6 | 0,805 | 0,446 | 1,009 |
| Starker Flow, Engine 6 | 4 | 1,024 | 0,449 | 3,831 |
| Starker Flow, gesamt | 10 | 0,893 | 0,447 | 2,138 |
| Wahres Zielpaar und W rückblickend abgedeckt | 295 | 0,069 | 0,043 | 0,063 |
| Begrenzte rückblickende Abdeckung | 95 | 0,340 | 0,123 | 0,585 |

Starker Flow bedeutet HPC_flow_mod ≤ −0,04. Über diese zehn Flüge sinkt bei acht Punkten der gepoolte Efficiency-MAE von 0,468 auf 0,058 pp. Bei 64 Punkten sinkt der Flow-MAE von 1,176 auf 0,367 pp. Für den letzten Flug von Engine 5 liegt das wahre Flow-Ziel bei −7,679 pp, die marginale Trainingsgrenze bei −5,931 pp. Der Fehler kann mit dieser Boxgrenze höchstens bis auf 1,748 pp sinken. J2 erreicht genau die untere Grenze. Die anderen zwei stark negativen Engine-5-Flüge außerhalb der Box zeigen ebenfalls diese Sättigung. Drei frühe Flüge von Engine 4 überschreiten die obere Flow-Grenze geringfügig. Der frei geschätzte J2-Vergleich bleibt bei acht Punkten im Makro mit 0,0293 pp Efficiency und 0,0620 pp Flow nahe an J2 mit Box, verschiebt aber die Extrapolation außerhalb des beobachteten Bereichs. Der Median-Kontrollfit ohne Sensorzielterm liegt bei 0,321 und 0,483 pp. Die Gewinne bei sauberer Sensorik lassen sich daher durch die geprüften Parametergrenzen allein nicht erklären.

J3 akzeptiert bei voller Sensorik und Kovarianz 375 von 390 Flügen bei acht Punkten, 353 bei 64 Punkten. Die Rückfälle betreffen bei acht Punkten 15 Fälle mit zu großem Abstand zu beobachteten Zielpaaren. Bei 64 Punkten betreffen sie 34 solche Fälle und drei Fälle mit unzureichender W-Abdeckung. Unter den selben 375 akzeptierten Flügen beträgt der gepoolte Flow-MAE 0,174 pp für J3, 0,117 pp für R und 0,057 pp für J2. Auf den 353 akzeptierten Flügen bei 64 Punkten liegen die Werte bei 0,154, 0,117 und 0,052 pp. J3 weist damit auch selektiv einen höheren Flow-Fehler auf. Der letzte Flug von Engine 6 zeigt den Mechanismus: Die enge lokale Schnittmenge lässt nur geringe Flow-Verluste zu. J3 akzeptiert eine geometrisch unterstützte Schätzung, die den tatsächlichen starken Verlust verfehlt. Bei acht Punkten liegen 139 von 375 akzeptierten J3-Schätzungen (37,1 %) auf einer Grenze der lokalen Hülle. Bei J2 betrifft die marginale Boxgrenze 10,0 % der Flüge. In den vollständigen 74.880 Flugprognosen gab es keine numerischen Solverfehler.

## 3. Richtungs- und Cross-Target-Fehler

Für die 26 schwierigen Flow-Paare sind die 816 historischen Matching-Verknüpfungen identisch mit Phase 4.1. Die beiden historischen Matching-Richtungen erhalten gleiches Gewicht. Zusätzlich werden die archivierten Flugmittel getrennt ausgewertet. Für die gemeinsame Leave-Two-Engines-Out-Kontrolle werden beide Endpunkte mit einer gemeinsamen Referenz und derselben Trainingspopulation aus vier Engines bewertet. Acht-Punkt-Gruppen werden dort aus dieser gemeinsamen Referenz mit der damaligen S4-Regel gebildet. Für die gewichtete Inversion in dieser Kontrolle werden vier innere Vorwärtsfehlerfalten mit jeweils drei Trainingstriebwerken verwendet. J4 ist für die getrennten LOEO-Folds ausgewertet. In der gemeinsamen Kontrolle würde J4 einen zusätzlichen Satz entsprechender innerer Forests mit drei Trainingstriebwerken erfordern.

| Vergleich · volle Sensorik | Direkt R | J2 mit Kovarianz | J3 mit Kovarianz | J4 |
|---|---:|---:|---:|---:|
| Historische W-Zeilen, getrennte LOEO-Folds | 0/26 | **26/26** | 19/26 | 0/26 |
| Historische W-Zeilen, gemeinsames Trainingsmodell | 21/26 | **26/26** | 24/26 | – |
| Acht-Punkt-Flugmittel, getrennte LOEO-Folds | 1/26 | **26/26** | 21/26 | 0/26 |
| Acht-Punkt-Flugmittel, gemeinsames Trainingsmodell | 18/26 | **26/26** | 21/26 | – |
| 64-Punkt-Flugmittel, getrennte LOEO-Folds | 2/26 | **26/26** | 15/26 | 2/26 |
| 64-Punkt-Flugmittel, gemeinsames Trainingsmodell | 21/26 | **26/26** | 21/26 | – |

Bei den historischen W-Zeilen sinkt der mittlere absolute Flow-Kontrastfehler von 0,835 auf 0,112 pp in den getrennten Folds und von 0,663 auf 0,077 pp in der gemeinsamen Kontrolle. Das spricht dafür, dass J2 zusätzlich zur gemeinsamen Fold-Kalibrierung zur besseren Schätzung beiträgt. Der Fehler der gleichzeitig ungefähr konstant gehaltenen Efficiency steigt in den getrennten historischen Zeilen leicht von 0,033 auf 0,056 pp. In der gemeinsamen Kontrolle sinkt er leicht von 0,042 auf 0,039 pp.

Über die 689 archivierten Flow-Paare mit W-Unterstützung ordnet J2 beim Acht-Punkt-Flugmittel 689 richtig, gegenüber 658 für J1. Der Flow-Kontrastfehler sinkt von 0,515 auf 0,142 pp, der Efficiency-Ankerfehler von 0,190 auf 0,052 pp. Über 355 Efficiency-Kontraste ist die Richtung bereits in J1 durchgängig korrekt. Der Flow-Ankerfehler sinkt mit J2 von 0,519 auf 0,110 pp. Die Paare überlappen sich und wurden anhand bestimmter Zielabstände ausgewählt. Die Zahlen gelten für dieses diagnostische Archiv. Ohne `Nc` kehrt sich das Muster bei den 26 schwierigen historischen Paaren um. J2 erreicht 10/26 gegenüber 14/26 für den reduzierten direkten Forest. In der gemeinsamen Kontrolle sind es 11/26 gegenüber 19/26.

## 4. Identifizierbarkeit, Sensorrobustheit und Laufzeit

Bei acht Punkten beträgt der mediane kleinste Singulärwert des kovarianzgewichteten, durch die Wurzel der Punktzahl normierten Designs 1,55. Die mediane Konditionszahl beträgt 1,38. Ohne `Nc` sinkt der Singulärwert auf 0,19 und die Konditionszahl steigt auf 11,19. Die Stabilität gegenüber innerer Engine-Auslassung wird über den kleinsten Spaltenkosinus und die größte relative Abweichung zur äußeren Antwort bewertet. Bei den vorab aus Phase 4.1 übernommenen Grenzwerten 0,7 und 0,75 gelten 376 von 390 Flügen als stabil, ohne `Nc` 302 von 390. Die dimensionslosen Singulärwerte beziehen sich auf Trainingsstandardabweichungen der Health-Größen und auf die geschätzte Fehlergewichtung.

Für J2 mit voller Sensorik ist der gepoolte Flow-MAE der 14 Flüge mit instabilen Antwortspalten bei acht Punkten 0,251 pp, gegenüber 0,055 pp auf den 376 stabilen Flügen. Der Zusammenhang des Sensor-RMS mit dem absoluten Health-Fehler ist mäßig. Spearman-ρ beträgt 0,26 für Efficiency und 0,30 für Flow. Für den Flow-Fehler liegt der Zusammenhang mit der Konditionszahl nahe null. Die Entfernung des versuchten Zielpaars zu Trainingspaaren korreliert stärker mit dem Flow-Fehler (ρ = 0,34). Lokal akzeptierte Fehlprognosen und die Ergebnisse unter Offset belegen die Grenzen dieser Qualitätsmarker. Die Konturen der Zielfunktionskarten verbinden Zielpaare mit gleicher Zunahme des mittleren gewichteten Sensorfehlers im Quadrat. Beim letzten Flug von Engine 6 liegt das lokale J3-Minimum weit vom freien Minimum entfernt. Bei Engine 5 schneidet bereits die marginale Box den Bereich um das freie Minimum ab.

### Sensorausfall und persistente Störung

Für fehlendes `Nc` werden der Kanal und seine Kovarianzzeile und -spalte aus der Zielfunktion entfernt. Der direkte Vergleich verwendet den archivierten ohne `Nc` trainierten R-Forest. Die hypothetischen Offsets wiederholen für 0,1 % und 0,5 % die sechs archivierten Störrealisierungen von Phase 4. Pro Flug wird jeweils ein standardnormal gezogener relativer Offset mit der angegebenen Standardabweichung auf die rohe `Nc`-Messung angewandt. Er ist über alle Messpunkte dieses Flugs konstant und gegenüber dem Modell unbekannt. Die Healthy Reference bleibt fest. Die Zahlen sind Mittelwerte der sechs Störziehungen und beschreiben eine Sensitivitätsprüfung.

| Szenario · acht Punkte | R Efficiency-MAE (pp) | J2 Efficiency-MAE (pp) | R Flow-MAE (pp) | J2 Flow-MAE (pp) |
|---|---:|---:|---:|---:|
| Vollständig, ungestört | 0,047 | 0,028 | 0,135 | 0,062 |
| Ohne Nc | 0,077 | 0,099 | 0,373 | 0,505 |
| Persistenter Nc-Offset, 0,1 % SD | 0,055 | 0,070 | 0,181 | 0,278 |
| Persistenter Nc-Offset, 0,5 % SD | 0,089 | 0,261 | 0,418 | 1,084 |

Bei beiden Offsetstärken und beiden Budgets verliert J2 in jeder der sechs Störziehungen gegen die direkte R-Baseline für beide Ziele. J3 dämpft bei 0,5 % Offset den Anstieg des Flow-Fehlers gegenüber J2, bleibt aber hinter R. Die Vergleichsplots zeigen die Spannweite der Ziehungen. Beobachtungen eines realen Sensors zur Kalibrierung dieser Unsicherheiten fehlen.

Mehr Punkte ergeben keine entsprechende Zahl unabhängiger Beobachtungen. In inneren Out-of-Fold-Fehlern liegt das Verhältnis beobachteter Varianz des Flugmittels zur aus unabhängigen Punkten erwarteten Varianz nach Kovarianzgewichtung im Median über Folds und transformierte Kanäle bei 4,1 für acht und 11,5 für 64 Punkte. Die Schätzung verwendet die gemeinsame Information der Messpunkte. Konfidenzintervalle für die Parameter werden aus dieser Zielfunktion nicht abgeleitet.

Ein äußerer Fold benötigte rund zwölf Sekunden inklusive Vorwärts-Replay, Kalibrierung, Support und Auswertung aller Varianten. Der direkte R-Vergleich verwendet archivierte Zeilenprognosen. Seine ausgewiesene Online-Zeit deckt daher nur die Aggregation ab. Der Median der zweidimensionalen J2-Minimierung lag bei ungefähr 0,09 ms für acht Punkte. Die Erstellung der 30 inneren Random Forests dauerte insgesamt knapp fünf Minuten. Der gemessene Solver-Zeitanteil enthält keine Anwendungslatenz der Sensorerfassung oder der Vorverarbeitung.

## 5. Machbarkeitsentscheidung

1. **Beide Ziele profitieren bei vollständiger Sensorik.** J2 mit regularisierter Kovarianzgewichtung verbessert MAE und RMSE für Efficiency und Flow Capacity im Makro. Feste diagonale Gewichtung oder fehlendes `Nc` verschlechtert beide Ziele im direkten budgetgleichen Vergleich.
2. **Gewinn gegenüber S4 und einfacher Kalibrierung.** J2 senkt die Fehler deutlich beim selben Messbudget und denselben S4-Punkten. J4 kann den Flow-MAE bei 64 Punkten geringfügig verbessern, erklärt aber den J2-Gewinn und die verbesserten Kontraste nicht.
3. **Mehrere Engines tragen den Effekt.** Flow verschlechtert sich in Engines 2 und 3 bei beiden Budgets. Der Gesamtgewinn bleibt in der diagnostischen Aggregation von Engines 1–4 erhalten.
4. **Quantitativ bessere Trennung bei vollständiger Sensorik.** Die archivierten Kontrast- und Ankerfehler sinken in der breiteren Paargruppe. Auf den 26 schwierigen historischen Paaren bleibt der J2-Vorteil gegenüber der direkten Schätzung unter gleicher Leave-Two-Engines-Out-Trainingspopulation erhalten. Die Paare sind keine unabhängigen neuen Validierungsfälle.
5. **Beobachtbare Qualitätsmerkmale sind teilweise nützlich.** Instabile Antwortspalten, größere Sensorrekonstruktionsfehler und Abstand zu beobachteten Zielpaaren kennzeichnen Gruppen mit höheren Fehlern. Daraus folgt bislang keine validierte Schwellenregel für zuverlässig geschätzte Einzelbeobachtungen.
6. **Parametergrenzen allein erklären den Gewinn nicht.** Der freie Fit ist im Mittel ähnlich genau, der projizierte Trainingsmedian deutlich schlechter. Enge lokale Begrenzungen führen in einzelnen Flügen zu großen Fehlern trotz akzeptierter Schätzung. Extrapolation jenseits der marginalen Box bleibt empirisch schwach abgesichert.
7. **Entscheidung zur Masterarbeitsmethodik.** Den kovarianzgewichteten J2 als einfache Vergleichsmethode für vollständige, hinreichend kalibrierte Sensorik weiterführen. Den getesteten lokalen Support-Fit und die Ausweitung auf eine komplexe hybride Architektur vorerst zurückstellen. Eine Anwendung unter Messunsicherheit würde separat geprüfte Offsetbehandlung und eine verlässliche Rückfallregel erfordern. Die sechs Development-Engines einschließlich der archivierten Paare liefern eine Machbarkeitsprüfung. Die Übertragbarkeit auf unabhängige Triebwerke ist offen.

Die Prüfung reproduzierte 10.920 direkte Flugprognosen bis auf eine Toleranz von 10⁻¹², verifizierte 2.493 J3-Rückfälle, 46 innere Splits und alle 816 Matching-Verknüpfungen. Der unabhängige Solververgleich für 54 beschränkte Fits ergab höchstens 2,8 × 10⁻¹³ Unterschied in der gewichteten Zielfunktion. Die Ausführung, Eingabestände, detaillierten Kennzahlen und Grafiken sind in `AUSFUEHRUNG.md` und den zugehörigen Tabellen dokumentiert.
