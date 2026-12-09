# Phase 5.1 · Gemeinsame inverse Health-Schätzung mit unbekanntem Nc-Offset

**Masterarbeit B · 9. Dezember 2026**

Die freie Nc-Offset-Schätzung stabilisiert das inverse Verfahren gegenüber einem stärker gestörten Nc-Signal. Sie gibt dabei einen großen Teil der unabhängigen Flow-Information auf. Bei einer simulierten relativen Offset-SD von 0,5 % ist der Flow-MAE der freien Inversion mit acht Messpunkten deutlich niedriger als der von J2. Der Random Forest ist dennoch genauer. Bei vollständiger und ungestörter Sensorik bleibt J2 die stärkste Methode im MAE-Vergleich dieser Pilotstudie.

## Design

Die Daten umfassen 390 archivierte Development-Flüge und sechs äußere LOEO-Folds. Das Budget acht verwendet für jede Variante exakt die acht archivierten S4-Zeilen. Budget 64 verwendet alle archivierten Kandidaten. Der Sensorfehler ist ein einzelner multiplikativer Nc-Gain pro Flug. Für die Offset-SD von 0,1 % und 0,5 % wurden die sechs archivierten Ziehungen wiederholt. Neu sind die vorab festgelegten SD-Stufen 0,01 %, 0,05 % und 0,25 % auf denselben skalierten Standardnormalziehungen. Alle Modelle sehen dieselbe Beobachtung pro Flug, Messbudget und Störziehung. Die gestörte Eingabe wird erzeugt, bevor die Schätzroutine auf die Residuen zugreift. Der wahre Offset und die ungestörte Messung stehen in einem gestörten Einsatzfall beim Fit nicht zur Verfügung. Wahrheitswerte werden nach der Prognose für die Evaluation verknüpft.

| Bezeichnung | Umsetzung |
|---|---|
| R und R ohne Nc | Historischer Healthy-Reference-Forest. Sechs volle Modelle mit den festen historischen Einstellungen für die Zusatzstufen reproduziert. Reduziertes Modell aus dem Archiv. |
| J2 | Phase-4.2-Ridge-Inversion mit denselben marginalen Trainingsgrenzen und b = 0. |
| Linear frei und regularisiert | Affine Erweiterung in Health und Offset um den Trainingsanker. Schur-Komplement zur Profilierung des Offsets, Lösung mit marginaler Health-Box. |
| Exakt frei und regularisiert | Dieselbe Health-Box mit dem exakten relativen Messmodell und dem Term aus Gain mal Health-abhängiger Nc-Änderung. |
| Lineare Indikatoren | Unbeschränkte lineare Schätzung. Bekannter Offset null, ohne Nc, projizierter freier und geschrumpfter Offset. |

Die sechs äußeren Vorwärtsmodelle sind die festen Ridge-Modelle aus Phase 4.1. Die Arbeitskovarianz für beide Gewichtungsvarianten stammt aus strikt inneren Engine-Auslassungen. Verglichen werden ihre Diagonale und 85 % volle Matrix plus 15 % Diagonale. Beide Varianten verwenden dieselben Fehler. Der Offset der regularisierten Verfahren hat einen auf null zentrierten weichen Maßstab von 0,1 %. Seine Strafstärke entspricht dem medianen, trainingsintern geschätzten Varianzanstieg für Flugmittel gegenüber unabhängigen Punkten. Diese feste Heuristik berücksichtigt korrelierte Punktfehler nur näherungsweise. Sie ist keine Abstimmung auf den tatsächlich injizierten Offset und keine Kalibrierung eines realen Sensorpriors. Die freie exakte Profilierung durchsucht den breiten Bereich ±5 % mit konditionalem analytischem Boxsolve und Gitterklammer mit anschließender Verfeinerung. Vergleichsrechnungen gegen unabhängige Mehrstart-Optimierung prüfen den numerischen Ansatz. Die Box bleibt auch beim exakten Verfahren eine auferlegte Beschränkung.

## Ergebnisse auf gehaltenen Engines

Je Störstufe werden die Ziehungen innerhalb eines Engine-Folds gleich berücksichtigt und dann die sechs Engines gleich gewichtet. Werte sind MAE in Prozentpunkten des DS05-Modifikators. Die CSVs enthalten zusätzlich RMSE, Bias, die einzelnen Seeds, die Untergruppen und alle 64-Punkt-Ergebnisse.

| Offset-SD · acht Punkte | Eff. R | Eff. J2 | Eff. frei | Eff. regularisiert | Flow R | Flow J2 | Flow frei | Flow regularisiert |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 % | 0,047 | **0,028** | 0,098 | 0,032 | 0,135 | **0,062** | 0,497 | 0,081 |
| 0,01 % | 0,047 | **0,029** | 0,098 | 0,033 | 0,136 | **0,073** | 0,497 | 0,091 |
| 0,05 % | 0,050 | **0,044** | 0,098 | **0,044** | **0,148** | 0,163 | 0,497 | 0,173 |
| 0,10 % | **0,055** | 0,070 | 0,098 | 0,063 | **0,181** | 0,278 | 0,497 | 0,277 |
| 0,25 % | **0,072** | 0,146 | 0,098 | 0,116 | **0,286** | 0,597 | 0,497 | 0,561 |
| 0,50 % | **0,089** | 0,261 | 0,098 | 0,191 | **0,418** | 1,084 | 0,497 | 0,981 |

R ohne Nc erreicht bei acht Punkten 0,077 pp Efficiency und 0,373 pp Flow bei jeder Störstufe. Bei 0,5 % ist er damit auch genauer als R mit Nc. Der verfügbare Schätzer ohne Nc kann dieses Signal bewusst ausschließen. Welche Rückfallentscheidung beim realen Einsatz sinnvoll ist, bleibt ohne unabhängige Offsetinformation offen.

| Vergleich · acht Punkte | Offset-SD | Eff. RMSE | Eff. Bias | Flow RMSE | Flow Bias |
|---|---:|---:|---:|---:|---:|
| R | 0 % | 0,080 | −0,012 | 0,242 | +0,057 |
| J2 | 0 % | 0,039 | −0,012 | 0,111 | +0,023 |
| Invers, freier Offset | 0 % | 0,152 | −0,030 | 0,821 | +0,064 |
| Invers, regularisierter Offset | 0 % | 0,046 | −0,017 | 0,152 | +0,038 |
| R | 0,5 % | 0,176 | −0,018 | 0,869 | −0,157 |
| J2 | 0,5 % | 0,354 | −0,091 | 1,662 | −0,680 |
| Invers, freier Offset | 0,5 % | 0,152 | −0,030 | 0,821 | +0,064 |
| Invers, regularisierter Offset | 0,5 % | 0,249 | −0,030 | 1,479 | −0,569 |

Mit 64 Punkten und 0,5 % Offset-SD erreicht die freie Inversion 0,087 pp Efficiency und 0,469 pp Flow, gegenüber 0,092 und 0,402 pp bei R mit Nc sowie 0,083 und 0,382 pp bei R ohne Nc. Hier gewinnt die freie Inversion beim Efficiency-MAE gegen den vollen R, bleibt beim Flow jedoch schwächer. Die höhere Punktzahl kompensiert den Informationsverlust nur teilweise. Bei 0,05 % und 64 Punkten ist der Flow-MAE von J2 (0,162 pp) knapp niedriger als der von R (0,166 pp). Aus den getesteten Stufen lässt sich damit keine allgemein gültige Offset-Schwelle ableiten.

### Offset-Erholung und unterstützte Fälle

Bei 0,5 % Offset-SD beträgt der MAE der frei geschätzten Nc-Verstärkung 0,108 Prozentpunkte. Für den geschrumpften Offset sind es 0,296 Prozentpunkte. Die Korrelation der freien Schätzung mit dem injizierten Offset beträgt bei 0,5 % rund 0,93, bei 0,1 % rund 0,45 und bei 0,01 % rund 0,03. Selbst bei null injiziertem Offset schätzt die freie Variante eine mediane absolute Abweichung von 0,048 %. Diese scheinbare Korrektur kann Diskrepanzen in Healthy Reference oder Vorwärtsmodell aufnehmen. Dass der simulierte Offset bei 0,5 % gut verfolgt wird, garantiert folglich keine genaue Health-Schätzung.

In der primären ungestörten Acht-Punkt-Auswertung liegt die freie Lösung bei 62,1 % der Flüge an einer Health-Grenze. 79,7 % ihrer geschätzten Zielpaare erfüllen das konservative globale und lokale Dichtekriterium nicht. Bei J2 sind es 10,0 % an einer Health-Grenze und 35,6 % ohne diese strenge Zielpaarunterstützung. Die Supportmarkierung bewertet das ausgegebene Paar mit Trainingsnachbarn. Sie löst in dieser Phase keinen Rückfall aus. Der vollständige Vergleich enthält auch alle markierten Fälle. Es gab keine nicht-endlichen Flugprognosen und keine exakten Offset-Lösungen am ±5-%-Rand. Die Kriterien für Support und Fit-Fehler sind getrennt dokumentiert.

Die beiden echten Modifikatoren sind nur für eine retrospektive Analyse zugänglich. Bei acht Punkten liegen 295 Flüge in der rückblickend ausreichenden lokalen W-/Zielpaarabdeckung. Ohne Offset sinkt dort der Flow-MAE von 0,069 pp (R) auf 0,043 pp (J2), während die freie Inversion 0,377 pp erreicht. In den übrigen 95 Flügen sind die Werte 0,340, 0,123 und 0,868 pp. Bei den zehn stark flow-degradierten Flügen aus Engine 5 und 6 (wahrer Flow ≤ −0,04) betragen die ungestörten Acht-Punkt-MAE 0,893 pp (R), 0,447 pp (J2), 3,239 pp (frei) und 0,645 pp (regularisiert). Die freie Inversion macht sie bei großen Offsets wenig empfindlich, hält aber das schwache Ausgangsniveau.

| Engine · acht Punkte | Flow-MAE J2 / frei, sauber (pp) | Flow-MAE R / frei, 0,5 % SD (pp) |
|---:|---:|---:|
| 1 | 0,042 / 0,253 | 0,404 / 0,253 |
| 2 | 0,059 / 0,392 | 0,358 / 0,392 |
| 3 | 0,051 / 0,449 | 0,287 / 0,449 |
| 4 | 0,037 / 0,376 | 0,396 / 0,376 |
| 5 | 0,076 / 0,695 | 0,395 / 0,694 |
| 6 | 0,110 / 0,815 | 0,666 / 0,815 |

Die Betriebspunktgruppen sind Medianaufteilungen relativ zum jeweiligen Trainingsfold für Flughöhe und TRA. Beispielsweise beträgt beim sauberen Budget acht der Flow-MAE der freien Schätzung 0,676 pp in den 93 Flügen mit hohen relativen Alt-/TRA-Werten, 0,397 pp bei niedriger Höhe und hoher TRA in 160 Flügen und 0,495 pp bei beiden niedrigen Werten in 136 Flügen. Die Gruppe hohe Höhe und niedrige TRA hat einen Flug. Sie liefert keine belastbare Vergleichsaussage. Das Muster beschreibt diese Datenaufteilung und begründet keine kausale Betriebsregimewirkung.

## Nachrechnung und Entscheidung für Phase 5.2

Alle archivierten R- und J2-Vergleichsrechnungen stimmen bis auf numerische Rundung mit den ursprünglichen Vorhersagen überein. 30 innere Gruppensplits, 48 unabhängige Mehrstartchecks und 15.154 Vergleiche der linearen Indikator- und profilierten Lösung bei inaktiven Health-Grenzen wurden geprüft. Die freie affine und exakte Inversion liefern im getesteten Offsetbereich fast die gleichen aggregierten Health-Fehler. Die Vernachlässigung des bilinearen Terms erklärt den verbleibenden Trennbarkeitsverlust daher in diesem Versuch nicht.

**Empfehlung:** Für Phase 5.2 den einfachen strukturierten neuronalen Vorwärtsmodell-Piloten aus dem [MATHEMATICAL_FRAMEWORK.md](MATHEMATICAL_FRAMEWORK.md) nur unter einem klaren Zusatzkriterium umsetzen. Er muss gegenüber J2 bei vollständiger Sensorik und gegenüber beiden R-Baselines unter Störung mit identischen Flugpunkten einen neuen Nutzen zeigen. Messkalibrierung oder verlässliche externe Offsetinformation ist die prioritäre Ergänzung. Ohne sie sollte eine experimentelle Rückfallregel auf das reduzierte R parallel geprüft werden. Der beobachtete Informationsverlust setzt der alleinigen Verbesserung des Regressionsmodells eine Grenze. Die offiziellen DS05-Testtriebwerke bleiben reserviert.
