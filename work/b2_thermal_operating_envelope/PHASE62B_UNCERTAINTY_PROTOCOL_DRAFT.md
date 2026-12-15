# Phase 6.2b · Entwurf zur Prüfung der lokalen Fehlerfortpflanzung

**Status am 15.12.2026.** Vorschlag zur Entscheidung durch die Forschungskoordination. Keine Simulation, Stichprobenziehung, Kalibrierung oder empirische Abdeckung in Phase 6.2a. Vor einer Ausführung sind Versuch und Schwellen verbindlich festzuhalten.

## Frage und mögliche Widerlegung

Wie genau sagt ein lokal bestimmtes J_g den Fehler in Verbrauch und Betriebsreserven vorher, wenn sich beide pyCycle-Gesundheitsfaktoren gemeinsam verschieben? Kann eine kleine mittlere Abweichung dennoch zu häufigen fälschlichen Freigaben nahe der T4-Grenze führen?

- **H1** Für hinreichend kleine Störungen innerhalb einer glatten Zelle fällt der absolute Restfehler bei Halbierung der Störung näherungsweise quadratisch. Eine systematische lineare Abnahme trotz stabiler und regulärer Zelle spricht gegen die verwendete Linearisierung.
- **H2** Bei gleichgerichteten Zeilengradienten vergrößert positive gegenüber negativer Korrelation gleicher Stärke die Streuung der Reserve. Eine reproduzierbare Umkehr im direkten Vergleich widerlegt die lokale Aussage für die getestete Störgröße.
- **H3** Gleiche euklidische Fehlerbeträge können je nach Richtung sehr unterschiedliche Folgen haben. Am glatten Rand ändert eine tangentiale Störung beide Reserven erst in höherer Ordnung. Die Fehler der beiden Reserven sind dort in erster Ordnung abhängig. Eine unabhängige Bestätigung beider Faktoren allein durch zwei Reserven wäre daher unzulässig.

## Referenzen und Versuchsraum

1. Unverändertes pyCycle-Modell und dieselben physikalischen und numerischen Prüfungen wie in 6.2a. Zuerst STEIG_MITTEL und START als getrennte Flugbedingungen nach Wiederholung der lokalen Freigabe. STEIG_TEILLAST dient mit (0,99 / 0,99) als weiter entfernter Kontrollpunkt. REF als separater Knicktest mit einseitigen Prognosen. REISE_M07 bleibt bis zur Klärung der Faktorisierung von einer glatten Referenz ausgeschlossen.
2. Das ursprüngliche Raster liefert keinen knapp zulässigen degradierten Sollpunkt nahe null. Deshalb als ausdrücklich **neuen Versuch** bei beiden Primärbedingungen einen inneren Faktorpunkt (0,99 / 0,99) festlegen. Schubvorgaben einmalig aus dessen Lösungen bei 2852, 2857 und 2862 °R bestimmen. Das ergibt bei unveränderter Schranke Strata mit +5, 0 und −5 °R wahrer thermischer Reserve. 2862 °R dient nur der unbeschränkten Bedarfskonstruktion. Die Vorgabe danach über alle Störungen desselben Falls konstant halten. Bei Scheitern einer Pflichtprüfung Zelle sperren und Grund berichten. Kein Austausch des Punkts.
3. Pro Zentrum den vollständigen Rang-, Knoten- und Zweischrittvergleich wiederholen. An der Grenze vorzeichenbehaftete Reserven linear fortsetzen, den gelieferten Schub richtungsabhängig begrenzen. Verbrauch nur bei wahrem und geschätztem erfüllbarem Sollschub und mit zulässiger Tangente vergleichen. Für die Defizitgruppe existiert kein Verbrauchsfehler bei Sollschub.
4. Fehler ε = Schätzung − Wahrheit ausschließlich in den dimensionslosen pyCycle-Faktoren. Deterministische Richtungen ±beide Einheitsachsen sowie ±normierte Normale und ±Tangente von M_T. Radien 0,00025, 0,0005, 0,001 und 0,002. Für H1 nur Paare ohne Zellwechsel und mit Restfehlern über dem zehnfachen Wiederholungsfehler berücksichtigen. Ausgeschlossene Fälle zählen und gesondert untersuchen.
5. Als begrenztes synthetisches Ensemble die vier gleich gewichteten Vorzeichenpaare (u,v) aus {−1,+1}² exakt auswerten. Setze ε = b + s (u, ρu + √(1−ρ²)v) mit s aus {0,0005, 0,002}, ρ aus {−0,8, 0, +0,8} und b aus {0, ±0,0005 n, ±0,0005 t}. n und t sind lokale Einheitsnormale und -tangente im Faktorraum. Die Momente sind exakt vorgegeben. Alle Kombinationen gehören zur Studie. Keine Zufallsziehung, kein Abschneiden auf die gesunde Grenze, keine Übernahme von Diagnosefehlern. Eine solche Vierpunktverteilung kann seltene Randereignisse nicht beschreiben.

## Paarweiser Vergleich

Für jede identische Störung zuerst die Prognose g₀ + J_g ε fixieren und dann die gestörten nichtlinearen Gleichgewichte bei festem Sollschub und bei begrenzter T4 lösen. Die Referenz für den Linearisierungsfehler ist das direkte gestörte Modell. Die Referenz für die diagnostische Entscheidung bleibt der ungestörte wahre Zustand. Beide Fehlerquellen getrennt ausweisen. Die aktive Nullzone aus Phase 6.2a zählt als zulässig, wird aber separat aufgeführt. Bei fehlender Astfreigabe lautet die Entscheidung offen. Der Nenner umfasst auch diese Fälle.

Bericht je Flugbedingung, Randabstand, Bias, Streuung, Korrelation und Zellwechsel. Für beide Reserven MAE, RMSE, Maximum, Mittelwert und Standardabweichung in K und lbf, für Verbrauch in kg/s zusätzlich den gültigen Anteil. Die linearen Momente J_g b und J_g Σ J_gᵀ mit den direkt gewichteten Momenten vergleichen. Verbrauchsmomente nur über identisch zulässige Paare mit neu normierten Gewichten vergleichen. Bei Selektion müssen auch die linearen Momente auf dieser Teilmenge neu berechnet werden. Den unveränderten analytischen Kovarianzausdruck nur bei vollständiger Unterstützung anwenden.

## Vorgeschlagene Entscheidung vor dem Lauf

- Für H1 soll der Median der Restfehlerquotienten groß/klein pro glattem Zentrum und Ausgabe zwischen 3 und 5 liegen. Weniger als vier auswertbare Quotienten ergeben offen. Zusätzlich Maxima berichten.
- H2 wird je Reserve bei b = 0 geprüft. Die direkt berechnete Standardabweichung bei ρ = +0,8 muss größer sein als bei −0,8, soweit beide Referenzsteigungen positiv sind und der Unterschied die numerische Wiederholungsstreuung übersteigt. Sonst Widerspruch oder numerisch offen ausweisen.
- Für H3 am glatten Rand bei Radius 0,0005 muss die maximale direkte Änderung längs der Tangente je Reserve unter 10 % der maximalen Normaländerung liegen. Bei einem Zellwechsel die Beobachtung separat führen.
- Für die praktische Nutzbarkeit zusätzlich eine Verwechslungsmatrix der Kategorien zulässig, Defizit und offen erstellen. Als kritischen Fehler eine fälschliche Freigabe fünfmal so stark wie eine fälschliche Ablehnung gewichten. Pro Stratum den Anteil kritischer Fehler und den mittleren gewichteten Verlust angeben. Bereits eine fälschliche lineare Freigabe gegenüber der direkten Rechnung außerhalb des Nullbands sperrt eine alleinige lineare Entscheidung in diesem Stratum. Ein fehlender gültiger Vergleich verhindert die Freigabe ebenfalls. Die Schwellen sind Forschungskriterien ohne betriebliche Gültigkeit.

Erst eine separat validierte Abbildung von Parameterdefinitionen und Messkalibrierung könnte die Übertragung auf reale Diagnosefehler rechtfertigen. DS05, Nc-Kalibrierfehler und empirische Konfidenzangaben bleiben aus dem Versuch ausgeschlossen.
