# Forschungsbeitrag und Grenzen · Phase 6.1

## Was die Untersuchung beiträgt

Die bisherigen HBTF-Arbeiten hielten T4 fest. Phase 6.1 wiederholt dieselben Eingriffe mit lokal fixiertem Nettoschub. Damit lässt sich quantifizieren, wie viel der Brennstoffantwort aus der Verschiebung des thermischen Betriebspunkts stammt. Die [Herleitung](CONSTANT_THRUST_DERIVATIONS.pdf) und der [Versuch](CONSTANT_THRUST_RESULTS_REPORT.md) verbinden drei separat berechnete Größen. Dazu gehören die Schur-Reduktion aus den T4-Ableitungen, die Lösung der erweiterten Matching-Matrix und die direkte FAR-Schublösung mit eigenen Differenzenendpunkten.

Der prüfbare Projektbefund ist die Umkehr der Brennstoff- und HPC-Leistungsantwort beim Wechsel der Randbedingung in allen 27 gepaarten Eingriffen. Die Effizienz- und Kapazitätsverluste haben bei gleichem Schub einen gegenläufigen Einfluss auf Nc. Der gemeinsame Fall kann deshalb trotz höheren Brennstoffbedarfs eine sehr kleine Drehzahländerung hinterlassen.

Euler-Arbeit, Energiebilanzen, Kennfeldkorrekturen, TSFC, implizite Differentiation, Schur-Komplement und die beiden HBTF-Betriebsmodi sind etabliert. Die [Quellen](SOURCE_REGISTER_DELTA.md) belegen diese Grundlagen. Eine Prioritätsbehauptung gegenüber der gesamten Literatur wäre ohne systematischen Vergleich mit weiteren Konstant-Schub-Studien nicht begründet.

## Gültigkeit

- **Antriebsmodell.** Ein kalibriertes HBTF, stationäre Abgleiche, feste Geometrie, feste Entnahmen und unabhängige Kennfeldeingriffe. Die neun Punkte sind gezielte Modellfälle. Die Spannweiten sind keine Konfidenzintervalle oder flugzeitgewichteten Verbrauchswerte.
- **Betriebsgrenzen.** Der T4-Sollwert des Ausgangsmodells ist im Schubmodus keine aktive Schutzgrenze. Zwölf kompensierte 1-%-Fälle überschreiten 2857 °R. Unter einem entsprechenden harten Limit verbleiben 15 Fälle an fünf Punkten. Grenzwerte für Materialtemperatur, Lebensdauer, Transienten, maximale Drehzahlen, Stellraten und reale Stabilitätsreserven sind nicht vollständig modelliert. Ein positiver SMN-Wert genügt für diese Aussagen nicht.
- **Mathematik.** Die Kondition hängt von Skalierung und Partition ab. Sechs freigegebene Matrizen beschreiben lokale Steigungen. REF, REISE_M07 und STEIG_TIEF bleiben aus unterschiedlichen Gründen für diese Verwendung gesperrt. Die Linksdifferenzen dienen als Richtungsvergleich. Durch die endliche Größe der Eingriffe können andere Zellen beteiligt sein.
- **Energie.** Die 43 MJ/kg sind eine offengelegte Rechenannahme zur Illustration des Gesamtwirkungsgrads. Die thermochemische Rechnung verwendet Jet-A(g) und die CEA-Enthalpiereferenz. Geringe Bilanzfehler prüfen die Modellkonsistenz. Ein externer Validierungsdatensatz fehlt.
- **Diagnose.** Die Matrix enthält interne Zustände. TSFC und Brennstoff tragen bei festem Schub dieselbe relative Information, beide HP-Leistungen sind über die Nebenlast gekoppelt. Auch die reduzierte Zeilenauswahl ist kein validiertes Sensorschema. Es wurden weder DS05-Daten ausgewertet noch pyCycle-Faktoren in Health-Modifikatoren umgerechnet.

## Offene Frage

Welcher Schub wäre bei einer fachlich belegten T4- oder Drehzahlgrenze noch erreichbar? Dafür wäre ein eigener Versuch mit explizit aktiven Grenzbedingungen nötig. Die vorliegende Phase entscheidet ausschließlich über die Verwendbarkeit des stationären gepaarten Modells.
