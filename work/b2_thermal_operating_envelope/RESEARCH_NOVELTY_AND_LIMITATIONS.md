# Forschungsbeitrag und Grenzen

## Was bereits bekannt ist

Die [Primärquellen und Implementierungsstellen](SOURCE_REGISTER_DELTA.md) belegen mehrere Vorarbeiten.

- Sun et al. (2021) zeigen an einem Turbojet, wie sich Verdichterverschlechterung auf Schub und Temperatur auswirkt. Sie betrachten gleiche Schubanforderungen und eine angepasste Reglerzuordnung. Damit ist eine allgemeine Neuheitsbehauptung zum Temperaturbedarf bei wiederhergestelltem Schub ausgeschlossen. Ihr geregeltes Triebwerk, ihre Störgröße und ihre Leistungshebelkennlinie liefern keine Parameter für das HBTF.
- Gurrola Arrieta et al. (2024) verbinden Triebwerksverschlechterung und Verbrauch für eine CRJ-700. Ihre Zuordnung der ITT und die Untersuchung ganzer Missionen erklären, welche Mess-, Zeit- und Betriebsinformationen für eine Übertragung fehlen. Die neun stationären Sollpunkte hier besitzen keine Missionsgewichte.
- Airbus (2022) beschreibt, wie die Abgastemperatur gemessen und auf definierte Bedingungen projiziert wird. Auch die Messstation ist triebwerksabhängig. Das HBTF liefert eine mittlere modellierte Totaltemperatur am Brennkammeraustritt. Für Schaufeltemperatur, Kühlfilm, Lebensdauer, Anzeigeverzögerung und Grenzwertdauer fehlt hier eine Abbildung.
- May et al. (2010) modellieren einen Flugbereich und mehrere begrenzende Reglergrößen. Eine erreichbare stationäre HBTF-Lösung mit positivem SMN kann im transienten Betrieb unzulässig sein. Gleichgewicht, Beschleunigung und Regelung sind getrennte Fragen.
- Hendricks und Gray (2019), die pyCycle-Implementierung und die GTM-Grundlagen liefern Matching, komponentenbasierte Kennfelder, stationäre Bilanzen und Ableitungsmethoden. Die Reduktion bei einer aktiven monotonen Schranke und die lokale Fehlerfortpflanzung sind mathematische Standardverfahren.
- Li et al. (2022) sind als Hintergrund für Diagnose und Restlebensdauer registriert. Die Arbeit wird hier weder als Untersuchung des T4-Limits noch als Quelle einer Modellfehlerverteilung verwendet.

## Was diese Phase beiträgt

**Projektspezifische Herleitung.** Das Experiment verbindet beide HPC-Kartenskalierungen mit zwei unterschiedlichen, vollständig abgeglichenen Gleichgewichten je Flugbedingung. Die thermische Reserve kommt aus dem Schubproblem, die Schubreserve aus dem Temperaturproblem. Das Integral zwischen beiden Temperaturpunkten erklärt, warum sich die Klassifikationen entsprechen. Am glatten Rand verliert die zweizeilige Margenmatrix eine unabhängige Richtung. Diese Aussage folgt aus dem impliziten Modell und lässt sich numerisch prüfen.

**Numerischer Beitrag.** Ein vorab festgelegtes Faktorraster, gemeinsam genutzte Grenzkurven für mehrere Lastanforderungen, dokumentierte Fehlversuche, unabhängige Differenzen und getrennte Freigaben machen die Zuordnung im konkreten Modell überprüfbar. Die [Ergebnisse](OPERATING_ENVELOPE_REPORT.md) quantifizieren den Unterschied zwischen thermischem Bedarf und verfügbarem Schub. Eine modellinterne Prüfkette belegt keine Übereinstimmung mit realen Triebwerksdaten.

**Offene Hypothese.** Eine gute Margenschätzung könnte bei einem Schätzfehler entlang der Grenzkurve mit einer schlechten Trennung der beiden Gesundheitsfaktoren zusammenfallen. In der Normalenrichtung könnte derselbe Fehlerbetrag dagegen die Entscheidung kippen. Ob zusätzliche unabhängige Sensoren und wechselnde Lasten die Trennung unter realistischen Messfehlern verbessern, bleibt offen. Die definierte Konsequenz ist eine Funktion der geschätzten Parameter. Sie darf nicht als unabhängige Beobachtung in eine Identifizierbarkeitsrechnung eingehen.

## Grenzen des Vergleichs

Die Quellenprüfung ist gezielt und keine systematische Recherche mit Vollständigkeitsanspruch. Daraus folgt kein Prioritätsanspruch für die gewählte Kombination. Der Nutzen für die Masterarbeit liegt in der überprüfbaren Verknüpfung von Faktorrichtung, Modellgrenze und Entscheidungsfehler. Eine externe Validierung müsste insbesondere die Definition der Degradationsparameter, Sensorstationen, Drehzahlkalibrierung, Flugbedingungen und Reglergrenzen abgleichen.

Das Szenario übernimmt 2857 °R aus der Modellvorgabe. Bei vier Sollpunkten ist die gesunde Reserve damit konstruktiv null. Die Klassifikationshäufigkeiten sind vom Versuchsplan bestimmt. Weder der Anteil der Überschreitungen noch die Fallauswahl erlaubt Aussagen zu Ausfallrisiko, zulässigen Starts oder Wartungsintervallen. Das Raster umfasst nur nichtpositive Störungen relativ zur gesunden Karte. Kleine positive Störungen kommen ausschließlich zur numerischen Ableitungsprüfung vor.
