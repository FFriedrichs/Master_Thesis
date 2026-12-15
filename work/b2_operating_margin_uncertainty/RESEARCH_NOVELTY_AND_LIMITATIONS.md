# Forschungsbeitrag und Grenzen

## Was die Untersuchung leisten kann

Die Untersuchung stellt zwei Fragen an dieselben gestörten HPC-Karten. Wie groß ist der Fehler in einer physikalischen Folge, wenn die Diagnose danebenliegt? Welcher zusätzliche Fehler entsteht, wenn das abgeglichene Modell durch seine lokale Tangente ersetzt wird? Das gepaarte Design trennt diese Beiträge je Fall. Damit lässt sich auch eine gute lineare Näherung bei einer gleichzeitig falschen Betriebsentscheidung erkennen.

**Etablierte Theorie.** Die implizite Differentiation eines abgeglichenen Triebwerks, Taylorentwicklung, lineare Kovarianzfortpflanzung und bedingte Momente sind Standardmethoden. Die Möglichkeit einer Schuberholung bei höherer Temperatur ist in der Literatur belegt. Einen allgemeinen Neuheitsanspruch für diese Methoden oder den Zusammenhang zwischen Verdichterverschlechterung und Verbrauch gibt die [Quellenlage](SOURCE_REGISTER_DELTA.md) nicht her.

**Projektspezifische Ableitung.** Die Bedarfs- und Grenzrechnung benutzen unterschiedliche Lastgleichungen, aber dieselben beiden Faktorachsen. Auf dem gemeinsamen glatten Nullrand haben die zwei Margenzeilen dieselbe Normalenrichtung. Aus dieser Beziehung entsteht ein prüfbarer Vergleich von gleich großen Diagnosefehlern in zwei orthogonalen Richtungen. Die gesonderte Kontrolle der Auswahl beim Verbrauch verhindert, dass eine durch die Auswahl verkleinerte Streuung als genauere Diagnose missverstanden wird.

**Experimenteller Beitrag.** Ein vor der Rechnung festgelegter Versuch verknüpft zwei Flugbedingungen, drei Abstände zum Limit, einen weiter entfernten Lastpunkt und eine Knickkontrolle. Die [Ergebnisse](HYPOTHESIS_TEST_RESULTS.md) gelten für die festgelegte Revision des Modells. Die Gegenüberstellung von Schätzfehler und Näherungsfehler sowie die erneute Lösung der Normalen- und Tangentenfälle machen die Grenzen einer rein linearen Entscheidung nachprüfbar.

## Warum die beiden Gesundheitsparameter getrennt bleiben müssen

Bei $J_F=\lambda J_T$ und $J_T t=0$ bleibt auch $J_F t=0$. Eine Verschiebung entlang $t$ kann Effizienz und Durchsatz gleichzeitig verfälschen. Die Reserven ändern sich dabei in erster Ordnung nicht. Ein kleiner Fehler der Reserven allein belegt deshalb weder getrennt richtige Faktoren noch einen guten inversen Schätzer. Für eine inverse Prüfung wären unabhängige Messinformationen mit passenden Fehlerannahmen erforderlich. Eine aus denselben Faktoren ausgerechnete Reserve als zusätzliche unabhängige Messung zu verwenden, würde Information doppelt zählen.

Ein kleiner Kovarianzfehler garantiert ebenfalls keine korrekte Freigabe. Die Klassifikation ist an der Grenze unstetig. Schon ein kleiner Bias oder ein Restglied zweiter Ordnung kann einen Fall in eine andere Klasse verschieben. Auch die unterschiedlichen Breiten der beiden Nullbänder können eine Entscheidung offenlassen. Bei einem Wechsel des aktiven Zustands ist die signierte Reserve von der gekappten Schubantwort zu unterscheiden.

## Was offen bleibt

- Die Vierpunktverteilung hat exakt bekannte Momente. Viele andere Verteilungen teilen diese Momente und besitzen andere Randwahrscheinlichkeiten. Die Fallhäufigkeiten sind Anteile des gewählten Versuchsplans. Reale Sensorfehler, Posteriorwahrscheinlichkeiten und seltene Ereignisse lassen sich daraus nicht schätzen.
- Die Parameter wirken auf die pyCycle-Skalierungen der HPC-Karten. Eine Gleichsetzung mit N-CMAPSS-Health-Modifikatoren würde Übereinstimmung von Kartendefinition, Skalierung, Lastregelung und Messstationen voraussetzen. Eine solche Transformation liegt nicht vor. Auch Nc-Kalibrierfehler werden nicht übertragen.
- Die T4-Grenze ist eine Modellannahme. EGT, ITT, Kühlungszustand und Materialtemperatur erfordern zusätzliche physikalische Beziehungen. Verfolgt wird der bekannte stationäre Lösungsast. Transiente Schubanforderungen, weitere Reglerbegrenzungen und vollständige Missionen sind nicht Gegenstand der Prüfung.
- Der Prüfplan enthält keine empirisch begründete Verlustfunktion. Die Gewichte 1, 5 und 10 ändern die Auswertung bei gleichbleibenden physikalischen Rechnungen. Sie rechtfertigen weder eine Sicherheitsfreigabe noch einen diagnostischen Trainingsverlust.
- Eine lokale Ableitung ist eine Aussage über den jeweiligen Arbeitspunkt. Die Lage zu Interpolationsknoten und die Wiederholbarkeit kleiner Differenzen müssen mitgeführt werden. Die nichtlineare Referenz ist selbst ein numerisches Modell.

Die Literaturauswahl knüpft gezielt an 6.1 und 6.2a an. Eine systematische Prioritätsprüfung oder externe Validierung ist damit nicht verbunden.
