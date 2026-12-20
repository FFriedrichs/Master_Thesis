# Wissenschaftliche Entscheidung für Phase 6.3a

**Empfehlung an die Forschungskoordination.** Die kalibrierungsbewusste, getrennte HPC-Schätzung bleibt der Kern der Arbeit. Als methodischer Beitrag ist der kontrollierte Vergleich von Diagnosefehler, physikalischer Wirkung und Betriebsentscheidung tragfähig. Die Anwendung auf reale Kalibrierung, eine allgemein zuverlässige lineare Betriebsentscheidung und eine quantitative Übertragung von DS05 auf HBTF bleiben gesperrt.

## Entscheidung entlang der sechs Prüffragen

| Frage | Entscheidung | Begründung |
|---|---|---|
| 1. Konsistente Integration | Gestützt im HBTF | Die 42 verifizierten Inversionen liefern Faktoren für 84 abgeglichene Folgezustände. Die Sensorantwort gilt bei genau der verlangten Last. Keine abgeleitete Reserve geht in die Inversion ein. |
| 2. Bessere getrennte Schätzung | Bedingt gestützt | In sechs von sechs gestörten Paaren der Basissensorik sinken beide Faktorfehler. Der gleiche Richtungseffekt tritt mit Wf auf. Die saubere Kontrolle zeigt keinen allgemeinen Gewinn. Vier freie Primärfits treffen die Suchgrenze. |
| 3. Aussagekraft der Geometrie | Gestützt als lokale Beschreibung | Beide Eigenwerte und die Lücke sind auflösbar. Die schwache Richtung projiziert sich bei sechs Kanälen mit weniger als 0,016 auf die thermische Normale. Temperatur und Schub haben am aktiven Rand dieselbe Normale. Tangentiale Fehler können die Faktortrennung stark beeinträchtigen und in beiden Reserven klein erscheinen. |
| 4. Robustheit | Teilweise offen | Die monotone Informationszunahme gilt bei festen Spalten algebraisch. Größe des empirischen Vorteils, Fehlerraten und Rangfolge der Folgen hängen von Arbeitsgewichten, Messfehlern, Box und Bias ab. Ein Kalibrierbias vergrößert den Flow-MAE der drei positiven Primärfälle von 0,02711 auf 0,22099 pp. |
| 5. Eigenständiger Beitrag | Bedingtes Go für die Thesis | Eine überprüfbare Fallstudie zeigt, unter welchen Bedingungen der diagnostische Gewinn nur schwach in die physikalischen Größen eingeht und wann sich sogar die Fehlerrangfolge umkehrt. Ein allgemeiner Neuheitsanspruch ist offen. |
| 6. Finale DS05-Development-Validierung | Noch nicht freigegeben | Die Daten wurden bereits in mehreren Methodenentscheidungen verwendet. Eine abschließende Development-Auswertung benötigt eine vorher festgelegte Entscheidung und eine transparente Trennung zwischen Entwicklung und unabhängiger Bestätigung. |

## Abgrenzung zum Forschungsstand

Die [Literaturübersicht](SOURCE_REGISTER_DELTA.md) ordnet die einzelnen Schritte ein. Gas-Path-Analyse und messgrößenbasierte Schätzung von Komponentenänderungen haben eine lange Vorgeschichte. Auch Sensorwahl für Leistungsschätzung, gewichtete Störparameterelimination, lokale Identifizierbarkeit, Fehlerfortpflanzung und die Trennung von Parameter- und Zielgrößenunsicherheit sind etabliert. Die Zerlegung in Eigenrichtungen ist direkte lineare Algebra. Eine größere Information für die Faktoren zwingt den absoluten Verbrauchsfehler einer konkreten Realisierung nicht zur Abnahme.

Die Literatur zur Verdichterverschlechterung behandelt bereits Schuberholung, Temperaturänderungen und Verbrauch. Li et al. motivieren die Verbindung von Diagnose und nachgeschalteter Prognose. Multitask-Lernen und entscheidungsbezogenes Lernen ändern typischerweise die Lernaufgabe. In diesem Versuch bleibt die Schätzung bei allen Folgevergleichen dieselbe. Das erlaubt, die Kompensation von Effizienz- und Durchsatzfehlern am T4-Rand ohne zusätzliche Trainingsanreize zu untersuchen.

**Enger Beitragskandidat.** Dieselbe feste Schubbedingung definiert Messantwort und Bedarf. Die getrennte Grenzrechnung liefert eine zweite physikalische Prüfung. Die schwächste nach Gain-Elimination verbleibende Diagnoseachse wird in derselben Metrik mit den beiden Reservegradienten verglichen. Anschließend wird die Vorhersage an gepaarten nichtlinearen Lösungen mit Box-, Zell- und Zulässigkeitsstatus überprüft. Besonders aussagekräftig sind die zwei trotz besserer Faktortrennung verbleibenden Ablehnungen und der gegenläufige Verbrauchsfehler. Der Beitrag liegt in dem prüfbaren Zusammenhang und seinen Grenzen.

Für eine Prioritätsaussage ist noch gezielt zu prüfen, ob Arbeiten zur Triebwerksdiagnose bereits externe Drehzahlkalibrierung und eine Freigrenze bei festem Schub gemeinsam auswerten, ob zielorientierte inverse Versuchsplanung dieselbe skalierte Modenzerlegung mit aktiven Parametergrenzen verwendet und ob publizierte Fallstudien den Selektionsfehler des Verbrauchs am erreichbaren Schub quantitativ trennen. Die bisherige Quellensichtung deckt diese Fragen nicht systematisch ab.

## Vor einer abschließenden Development-Auswertung

1. **Vergleich und Zielgrößen einfrieren.** Beide Modifier getrennt, primäre Fehlermaße pro Engine und im Makromittel, definierte schwierige Flow-Fälle, gemeinsame Messbudgets und dieselben Störungsziehungen. Die Auswahl der J2-Basis und alle bereits betrachteten Development-Resultate offenlegen.
2. **Informationslage fair halten.** Kalibriertes und freies J2 paaren. Den korrigierten Forest mit derselben Ablesung und den Forest ohne Nc als historische Robustheitsvergleiche führen. Das archivierte Sensor-Loss-Netz als Flow-Vergleich berücksichtigen. Keine verworfene Verlust- oder Intervallerweiterung stillschweigend hinzufügen.
3. **Trennbarkeit und Robustheit prüfen.** Innerhalb jedes äußeren Triebwerksfolds Referenz, Skalen, Vorwärtsantwort, Suchgrenzen und Fehlergewichte ausschließlich auf Trainingsengines schätzen. Gemeinsamen Gain über Messpunkte behandeln. Fehlende Abdeckung, aktive Grenzen, Calibration-Bias und Messverfügbarkeit separat ausweisen. Bei sechs Clustern die Variation zwischen Engines sichtbar halten.
4. **Aussagen begrenzen.** Eine unabhängige Kalibrierbeobachtung mit belegter Präzision ist für eine praktische Aussage erforderlich. Ohne sie bleibt dies ein Szenario. DS05 kann die Diagnose auf der eigenen Modifikatorskala prüfen. Physikalische DS05-Folgen erfordern zuvor die [validierte Zuordnung](MODEL_INTERFACE_AUDIT.md). Der offizielle Test bleibt reserviert.

[Versuchsergebnisse](INTEGRATION_PILOT_REPORT.md) · [Grenzen und Gegenbeispiele](METHOD_ABLATION_AND_LIMITATIONS.md) · [Übergabe](PROJECT_CONTEXT_DELTA.md)
