# Phase 6.2b · Was folgt aus einem Fehler der HPC-Diagnose?

**Die Fehlerrichtung ist entscheidend.** Bei START am T4-Limit verschiebt ein Faktorfehler der Norm 0,0005 entlang der Normalen die thermische Reserve um bis zu 0,500 K. Entlang der Tangente sind es rund 0,000016 K. Beide Fehler haben dieselbe Länge. Wer allein die Reserven bewertet, kann daher eine erhebliche Verwechslung von Effizienz und Durchsatz übersehen.

**Empfehlung an die Forschungskoordination** — Die kontrollierte Untersuchung von Diagnosefolgen kann weitergehen. Eine alleinige lineare Betriebsentscheidung an der aktiven Grenze erhält keine Freigabe. Die beiden Fehlfreigaben entstehen bereits bei nichtlinearer Auswertung der geschätzten Faktoren. Gleichzeitig fehlen bei fünf Störungen eindeutige Referenzentscheidungen für die Prüfung der Linearisierung.

## Entscheidungen gemäß [Prüfplan](PHASE62B_PROTOCOL.md)

| Frage | Befund | Reichweite |
|---|---|---|
| [H1 · Lokale Näherung](LINEARIZATION_ERROR_REPORT.md) | Gestützt | 19/19 anwendbare Prüfungen mit Median 3,953–4,001. Das Restglied fällt innerhalb glatter Zellen näherungsweise quadratisch. Zellwechsel können erheblich größere Reste erzeugen. |
| [H2 · Korrelation](UNCERTAINTY_PROPAGATION_REPORT.md) | Gestützt | 28/28 Vergleiche bei Bias null zeigen stärkere Streuung bei +0,8 als bei −0,8. Der Bias beeinflusst die direkte Antwort auch über die lineare Verschiebung hinaus. |
| [H3 · Richtung](results/h3.csv) | Gestützt für die direkte physikalische Wirkung | Alle vier Verhältnisse bei Radius 0,0005 liegen zwischen 0,0032 und 0,0041 % bei einem Grenzwert von 10 %. Die Zusatzfrage mit vier eindeutigen Klassen bleibt jeweils offen. |
| [Zuverlässigkeit der alleinigen linearen Entscheidung](FEASIBILITY_DECISION_REPORT.md) | Offen, keine uneingeschränkte Freigabe | Null zusätzliche Fehlfreigaben oder Fehlablehnungen bei 1075 eindeutigen Vergleichen. Fünf offene Vergleiche am aktiven Rand sperren die betroffenen Gruppen. |
| [Weitere Diagnoseforschung](RESEARCH_NOVELTY_AND_LIMITATIONS.md) | Gestützt im kontrollierten Modellversuch | Die beiden Fehlerquellen und die Auswahl der zulässigen Fälle sind prüfbar getrennt. Eine Übertragung auf reale Diagnosefehler oder DS05 bleibt offen. |

## Zählung und Interpretation

Sieben reguläre Zentren mit je 32 Richtungsfällen und 120 synthetischen Störungen ergeben 1064 Fälle. Dazu kommen 16 getrennte Achsentests am REF-Knick. [Alle 1080 Szenarien](results/scenarios.csv) sind mit beiden nichtlinearen Gleichgewichten belegt. Kein Szenario wurde gestrichen oder ersetzt. 1075 sind eindeutig klassifiziert, fünf bleiben offen. Die [numerische Prüfung](NUMERICAL_VERIFICATION.md) dokumentiert auch alle 131 verworfenen Lösungsversuche und ihre Wiederholungen.

Der Diagnosefehler ergibt zwei falsche Freigaben und 154 falsche Ablehnungen. Die hypothetischen Gewichte 1, 5 und 10 führen zu Verlusten von 156, 164 und 174. Beim Verbrauch bleiben 617 gemeinsame Paare und 463 Ausschlüsse. Die Häufigkeiten hängen vom Versuchsplan ab. Sie sind keine geschätzten Flugrisiken.

Das stationäre HBTF-Modell nimmt 2857 °R als interne Grenze an. Die am inneren Bezug (0,99 / 0,99) konstruierten Schubziele bleiben je Versuchsgruppe fest. Am glatten Rand besitzen die beiden Reservegradienten nur eine unabhängige Richtung. Eine gute Vorhersage beider Reserven kann daher die getrennte Identifikation der beiden Faktoren nicht belegen.

## Vorschlag für Phase 6.3

**Welche Kombination vorhandener Messgrößen und Flugbedingungen trennt im stationären HBTF-Modell Effizienz- und Durchsatzfehler auch entlang der für beide Reserven nahezu unsichtbaren Tangente, und wie verändert das die Unsicherheit der Reserven bei festem Schubbedarf?**

Dies ist eine Forschungsfrage zur Entscheidung durch die Koordination. In dieser Phase wurden weder eine neue Diagnosemethode noch eine Übertragung auf DS05 implementiert.

[Ausführung und Datenwörterbuch](AUSFUEHRUNG.md) · [Herleitung als PDF](DIAGNOSTIC_TO_ENERGY_DERIVATIONS.pdf) · [LaTeX](DIAGNOSTIC_TO_ENERGY_DERIVATIONS.tex) · [Formeln](FORMULA_CATALOG_DELTA.md) · [Quellen](SOURCE_REGISTER_DELTA.md) · [Übergabe](PROJECT_CONTEXT_DELTA.md)
