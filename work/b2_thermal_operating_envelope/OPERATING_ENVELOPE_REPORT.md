# Wie viel Schub bleibt bei begrenzter Turbineneintrittstemperatur?

**Phase 6.2a · Stationäres HBTF mit zwei HPC-Kennfeldfaktoren**

Von 81 Sollschubfällen haben **45 positive Reserve, vier liegen genau am Limit und 32 sind unter der angenommenen T4-Schranke unerfüllbar**. Die beiden unabhängig gerechneten Vorzeichentests stimmen in allen 81 Fällen überein. Das größte Schubdefizit tritt bei START und je 2 % Faktorverlust auf. Der Sollschub von 16.804 lbf erfordert dann 2900,35 °R. Unter der Grenze von 2857 °R fehlen 24,09 K und 912,41 lbf beziehungsweise 5,43 % des Sollschubs.

Der zentrale Befund für die Diagnose ist die **gemeinsame Grenze der beiden Reserven**. An einem glatten aktiven Rand ist der Gradient der Schubreserve ein positives Vielfaches des Gradienten der Temperaturreserve. Zwei korrekt geschätzte Margen können deshalb mit einer Verwechslung der beiden Gesundheitsfaktoren vereinbar sein.

[Alle 81 Fälle](results/envelope.csv) · [Numerische Prüfergebnisse](results/verification.json) · [Herleitung](OPERATING_ENVELOPE_DERIVATIONS.pdf) · [Ausführung](AUSFUEHRUNG.md)

## 1 · Gestaltung des Experiments

Die neun Sollpunkte aus 6.1 enthalten sechs unterschiedliche Kombinationen aus Flughöhe und Machzahl. Je Punkt ist der bei gesunder Karte und historischer T4-Vorgabe berechnete Nettoschub das feste Ziel. ISA-Abweichung, Designparameter, Geometrie, Entnahmen und übrige Skalierungen bleiben konstant. Die beiden Faktoren multiplizieren die Effizienz- und Durchsatzskalierungen des HPC. Die Bewegung auf den Kennfeldern beeinflusst den tatsächlichen Wirkungsgrad und den Massenstrom zusätzlich.

Für jedes Paar aus {1,00 / 0,99 / 0,98}² bestimmt zuerst der unbeschränkte Schubabgleich den Temperaturbedarf. Die Differenz zur Schranke ist M_T. Eine getrennte Rechnung mit T4 als Lastvorgabe bestimmt die verfügbare Schubkraft. Die Differenz zum Sollschub ist M_F. Bei gleicher Flugbedingung und gleichen Faktoren nutzen zwei verschiedene Anforderungen dieselbe Schubgrenze. Das ergibt 54 Lastpfade für 81 Sollschubfälle. Die [Freiheitsgradanalyse](DEGREES_OF_FREEDOM_AUDIT.md) begründet die eindimensionale Suche, die [numerische Prüfung](SOLVER_AND_BOUNDARY_AUDIT.md) dokumentiert Rang, Bilanzen und zulässige Ableitungen.

**Bedeutung des Limits.** 2857 °R entsprechen 1587,22 K. Das Modell gibt die Totaltemperatur der Strömung am Brennkammeraustritt vor. Der Wert ist eine interne Annahme. EGT, ITT, Metalltemperatur und zugelassene Betriebsgrenzen erfordern jeweils eigene Mess- oder Modellbezüge. Bei vier Punkten liegt bereits die gesunde Anforderung genau auf der angenommenen Grenze. Daher ist der Anteil der Überschreitungen wesentlich durch die Versuchswahl bestimmt.

![Erreichbarkeit des gesunden Sollschubs](figures/envelope.png)

## 2 · Gemeinsame Verschlechterung auf 0,98 und 0,98

Die folgende Tabelle zeigt die Ecke mit beiden Verlusten von 2 %. Der verfügbare Schub gilt für den geprüften Ast. Ein Strich kennzeichnet unerreichbaren Sollschub. Prozentuale Verbrauchsänderungen beziehen sich auf den jeweiligen gesunden Sollpunkt.

| Sollpunkt | ft / Mach | Soll [lbf] | Bedarf [°R] | M_T [K] | Verfügbar [lbf] | M_F [lbf] | M_F [%] | Mehrverbrauch [%] |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| REF | 35.000 / 0,8 | 5.900,00 | 2.887,71 | −17,06 | 5.697,39 | −202,61 | −3,43 | – |
| REISE_M07 | 35.000 / 0,7 | 5.941,07 | 2.879,75 | −12,64 | 5.832,71 | −108,36 | −1,82 | – |
| START | 0 / 0,2 | 16.803,69 | 2.900,35 | −24,09 | 15.891,28 | −912,41 | −5,43 | – |
| STEIG_MITTEL | 20.000 / 0,6 | 8.883,54 | 2.894,95 | −21,08 | 8.517,42 | −366,12 | −4,12 | – |
| REISE_TEILLAST | 35.000 / 0,8 | 4.359,70 | 2.638,21 | 121,55 | 5.697,39 | 1.337,69 | 30,68 | 1,038 |
| REISE_M07_TEIL | 35.000 / 0,7 | 5.096,04 | 2.734,29 | 68,17 | 5.832,71 | 736,67 | 14,46 | 0,924 |
| STEIG_TEILLAST | 20.000 / 0,6 | 5.421,13 | 2.540,36 | 175,91 | 8.517,42 | 3.096,29 | 57,12 | 1,227 |
| STEIG_TIEF | 10.000 / 0,4 | 10.547,32 | 2.792,46 | 35,85 | 11.475,57 | 928,25 | 8,80 | 1,248 |
| BODEN | 0 / 0,001 | 11.476,35 | 2.441,22 | 230,99 | 19.967,72 | 8.491,36 | 73,99 | 1,662 |

Bei REF, REISE_M07, STEIG_MITTEL und START verfehlen sämtliche acht degradierten Kombinationen das Ziel. Die anderen fünf Punkte behalten über das ganze Raster positive Reserve. Unter ihnen hat STEIG_TIEF bei je 2 % Verlust die kleinste verbleibende thermische Reserve von 35,85 K und eine Schubreserve von 928,25 lbf. Das Raster umfasst damit vier gesunde Randpunkte und keinen Übergang im Inneren eines degradierten Rasterfelds. Eine interpolierte Grenzlinie durch diese Felder wäre unbelegt.

![Temperaturreserve je Rasterfall](figures/thermal_margin.png)

Bei 35.000 ft und Mach 0,7 stehen bei je 2 % Verlust 5.832,71 lbf zur Verfügung. Gegenüber REISE_M07 fehlen 108,36 lbf, gegenüber REISE_M07_TEIL bleiben 736,67 lbf. Die Schubänderung in lbf gegenüber gesund ist für beide Anforderungen gleich. Die Prozentwerte unterscheiden sich durch den Nenner. Die thermischen Reserven haben zusätzlich unterschiedliche Bedarfspunkte.

![Schubreserve relativ zum gesunden Sollschub](figures/thrust_margin.png)

## 3 · Welche Wirkung hat jeder Faktor?

Der einzelne Verlust von 2 % am Effizienzfaktor kostet über die neun Sollpunkte 10,25 bis 21,22 K thermische Reserve. Beim Durchsatzfaktor sind es 1,45 bis 3,95 K. Der Effizienzeingriff ist an jedem Punkt der stärkere. An START vermindern die isolierten Eingriffe die Schubreserve um 4,481 und 0,900 Prozentpunkte des Sollschubs. Gemeinsam beträgt die Abnahme 5,430 Prozentpunkte. Der zusätzliche Verlust gegenüber der additiven Erwartung ist 0,049 Prozentpunkte.

**Thermodynamische Einordnung.** Ein geringerer Verdichterwirkungsgrad erhöht bei gleichem Druckverhältnis den spezifischen Arbeitsbedarf. Im abgeglichenen Triebwerk reagieren zugleich Durchsatz, Druckverhältnis, Wellen und Turbinen. Deshalb ist die Faktoränderung kein unmittelbarer Messwert. Bei STEIG_TEILLAST sinken unter dem gemeinsamen 2-%-Eingriff der tatsächliche HPC-Wirkungsgrad von 0,87538 auf 0,85659, das Druckverhältnis von 7,988 auf 7,877 und der HPC-Eintrittsstrom von 60,04 auf 59,22 lbm/s. Der Sollschub bleibt erreichbar, die erforderliche T4 steigt von 2500,00 auf 2540,36 °R.

**Verbrauch.** Von 49 zulässigen Punkten sind neun gesund und 40 degradiert. Bei je 2 % Verlust liegt der Mehrverbrauch der fünf zulässigen Vergleiche zwischen 0,924 und 1,662 %. Durch den konstanten Schub ändert sich die TSFC relativ im selben Maß. Die [Haupttabelle](results/envelope.csv) enthält kg/s und mg/(N·s) sowie mechanische Drehzahlen, Wellenleistungen, tatsächliche HPC-Kenngrößen und SMN für Bedarfs- und Grenzzustand. Bei Defizit bleiben Verbrauch und TSFC am Sollschub leer. Die Rohbilanz der unbeschränkten Rechnung ist keine betriebliche Verbrauchsprognose.

![Mehrverbrauch bei erfüllbarem Sollschub](figures/fuel_penalty.png)

**Interaktion.** Die gemeinsame Änderung minus beide Einzeländerungen ergibt bei STEIG_TEILLAST +1,775 K für M_T. Das entspricht einem geringeren thermischen Verlust als bei Addition der Einzelwirkungen. Hier beträgt die Verbrauchsinteraktion −0,102 Prozentpunkte und die Wechselwirkung der Schubreserve −0,106 Prozentpunkte. In den vier Bedarfszuständen wechseln die LPC-Rline- und HPC-Nc-Kennfeldzellen. Dieser Befund allein trennt Kennfeldinterpolation und physikalische Kopplung nicht kausal. Die [Einzelschritte](results/finite_changes.csv) enthalten auch die asymmetrischen Kombinationen (1, 2) und (2, 1).

![Abweichung vom additiven Effekt beider Faktoren](figures/interaction.png)

## 4 · Schubmaximum und Aussagekraft der Ableitungen

Die gelösten Stützstellen zeigen wachsenden Schub und wachsende FAR mit steigender T4. Die Temperaturgrenze wird auf allen 54 geprüften Pfaden erreicht. Damit ist der Grenzzustand jeweils der größte verfügbare Schub auf dem abgetasteten zulässigen Lastabschnitt. Die direkte Prüfung der [Nachbarpaare](results/branch_steps.csv) und der [lokalen Steigungen](results/paths.csv) liefert numerische Evidenz. Sie schließt ein unentdecktes Extremum zwischen den Stützstellen oder einen getrennten Lösungszweig nicht aus. Die Linien in der Abbildung verbinden diskrete Gleichgewichte.

![Nettoschub über FAR für sechs Flugbedingungen](figures/load_paths.png)

Die Vorzeichen der Reserven stimmen bei positivem Schubanstieg überein, denn die Schubreserve ist das Integral des abgeglichenen Schubanstiegs vom Temperaturbedarf bis zum Limit. Am gemeinsamen glatten Rand gilt nach [Gl. (13)](OPERATING_ENVELOPE_DERIVATIONS.pdf) die Proportionalität der beiden Zeilen. Die Steigungen der beiden Niveaulinien im Faktorraum betragen bei START jeweils −4,957 und bei STEIG_MITTEL jeweils −4,968. Der auf den Sollschub normierte Fehler der Randidentität liegt höchstens bei 3,47 × 10⁻⁹ pro Faktoreinheit.

Die folgenden Zahlen beziehen sich auf eine **Erhöhung** um eine Faktoreinheit. Bei einem Verlust von einem Prozentpunkt ist für die lokale Prognose mit −0,01 zu multiplizieren. Pro Zahlenpaar steht zuerst die Effizienz, dann der Durchsatz.

| Zentrum | J_T [K] | J_F [lbf] | J_q [kg/s] | Winkel zwischen den Margengradienten |
|---|---:|---:|---:|---:|
| START gesund | 965,69 / 194,81 | 37.024 / 7.469 | Rand | 0° |
| STEIG_MITTEL gesund | 863,39 / 173,78 | 14.993 / 3.018 | Rand | 0° |
| STEIG_TEILLAST gesund | 882,94 / 182,87 | 14.993 / 3.018 | −0,19945 / −0,03992 | 0,321° |
| STEIG_TEILLAST je 1 % Verlust | 934,98 / 192,52 | 15.040 / 3.021 | −0,20630 / −0,04111 | 0,279° |
| BODEN gesund | 1.047,26 / 78,84 | 41.896 / 8.423 | −0,35767 / −0,02487 | 7,063° |

Außerhalb des Randes werden beide Zeilen an unterschiedlichen Lasten ausgewertet. Das erklärt, warum sich bei BODEN die Richtungen stärker unterscheiden können. Der Winkel hängt von den verwendeten Faktorachsen ab und ist kein Nachweis der Messbarkeit. Die [vollständigen Gradienten](results/gradients.csv) lassen gesperrte Werte leer. Kennfeldknoten bei REF, die fehlende offene Faktorisierung bei REISE_M07 und die Schrittweitenabhängigkeit bei STEIG_TIEF begrenzen die Übertragbarkeit. Auch zugeordnete Teillastpunkte können nur teilweise freigegeben sein.

**Lokale und endliche Wirkung.** Bei START sagt die gesunde Tangente für je 2 % Verlust eine Änderung der thermischen Reserve von −23,21 K und der Schubreserve von −889,87 lbf voraus. Die direkte Rechnung liefert −24,09 K und −912,41 lbf. Die [Differenz zur Tangente](results/linear_vs_grid.csv) enthält auch die Krümmung entlang jeder Einzelachse. Sie ist daher von der Vier-Ecken-Interaktion zu unterscheiden.

## 5 · Entscheidung für die weitere Forschung

| Kriterium | Bewertung für diese Phase |
|---|---|
| 1 · Reproduzierbarkeit | **Go.** 72 historische Hauptfälle reproduziert, die T4-Fortsetzung trifft alle 36 historischen T4-Kontrollen innerhalb der vorab festgelegten Toleranz. |
| 2 · Schubmaximum | **Go für den geprüften Ast.** 54 von 54 Pfaden bis 2857 °R mit positiver Lastordnung. Ein globales Maximum des Triebwerks bleibt offen. |
| 3 · Klassifikation | **Go.** Beide Tests stimmen in 81 Fällen überein. 32 Defizite bleiben mit Vorzeichen erhalten. |
| 4 · Sensitivitäten | **Teilfreigabe.** 36 von 60 geprüften Komponenten bestehen einschließlich des inneren Kontrollfalls. Am aktiven Rand kann der begrenzte Schub eine Richtungsableitung haben, auch wenn beide Reserven glatt sind. |
| 5 · Physikalische Interpretation | **Go als Modellszenario.** Unterschiede der Lastanforderung, Effizienz- und Durchsatzverluste sowie ihre Interaktion sind quantifiziert. Keine Zulassungs-, Missions- oder Lebensdaueraussage. |
| 6 · Unsicherheitsstudie | **Bedingtes Go zur Planung.** Der [Entwurf 6.2b](PHASE62B_UNCERTAINTY_PROTOCOL_DRAFT.md) verlangt neue Prüfungen nahe der Grenze. Für ungeprüfte Fehlerverteilungen und eine direkte Übertragung auf DS05 gilt No-Go. |

Ein systematischer Fehler in Richtung der Grenznormalen kann die Entscheidung ändern. Ein tangentialer Fehler kann in beiden Reserven nahezu unsichtbar bleiben. Bei gleichgerichteten Komponenten verstärkt positive Korrelation die lineare Varianz. Die nächste Studie soll diese Aussagen mit direkten nichtlinearen Lösungen überprüfen. Die [Literaturabgrenzung](RESEARCH_NOVELTY_AND_LIMITATIONS.md) ordnet den Beitrag ein. Die übergeordnete Forschungsentscheidung bleibt bei der Koordination der Masterarbeit.
