# Prüfung von Gleichgewicht, Lastpfad und Grenzübergang

## Was als Lösung zählt

Die [Vorabfestlegung](PHASE62A_PROTOCOL.md) liegt in Commit 45a2ed2d17d3b0cf3da7288756d8081ef126095f. Die archivierten 234 Zustände von Phase 6.1 wurden mit der dortigen Prüfung kontrolliert. Dann wurden deren 72 Hauptzustände mit vier Faktorpaaren, neun Sollpunkten und zwei Lastvorgaben erneut gerechnet. Der größte relative Abstand in den jeweils 35 Vergleichsfeldern war null. Die Eingriffe von 2 % wurden erst danach gerechnet. Die Algorithmen übernehmen DESIGN, die Geometriekopplung, CEA mit Jet-A(g), die Kartendaten und das Matching der festgelegten pyCycle-Revision. Die erzwungene Schubgleichung verwendet den lokal berechneten gesunden Nettoschub, keine gerundeten Tabellenwerte.

Die Newton-Einstellungen sind atol = 10⁻⁸, rtol = 10⁻⁹⁹ und maximal 50 Iterationen. Der nachträgliche Test der erneut ausgewerteten Residualnorm umfasst DESIGN, OD_full_pwr und OD_part_pwr. Die Leistung ist für die beiden pyCycle-Wellen direkt und über eine separate Summe der Komponenten geprüft. Auf der HP-Welle wird die zusätzliche Entnahme von 250 hp abgezogen. Düsenmassenströme und externe Entnahmen schließen die Gesamtmasse, Kühlluft geht in die Turbinenbilanzen ein. Der Brennstoffterm verwendet die Modellenthalpie der Mischung. Die drei Zusatzbilanzen betreffen Brennkammer, HPT und LPT.

Zusätzlich gelten 10 bis 1.000 lbm/s Eintrittsstrom, BPR 2 bis 10, FAR mindestens 0,0001 und beide Wellen mindestens 500 rpm. Die Prüfung umfasst die 15 Kennfeldachsen einschließlich der Turbinen, alle fünf Komponentenwirkungsgrade, positive Drücke, Temperaturen, Schub und mechanische Leistungen in der dokumentierten Vorzeichenkonvention. Kontrolliert werden Temperaturanstieg über HPC und Brennkammer, Temperatur- und Druckabfall über die Turbinen, Totaldruckverhältnis des HPC, feste Design-Skalierungen und positive SMN von Fan, LPC und HPC. Eine konstante alphaMap-Koordinate an einer Gittergrenze ist keine Begrenzung der Last. Eine bewegte Koordinate an einem inneren Knoten kann die Glattheit beeinträchtigen.

## Fortsetzung und Freigabe

Je Flugbedingung und Faktorpaar wird der Lastpfad bei fest vorgegebenen T4-Werten neu gelöst. Bei START beginnt er am oberen Rand und läuft 80 °R abwärts. Für die übrigen Bedingungen führt der Weg von der niedrigeren historischen Last zum Limit. Für die Monotonieprüfung werden die Zustände anschließend nach tatsächlicher T4 geordnet. Die Sollschublösungen oberhalb von 2857 °R prüfen nur die unbeschränkte Fortsetzung. Die Spalte within_limit trennt diese Schritte von den zulässigen Lastabschnitten.

Zwei T4-Werte innerhalb von 10⁻⁵ °R müssen bei FAR, Fn und beiden Drehzahlen auf 10⁻⁶ relativ übereinstimmen. Sonst müssen beide Sekanten ΔT4/ΔFAR und ΔFn/ΔFAR positiv sein. Das geschlossene System liefert zusätzlich an jeder Laststütze DᵤF und DᵤFAR. An einem Interpolationsknoten beschreibt der lokale Wert nur die gewählte Zelle. Die Fortsetzung verwendet auch dort die direkte Ordnung der endlichen Nachbarn. Die 10-%-Prüfung gilt für W, Nc und T4 zwischen Nachbarn und zusätzlich zwischen Faktorvarianten bei gleicher Temperatur. Für Zusatzstützen nach Halbierung löst midpoints.py dazu das gesunde Modell separat.

Die Temperatur- und Schubklassifikation werden unabhängig berechnet. Die Nullbänder betragen 10⁻⁵ °R und 10⁻⁷ des jeweiligen Sollschubs. Beide Vorzeichen einschließlich der Nullklasse müssen übereinstimmen. Ein gültiger unbeschränkter Solverzustand kann die Schranke verletzen. Ein fehlgeschlagener Solverzustand belegt dagegen kein Defizit.

## Fehlermaxima und verworfene Versuche

Der [Zustandsnachweis](results/solver_audit.csv) enthält 370 akzeptierte Rechnungen. Dazu zählen 72 Reproduktionen, 45 zusätzliche Sollschubfälle, 220 Laststützen und 33 zusätzliche Zustände zur Ableitungsprüfung. Die 36 aus dem Basislauf übernommenen Schubfälle werden einmal gezählt. Alle 36 historischen T4-Kontrollen an den Lastpfaden bestehen in den 23 geprüften Ausgaben mit relativer Toleranz 2 × 10⁻⁸ und absoluter Toleranz 10⁻⁶ in den jeweiligen Einheiten.

| Test | Größter Betrag | Grenze |
|---|---:|---:|
| Residualnorm der drei Modellpunkte | 9,7324 × 10⁻⁷ | ≤ 10⁻⁶ |
| Relativer Sollschubfehler | 3,8767 × 10⁻¹⁰ | ≤ 10⁻⁷ |
| Abweichung vom T4-Kommando [°R] | 4,8259 × 10⁻⁷ | < 10⁻⁶ |
| Massenfehler HPC / gesamt [lbm/s] | 1,78 × 10⁻¹⁴ / 1,14 × 10⁻¹³ | < 10⁻⁷ / < 10⁻⁶ |
| HPC / Brennkammer [Btu/s] | 7,28 × 10⁻¹² / 1,82 × 10⁻¹² | je < 10⁻⁵ |
| HPT / LPT [Btu/s] | 7,28 × 10⁻¹² / 5,46 × 10⁻¹² | je < 10⁻⁵ |
| HP / LP direkt [hp] | 9,4744 × 10⁻⁵ / 2,8310 × 10⁻⁵ | je < 10⁻⁴ |
| HP / LP aus Komponenten [hp] | 1,6159 × 10⁻⁴ / 2,8310 × 10⁻⁵ | je < 0,002 |

Der größte beobachtete Iterationszähler am untersuchten Modellpunkt ist 9. Alle 15 Kennfeldachsen bleiben innerhalb der geprüften Grenzen. Das kleinste SMN beträgt 21,77 % am HPC und 7,72 % über alle drei Verdichter. Positive SMN sind Modellindikatoren. Eine dynamische Stabilitätsreserve wurde nicht nachgewiesen.

Zwei zunächst konvergierte Rechnungen verfehlten die nachgelagerten Prüfungen. Die [verworfenen Versuche](raw/attempts_B.csv) bleiben separat erhalten.

- STEIG_MITTEL bei (0,98 / 0,99) und 2857 °R ergab eine Residualnorm von 1,00494 × 10⁻⁶. Ein Zwischenschritt bei 2812,375 °R führte zur akzeptierten Wiederholung des ursprünglichen Ziels.
- STEIG_TIEF bei (0,99 / 1,00) und 2803,5 °R ergab an der HP-Welle −1,02195 × 10⁻⁴ hp. Nach 2776,75 °R bestand der erneute Abgleich auch am ursprünglichen Ziel.

Das ergab 216 reguläre Stützstellen, zwei Zusatzlasten und zwei [gesunde Vergleichsrechnungen](raw/midpoints_B.csv). Keine Toleranz wurde verändert. Für alle 54 Pfade ergeben sich positive lokale Steigungen. Die kleinsten Werte sind 4,316 lbf/°R für DᵤF und 1,136 × 10⁻⁵ je °R für DᵤFAR. Die größte reguläre Laststufe beträgt 91,4 °R. Der größte relative Sprung der geprüften Zustände ist 6,85 % zwischen Nachbarn und 3,20 % im Gesundheitsvergleich bei gleicher T4.

Die [247 Nachbarvergleiche](results/branch_steps.csv) umfassen 206 getrennte Paare im zulässigen Bereich, neun übereinstimmende Kontrollpaare und 32 Schritte zur unbeschränkten Bedarfslösung jenseits der Grenze. Innerhalb des Limits betragen die kleinsten Sekanten 75.617 °R und 381.537 lbf je FAR-Einheit. Bei allen 81 Anforderungen stimmt die Klassifikation beider Reserven überein. Alle 32 Defizitfälle sind bei den vier operativen Verbrauchsfeldern maskiert. Die [maschinelle Prüfung](results/verification.json) hält auch die ungerundeten Maxima fest.

## Lokale Ableitungen

Die Nachrechnung nutzt die archivierten Totale und unabhängig gelösten Störungen aus 6.1 für identische Probleme. Dazu gehören die neun gesunden Schubvorgaben und die vier historischen Volllastbedingungen an der Grenze. Die zwei weiteren Grenzbedingungen für STEIG_TIEF und BODEN sowie das innere Kontrollpaar (0,99 / 0,99) für STEIG_TEILLAST mit zugehöriger Grenze STEIG_MITTEL erhalten eigene Totale und je acht neu gelöste Störungen. Die Kontrollrechnung umfasst außerdem eine Wiederholung des degradierten Sollpunkts. Das ergibt 32 neue Differenzenendpunkte und einen wiederholten Zustand. Für gemeinsame Flugbedingungen bleibt die absolute Schubableitung dieselbe. Nur ihr Normierungswert hängt vom Sollschub ab.

Für jede der 60 Kombinationen aus zehn Zentren, drei Ausgaben und zwei Achsen sind linke, rechte und zentrale Sekante für h = 0,001 und h = 0,00025 aufgezeichnet. Die Normierung nutzt gesunde Bedarfstemperatur, Sollschub oder gesunden Verbrauch. Absoluter normierter Fehler und Schrittvergleich dürfen 0,0005 + 0,01 mal Betrag der normierten Referenz nicht überschreiten. Die beiden Seiten werden bei kleinem h mit 0,001 + 0,02 mal Betrag der normierten zentralen Sekante verglichen. Ein bewegter Knoten, eine Sperre aus 6.1 oder ein fehlender Rangnachweis verhindern ebenfalls die Freigabe. Die Bedingungszahlen stehen in der [Freiheitsgradanalyse](DEGREES_OF_FREEDOM_AUDIT.md).

| Größe | Freigegebene Komponenten von 20 | Maximaler normierter Fehler gegen kleine zentrale Differenz | Größter normierter Schrittunterschied |
|---|---:|---:|---:|
| M_T | 14 | 2,104 × 10⁻⁷ | 7,173 × 10⁻⁷ |
| M_F | 12 | 1,787 × 10⁻⁵ | 1,848 × 10⁻⁵ |
| Brennstoff | 10 | 4,647 × 10⁻⁸ | 6,982 × 10⁻⁷ |

Die Maxima beziehen sich jeweils nur auf die freigegebenen Komponenten. Die Freigabe ist lokal und ausgabenspezifisch. Beide Achsen müssen für einen Zeilenvektor bestehen. Die 120 Tabellenzeilen sind Prüfvergleiche, keine unabhängigen Versuche.

### Gesperrte oder einseitig zu interpretierende Fälle

- **REF** liegt unter anderem auf bewegten Knoten von Fan-Rline, LPC-Nc und beiden Turbinenkarten. Für M_T nach dem Effizienzfaktor liefern die beiden Seiten bei kleinem h 655,45 und 579,12 K je Faktoreinheit. Der einzelne automatische Zellenwert 655,41 genügt nicht als eindeutige Ableitung. Die Schubreserve von REISE_TEILLAST verwendet dieselbe Grenze und erbt deren Sperre.
- **REISE_M07** hat einen verfügbaren geschlossenen Gleichgewichtszustand. Die offene Faktorisierung von OD_full_pwr ist in 6.1 singulär gemeldet. Auch für die Schubreserve von REISE_M07_TEIL fehlt damit die vollständige Prüfung. Die eigene thermische Teillastreserve ist separat geprüft.
- **STEIG_TIEF** wechselt bei der groben Effizienzstörung am Sollschub die LPC-Rline-Zelle. Die zentralen Sekanten für M_T lauten 948,09 und 963,50 K je Faktoreinheit. Trotz enger Übereinstimmung der kleinen Stufe mit der automatischen Ableitung bleibt die 6.1-Sperre für die Bedarfsantworten bestehen. Der gesonderte Abgleich der Schubgrenze besteht.
- **Aktiver Rand** bei REF, REISE_M07, START und STEIG_MITTEL. Die Brennstofftangente im beidseitigen Betrieb ist dort gesperrt. Die Rohsekanten beschreiben die mathematische Fortsetzung des unbeschränkten Sollschubproblems. Für eine operative Aussage kann nur die zulässige Richtung verwendet werden. Die Reserven behalten ihr Vorzeichen. Eine Begrenzung des tatsächlichen Schubs durch min(Soll, verfügbar) hat am Übergang nur Richtungsableitungen.

Am gesunden Rand von START und STEIG_MITTEL kann die Identität J_F = (DᵤF) J_T geprüft werden. Der Hebel wird in lbf/K umgerechnet. Der größte absolute Komponentenfehler geteilt durch den Sollschub beträgt 1,89 × 10⁻¹² bzw. 3,47 × 10⁻⁹. verify.py prüft zusätzlich gegen die neu berechneten Totale der Grenzgleichgewichte. Die Übereinstimmung ist keine unabhängige Messvalidierung.

[Alle Differenzenschritte](results/derivative_steps.csv) · [Sperrgründe](results/local_sensitivities.csv) · [Freigegebene Vektoren](results/gradients.csv)
