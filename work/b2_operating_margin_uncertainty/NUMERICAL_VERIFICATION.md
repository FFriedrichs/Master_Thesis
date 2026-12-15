# Numerische Verifikation der Phase 6.2b

Die [Prüfkette](AUSFUEHRUNG.md) verwendet die unveränderten Schnittstellen aus 6.1 und 6.2a, das stationäre HBTF-Modell in pyCycle 4.4.0 und OpenMDAO 3.45.2. Die Archive beider Vorphasen wurden geprüft. Der [Prüfplan](PHASE62B_PROTOCOL.md) wurde in 823f743 vor den neuen Modellrechnungen gesichert. Die je Flugpunkt vor der Störungsreihe geschriebenen Pläne sind über SHA-256 den Modellrechnungen zugeordnet. Die beiden Lastprobleme werden unabhängig von der linearen Prognose gelöst.

## Zentren und Lastvorgaben

Die kontrollierten Ziele folgen dem [Entwurf der Vorphase](../b2_thermal_operating_envelope/PHASE62B_UNCERTAINTY_PROTOCOL_DRAFT.md). Der ungestörte innere Faktorpunkt ist (0,99 / 0,99). Eine Konstruktion am Kartenwert (1 / 1) ergäbe am inneren Punkt andere wahre Abstände. Alle Schübe unten sind in lbf gerundet. Die Rechnungen verwenden die vollen Werte in den Zentrumstabellen.

| Flugbedingung | 2852 °R | 2857 °R | 2862 °R |
|---|---:|---:|---:|
| [START](results/centers_START.csv) | 16255,0981 | 16359,5424 | 16464,3748 |
| [STEIG_MITTEL](results/centers_STEIG_MITTEL.csv) | 8655,5582 | 8703,1760 | 8750,9193 |

Die Rückrechnung bei festem Schub trifft alle drei Temperaturvorgaben innerhalb 10⁻⁵ °R. Die Konstruktion bei 2862 °R erzeugt eine unzulässige Anforderung unter dem angenommenen Limit von 2857 °R (1587,22 K). [STEIG_TEILLAST](results/centers_STEIG_TEILLAST.csv) behält 5421,1299 lbf und 187,289 K Reserve. [REF](results/centers_REF.csv) liegt am gesunden Knick mit rund 5900 lbf. REISE_M07 bleibt wegen der ausstehenden Faktorisierung außerhalb des Designs.

## Was wurde gerechnet?

| Phase | Versuche | Akzeptiert | Verworfen |
|---|---:|---:|---:|
| Zentren, Wiederholungen und Differenzen | 124 | 122 | 2 |
| Zwischenschritte und erneute Endpunkte | 4 | 4 | 0 |
| Störungsreihe | 2129 | 2000 | 129 |
| H3 direkt vom Zentrum wiederholt | 16 | 16 | 0 |
| Gesamt | 2273 | 2142 | 131 |

Die 1080 Szenarien benötigen 2160 Zuordnungen zu Bedarfs- und Grenzproblemen. Bei identischen Grenzproblemen werden 160 Zuordnungen wiederverwendet. Alle 2000 verschiedenen Probleme der Serie haben eine akzeptierte Lösung. Die fünf offenen Klassen sind eine Folge der Nullbandregel. Es gab keinen fehlenden Endzustand und keinen nachgewiesenen Astwechsel. Von 103 Szenarien mit Zellwechsel gehören 82 zu START, neun zu STEIG_TEILLAST und zwölf zu REF. Ein Wechsel innerhalb des Gitters verletzt allein keine Kennfeldgrenze.

Die [Liste der Fehlversuche](results/failures.csv) umfasst 103 reine Residualverletzungen, 14 reine Wellenfehler, zwei Kombinationen beider Fehler, acht verfehlte Temperaturvorgaben und vier Ausnahmen im chemischen Gleichgewicht. Die beiden Differenzenfälle am gemeinsamen Grenzpunkt von STEIG_MITTEL und STEIG_TEILLAST mit Effizienzschritt +0,00025 ergaben zunächst eine Residualnorm von 1,00513·10⁻⁶. Ein halber Zwischenschritt ermöglichte jeweils die Lösung am ursprünglichen Endpunkt. Bei START_edge_059, START_edge_060, START_minus_059 und START_minus_060 trat im T4-Modus ein ungültiger Logarithmus in ChemEq auf. Für abgebrochene Rechnungen fehlen entsprechend die nicht erzeugten Zustandsdaten. Die Wiederholungen der Störungsreihe starteten jeweils vom Zentrum.

Beim Sollschubabgleich STEIG_MITTEL minus und seiner Wiederholung meldete OpenMDAO drei Warnungen über stockende innere Iterationen mit möglicher Grenzverletzung, einmal für OD_part_pwr.fan.out_stat und zweimal für OD_part_pwr.byp_nozz.staticMN. Die abschließenden Prüfungen dieser Lösungen bestanden. Die Rohdateien bewahren die Endwerte und die Fehler der verworfenen Versuche. Die Warnungen belegen keine verifizierte Grenzverletzung im Endzustand.

## Größte Abweichungen der akzeptierten Rechnungen

| Größe | Beobachteter maximaler Betrag | Kriterium |
|---|---:|---:|
| Residualnorm | 9,968·10⁻⁷ | ≤ 10⁻⁶ |
| Sollschub relativ | 6,566·10⁻⁹ | ≤ 10⁻⁷ |
| Temperaturvorgabe | 9,611·10⁻⁷ °R | < 10⁻⁶ °R |
| HP / LP Wellenbilanz | 9,6694·10⁻⁵ / 9,1344·10⁻⁵ hp | je < 10⁻⁴ hp |
| HP / LP Komponentenvergleich | 2,4025·10⁻⁴ / 9,1344·10⁻⁵ hp | je < 0,002 hp |
| HPC / Gesamtmassenbilanz | 2,132·10⁻¹⁴ / 1,137·10⁻¹³ lbm/s | < 10⁻⁷ / < 10⁻⁶ lbm/s |
| HPC / Brennkammer | 9,095·10⁻¹² / 1,819·10⁻¹² Btu/s | je < 10⁻⁵ Btu/s |
| HPT / LPT | je 7,276·10⁻¹² Btu/s | je < 10⁻⁵ Btu/s |
| Relativer Sprung in Nc, Eintrittsstrom oder T4 zur lokalen Referenz der Serie | 0,003047 | ≤ 0,10 |

Die archivierten [Prüffelder](results/solver_audit.csv) und [ungerundeten Kennzahlen](results/verification.json) zeigen die teils geringe Distanz zur Toleranz. Keine Schranke wurde gelockert. Höchstens sechs äußere Iterationen, auch bei null Schritten erneute Residualprüfung. Alle 15 Kennfeldachsen im erlaubten Bereich, positive Zustandsgrößen, Wirkungsgrade im Intervall (0,1] und positive SMN. Das kleinste SMN beträgt 8,904 %, am HPC 22,359 %. Die beiden Lastlösungen erfüllen die Ordnungs- bzw. Koinzidenzprüfung des Plans. Diese Prüfung verfolgt den aus 6.2a bekannten lokalen Ast und beweist keine globale Eindeutigkeit.

## Ableitungen, Wiederholung und Archiv

- Bei zwölf lokalen Matrixauswertungen erreichen die fünf skalierten Blöcke die Ränge 8, 8, 9, 9 und 10. Die größte Konditionszahl beträgt 3150,84 bei einer Schranke von 10⁸. Die lokalen Laststeigungen und die Elastizitätsprüfung bestehen. Ein voller Rang allein schließt bewegte Kennfeldknoten nicht aus.
- Die 84 Zeilen der unabhängigen Differenzenprüfung an regulären Zentren bestehen die Zweischrittprüfung mit 0,001 und 0,00025. Die größte normierte Abweichung zur impliziten Ableitung ist 3,66·10⁻⁶, zwischen den Schrittweiten 3,62·10⁻⁶. Die Tests enthalten die unbeschränkte Verbrauchsfortsetzung nur zur Ableitungsprüfung. Alle zwölf REF-Zeilen bleiben für glatte Ableitungen gesperrt.
- Der Zentrumsneustart bestimmt die Wiederholungsschwelle je Ausgabe vor H1 und H2. Sie ist mindestens eine Gleitkommastufe der Bezugsgröße. Bei REF fällt der gesunde Ausgangsvektor mit dem Bezug zusammen. Die [zusätzliche Wiederholung](results/center_restart_check.csv) der acht H3-Fälle vom jeweiligen Zentrum bestätigt alle acht Klassen einschließlich vier offener Entscheidungen. Die maximale Differenz beträgt 2,99·10⁻⁶ K und 1,06·10⁻⁵ lbf. Die lokale Wiederholungsschwelle ist keine globale Fehlerschranke.
- Jede der 210 Vorzeichengruppen enthält vier Gewichte von exakt ¼. Maximale absolute Differenzen zu den vorgegebenen Faktorwerten betragen beim Mittel 1,36·10⁻¹⁹ und bei der Populationskovarianz 8,47·10⁻²². Die Auswahl der Verbrauchspaare wird gegen A und B geprüft.
- Der erneute Aufbau von Plänen, Auswertungen und Abbildungen in einem leeren Ausgabeverzeichnis aus den archivierten Rohdaten ergab bytegleiche Tabellen und vier bytegleiche PNG-Dateien. Dies prüft die Auswertung. Die unabhängigen neuen Modellwiederholungen betreffen die Zentren und die genannten H3-Fälle.
