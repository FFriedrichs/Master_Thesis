# Phase 6.1 · Welche Energie kostet derselbe Nettoschub?

**Bedingtes Go für den stationären HBTF-Vergleich.** Bei gemeinsamer Absenkung beider HPC-Kennfeldfaktoren um jeweils 1 % benötigen die neun simulierten Flugpunkte **0,276–0,826 % mehr Brennstoff und 5,80–11,70 K mehr T4**, um denselben Nettoschub zu liefern. Bei unveränderter T4 sinkt der Brennstoffstrom um 0,793–2,273 %, zugleich fehlen 0,800–3,289 % Schub. Wer allein den Brennstoffstrom bei fester Temperatur vergleicht, bewertet damit eine andere Antriebsleistung.

Alle neun Punkte tragen den endlichen Vergleich. Sechs erfüllen das vollständige [Vorabprotokoll](PHASE61_PROTOCOL.md) für lokale Ableitungen. Für vier gesunde Punkte liegt T4 bereits bei 2857 °R. Dort überschreiten alle drei kompensierten Fälle diese historische Vorgabe. Bei einer harten Temperaturgrenze in dieser Höhe wären diese zwölf Lösungen auszuschließen. Eine reale Betriebsfreigabe bleibt offen.

[Reproduktion](AUSFUEHRUNG.md) · [Herleitung](CONSTANT_THRUST_DERIVATIONS.pdf) · [Messwerte](results/operating_points.csv) · [Alle Antwortgrößen](results/comparison.csv) · [Grenzen](RESEARCH_NOVELTY_AND_LIMITATIONS.md)

![Gepaarte Brennstoffantwort für die drei Kennfeldeingriffe](figures/fuel.png)

## 1 · Vergleich und Kontrolle

Für jeden nominalen Punkt von Phase 5.3a wurde der gesunde Nettoschub bei der historischen T4 neu berechnet. Ein separates HBTF-Modell verwendet am untersuchten Off-Design-Punkt den vorhandenen Modus `percent_thrust` mit PC = 1 und diesem Schub als Fn_max. pyCycle löst das Brennstoff-Luft-Verhältnis FAR zusammen mit den Drehzahlen, Strömen, Düsenflächen und Kennfeldbedingungen. Die Brennkammer liefert T4 über CEA. Der Kontrolllauf verwendet den historischen T4-Modus. Treibstoff, Eintrittsbedingungen, Designkalibrierung, Entnahmen und Geometrie bleiben gleich. Jeder Eingriff beginnt am gesunden Zustand des jeweiligen Modus.

Am **REF-Punkt** bei 35.000 ft und Mach 0,8 kompensiert das Modell bei gemeinsamer Degradation einen Verlust von 93,05 lbf. Das kostet gegenüber gesund 1,76 g/s zusätzlichen Brennstoff und 7,98 K. Bei angenommener unterer Heizwertbasis 43 MJ/kg sinkt der Gesamtwirkungsgrad von 30,893 % auf 30,777 %. Die Differenz von 0,116 Prozentpunkten folgt aus derselben Schubleistung bei größerer Brennstoffleistung. Für die Brennkammerrechnung wurde kein Heizwert hinzugefügt.

| REF | Fn in lbf | T4 in K | Brennstoff in kg/s | TSFC in mg/(N·s) | HPC in hp | Nc in rpm |
|---|---:|---:|---:|---:|---:|---:|
| Gesund | 5900,00 | 1587,22 | 0,468869 | 17,865 | 11833,79 | 14705,7 |
| Beide −1 %, T4 fest | 5806,95 | 1587,22 | 0,462040 | 17,887 | 11650,86 | 14670,4 |
| Beide −1 %, Fn fest | 5900,00 | 1595,20 | 0,470633 | 17,933 | 11851,45 | 14708,8 |

## 2 · Endliche Antworten bei konstantem Schub

Spannweiten über neun Punkte, jeweils gegenüber dem **gesunden Zustand desselben Flugpunkts**. Die Extremwerte verschiedener Zeilen können an verschiedenen Stellen auftreten. Prozentwerte beschreiben relative Änderungen. TSFC und Brennstoffstrom ändern sich bei konstantem Fn prozentual gleich.

| Größe | Effizienzfaktor −1 % | Kapazitätsfaktor −1 % | Beide −1 % |
|---|---:|---:|---:|
| Brennstoff und TSFC | +0,231 bis +0,771 % | +0,042 bis +0,103 % | +0,276 bis +0,826 % |
| T4 | +4,72 bis +10,54 K | +0,75 bis +1,95 K | +5,80 bis +11,70 K |
| HPC-Bedarf | +0,080 bis +0,230 % | +0,041 bis +0,063 % | +0,139 bis +0,273 % |
| HPT-Abgabe | +0,078 bis +0,226 % | +0,041 bis +0,062 % | +0,136 bis +0,267 % |
| Nc | −0,219 bis −0,124 % | +0,198 bis +0,212 % | −0,018 bis +0,083 % |
| HPC-Druckverhältnis | −1,339 bis −0,508 % | −0,257 bis −0,031 % | −1,572 bis −0,541 % |
| Tatsächlicher HPC-Wirkungsgrad | −0,981 bis −0,828 % | −0,200 bis −0,089 % | −1,075 bis −1,022 % |
| HPC-Eintrittsmassenstrom | −0,608 bis −0,194 % | −0,107 bis −0,032 % | −0,675 bis −0,236 % |

**Deutung.** Auch bei geringerem Kernstrom steigt der gesamte HPC-Leistungsbedarf. Die am Verdichter benötigte Arbeit je Eintrittsmasse nimmt also zu. Die HPT deckt diesen Zuwachs bei fester Nebenlast praktisch eins zu eins in hp. Die prozentualen Werte unterscheiden sich wegen der 250 hp Grundentnahme. Bei fester T4 fällt der HPC-Bedarf im gemeinsamen Fall um 0,799–2,469 %. Die Randbedingung kehrt das Vorzeichen um.

Bei gleicher Schubforderung steigt die Totaltemperatur nach HPT im gemeinsamen Fall um 0,392–0,881 % und nach LPT um 0,433–0,955 %. Der HPT-Austrittsgesamtdruck sinkt um 0,061–0,278 %. Der statische HPC-Austrittsdruck geht separat in die Auswertung ein. Das HPC-Druckverhältnis verwendet die beiden Gesamtdrücke an Station 25 und 30.

![Temperaturänderung und Überschreitung der historischen Temperaturvorgabe](figures/T4.png)

### Gemeinsamer Eingriff nach Flugpunkt

| Punkt | Sollschub in lbf | Δ Brennstoff in % | Δ T4 in K | Δ Nc in % | Interaktion Brennstoff in pp | Lokale Matrix |
|---|---:|---:|---:|---:|---:|---|
| BODEN | 11476,35 | +0,8263 | +11,36 | +0,0787 | +0,0044 | ja |
| START¹ | 16803,69 | +0,6366 | +11,70 | +0,0772 | +0,0012 | ja |
| STEIG_TIEF | 10547,32 | +0,6203 | +11,69 | +0,0825 | +0,0012 | Schrittweite |
| STEIG_MITTEL¹ | 8883,54 | +0,4970 | +10,46 | +0,0627 | +0,0011 | ja |
| STEIG_TEILLAST | 5421,13 | +0,6080 | +11,04 | +0,0817 | −0,0386 | ja |
| REISE_M07¹ | 5941,07 | +0,2764 | +5,80 | −0,0182 | +0,0038 | Faktorisierung offen |
| REISE_M07_TEIL | 5096,04 | +0,4511 | +9,13 | +0,0484 | +0,0041 | ja |
| REF¹ | 5900,00 | +0,3761 | +7,98 | +0,0209 | −0,0075 | Knick |
| REISE_TEILLAST | 4359,70 | +0,5159 | +10,52 | +0,0765 | +0,0010 | ja |

¹ Gesunde Vorgabe 2857 °R. BODEN ist ein bodennaher Punkt mit Mach 0,001. Bei Teillast ändert sich auch der Sollschub. Die Unterschiede trennen daher keinen isolierten Höhen- oder Mach-Effekt ab.

## 3 · Wie die Kompensation die lokale Antwort verändert

Am freigegebenen Punkt STEIG_MITTEL beträgt die normierte Brennstoffsteigung nach dem Effizienzfaktor bei fester T4 +1,38892. Der Beitrag durch die Temperaturanpassung beträgt −1,80334. Die Summe ist −0,41442 pro Faktoreinheit. Bei einer **Verringerung** des Faktors um 0,01 sagt die lokale Rechnung damit +0,41442 % Verbrauch voraus. Die separate Schublösung liefert +0,41619 %. Beide Beiträge enthalten das innere Triebwerksgleichgewicht.

Die [9×2-Matrix](results/sensitivity_matrix.csv) enthält dimensionsbehaftete und durch den gesunden Ausgangswert dividierte Steigungen. In den sechs freigegebenen Fällen bilden die beiden normierten Spalten Winkel von 36,17° bis 58,64° bei kleinsten Singulärwerten von 0,220 bis 0,247. Ohne TSFC und HPT verbleiben 37,73° bis 61,51°. Die Signaturen sind im Modell lokal linear unabhängig. Die Effizienzspalte ist stärker. Der unterschiedliche Drehzahlsinn hilft, obwohl der gemeinsame Eingriff fast keine Drehzahländerung hinterlassen kann. Die Spannweite der Winkel für die tatsächlich gefahrenen 1-%-Verluste beträgt über alle neun Punkte 36,42° bis 60,11°.

![Die beiden isolierten Kennfeldeingriffe verschieben die Drehzahl gegenläufig](figures/Nc.png)

**Interaktion und Linearisierung.** Die Interaktion ist der gemeinsame Effekt abzüglich beider einzeln nachgerechneter Effekte. Bei STEIG_TEILLAST ergeben +0,54731 % und +0,09927 % zusammen rechnerisch +0,64658 %, beobachtet werden +0,60803 %. Das entspricht −0,03855 pp. Dabei wechseln LPC-Rline und HPC-Drehzahlkoordinate im Versuchsset die Zelle. Der Beitrag einzelner Zellwechsel ist damit noch nicht isoliert. Die lokale lineare Prognose aus der gesunden Matrix beträgt hier +0,59557 %. Ihr Fehler von +0,01245 pp ist der größte absolute Brennstofffehler beim gemeinsamen Eingriff unter den sechs freigegebenen Punkten. Die lokale Tangente und die Summe zweier endlicher Änderungen beantworten verschiedene Fragen.

## 4 · Numerische Prüfung

[Solver und Bilanzen](results/solver_audit.csv) · [Archivabgleich](results/archive_check.csv) · [Ableitungen je Kanal](results/derivative_checks.csv) · [Freigaben](results/verification.csv) · [Spaltengeometrie](results/signatures.csv)

- 234 von 234 protokollierten Zuständen bestanden die Prüfungen. Darunter sind 108 Schublösungen und 126 T4-Lösungen einschließlich der Differenzenendpunkte. Alle 36 historischen Kontrollen (gesund und drei Eingriffe je Punkt) stimmen in den 16 verglichenen Größen mit den archivierten CSV-Werten überein.
- Der größte absolute Schubfehler beträgt 1,96·10⁻⁶ lbf oder weniger, der größte relative 3,09·10⁻¹⁰ oder weniger. Die maximale neu ausgewertete Residualnorm beträgt 8,43·10⁻⁷. Newton verwendet intern die historische absolute Toleranz 10⁻⁸. Das separate Kriterium für erneut ausgewertete Residuen beträgt 10⁻⁶.
- Maximale absolute Massenfehler für HPC und Gesamttriebwerk betragen 1,78·10⁻¹⁴ und 1,14·10⁻¹³ lbm/s. Die größte Abweichung der Enthalpiestrombilanzen für HPC, Brennkammer, HPT und LPT beträgt 7,28·10⁻¹² Btu/s. Dies sind interne Konsistenzprüfungen im CEA-Bezug.
- Die Wellenresiduen erreichen höchstens 5,31·10⁻⁵ hp (HP) und 1,69·10⁻⁵ hp (LP), gerundet. Der separate Vergleich HPT − HPC − 250 erreicht 1,585·10⁻⁴ hp. Die Differenz zum HP-Residual folgt aus dem gerundeten Drehmomentfaktor 5252,11 gegenüber 33000/(2π). Die Rückrechnung mit beiden Konstanten stimmt auf 10⁻⁸ hp. Keine Toleranz wurde angehoben.
- Alle überwachten Betriebskoordinaten liegen im jeweiligen Kennfeld. Die kleinsten SMN-Werte für Fan, LPC und HPC betragen 35,54 %, 9,02 % und 21,88 %. Der heißeste Fall erreicht 2878,06 °R bei START. SMN ist der modellinterne Abstand bei gleicher korrigierter Drehzahl. Diese Prüfung ersetzt keine Betriebsgrenzkarte.
- Acht skalierte erweiterte Systeme haben Rang 10 und Konditionszahlen von 315,5 bis 1833,1. Auf den sechs freigegebenen Punkten beträgt die maximale absolute Abweichung der normierten energetischen Steigungen gegenüber zentralen Differenzen bei h = 0,00025 weniger als 1,51·10⁻⁶. Die Kettenregel und die direkte Schublinearisierung unterscheiden sich dort über alle 23 Kanäle um weniger als 5,76·10⁻¹⁰.

### Warum drei lokale Matrizen gesperrt bleiben

1. **REF.** Die normierten Schubsteigungen nach T4 betragen links 3,1038 und rechts 2,2407. Bewegte Knoten betreffen Fan, LPC und Turbinen. Auch bei fast stabiler zentraler Sekante ist die Tangente nicht eindeutig. Für den Brennstoff bei konstantem Schub ergeben sich links und rechts −0,31452 und −0,26011 pro Effizienzfaktoreinheit.
2. **REISE_M07.** Wie in Phase 5.3a scheitert die Faktorisierung der inneren Gleichungen mit vorgeschriebenen Koordinaten. Die direkte Schublösung, der normierte Hebel 2,1257 und kleine Differenzen sind verfügbar. Der Rang der erweiterten Matrix bleibt ungeprüft. Eine Singularität des gesamten Triebwerks ist damit nicht bewiesen.
3. **STEIG_TIEF.** Die zentrale kleine Effizienzstörung bei festem Schub bleibt mit LPC-Rline 1,596824 bis 1,599209 in einer Zelle. Die größere reicht von 1,593245 bis 1,603015 über den Knoten 1,6. Dadurch weicht die normierte T4-Steigung von −0,63066 auf −0,62057 ab. Die Prüfung beider Schrittweiten bleibt verbindlich.

**Entscheidung.** Die gepaarten Modellversuche tragen eine energetische Interpretation. Für eine allgemeine Trennbarkeit aus realen Sensoren, den Transfer numerischer Steigungen auf DS05 oder eine technische Schubgarantie gibt es keine Freigabe. Die Entscheidung über die Forschungsrichtung der Masterarbeit bleibt offen.

Weitere Abbildungen zeigen [TSFC](figures/tsfc.png), [HPC](figures/HPC.png), [HPT](figures/HPT.png) und [Nettoschub](figures/thrust.png).
