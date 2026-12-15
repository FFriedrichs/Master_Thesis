# H2 · Korrelation, Bias und Verbrauch

**Gestützt in 28 von 28 Vergleichen.** Bei verschwindendem Bias war die direkte Standardabweichung bei ρ = +0,8 für beide Reserven an allen sieben regulären Zentren und beiden Skalen größer als bei −0,8. Alle Unterschiede übersteigen die jeweilige Wiederholungsabweichung. Keine Umkehr und kein numerisch offener H2-Vergleich. Die [Einzeltests](results/h2.csv) enthalten Steigungsvoraussetzung, Differenz und numerische Schwelle.

## Welche Verteilung wurde geprüft?

Es handelt sich um **hypothetische synthetische Diagnosefehler**. Pro Zentrum ergeben zwei Skalen, drei Korrelationen und fünf Biasvektoren 30 Ensembles. Jedes besteht aus den vier Vorzeichenpaaren mit Gewicht ¼. Die [Definition](PHASE62B_PROTOCOL.md) und die [Erzeugung](design.py) bestimmen alle 840 Störungen ohne Zufallszahl, Begrenzung oder nachträgliche Änderung. Die Eingangsverteilung blieb in allen 210 Versuchen vollständig erhalten.

Für eine Zeile $j$ der lokalen Ableitung beträgt die lineare Varianz $s^2(j_1^2+j_2^2+2\rho j_1j_2)$. Beide Reservegradienten haben je zwei positive Komponenten. Bei positiver Korrelation erhöht der Kreuzterm die Varianz gegenüber dem unkorrelierten Fall. Bei negativer Korrelation kompensieren sich Beiträge teilweise. Eine lineare Verschiebung des Mittelwerts um $J_g b$ ändert die unbedingte lineare Kovarianz nicht.

![Direkte und lineare Streuung bei Bias null an der aktiven Grenze](figures/correlation.png)

| Aktive Grenze, Bias null | s | Einheit | direkt −0,8 | direkt 0 | direkt +0,8 | linear +0,8 |
|---|---:|---|---:|---:|---:|---:|
| START | 0,0005 | K | 0,4153 | 0,4997 | 0,5717 | 0,5717 |
| START | 0,002 | K | 1,6652 | 2,0101 | 2,3046 | 2,2870 |
| START | 0,0005 | lbf | 15,646 | 18,824 | 21,538 | 21,538 |
| START | 0,002 | lbf | 62,855 | 75,934 | 87,083 | 86,150 |
| STEIG_MITTEL | 0,0005 | K | 0,3715 | 0,4469 | 0,5112 | 0,5112 |
| STEIG_MITTEL | 0,002 | K | 1,4859 | 1,7874 | 2,0449 | 2,0449 |
| STEIG_MITTEL | 0,0005 | lbf | 6,377 | 7,670 | 8,775 | 8,775 |
| STEIG_MITTEL | 0,002 | lbf | 25,506 | 30,681 | 35,101 | 35,101 |

## Wo weicht die lineare Erwartung ab?

An der aktiven START-Grenze bei s = 0,002 und ρ = +0,8 ergibt sich ohne Bias ein mittlerer Fehler von −0,02067 K und −0,87383 lbf bei linearer Erwartung null. Die direkte Kreuzkovarianz beträgt 200,69 K·lbf gegenüber linear 197,02 K·lbf. Zwei der vier Fälle wechseln die Interpolationszelle. Die direkte Streuung hängt hier geringfügig vom Bias ab.

| Bias dieses Ensembles | linear K | direkt K | linear lbf | direkt lbf |
|---|---:|---:|---:|---:|
| +0,0005 n | 0,49970 | 0,49111 | 18,824 | 18,522 |
| −0,0005 n | −0,49970 | −0,53419 | −18,824 | −20,265 |
| +0,0005 t | ≈ 0 | −0,02077 | ≈ 0 | −0,877 |
| −0,0005 t | ≈ 0 | −0,02055 | ≈ 0 | −0,869 |

Über alle 210 Ensembles sind die maximalen absoluten Abweichungen zwischen direktem und linearem Mittelwert 0,06057 K und 1,44167 lbf. Für die Standardabweichung sind es 0,05162 K und 1,48531 lbf. H2 prüft die Richtung des Korrelationseffekts bei Bias null. Die beobachteten Abweichungen begrenzen die Genauigkeit der Näherung.

## Wie verändert die Zulässigkeit den Verbrauchsvergleich?

Pro Ensemble bildet die Menge S die Schnittmenge der zulässigen wahren und geschätzten Zustände. Die verbleibende Masse ist die Summe der ursprünglichen Viertelgewichte. Erst für die bedingten Momente werden diese Gewichte durch ihre Summe geteilt. Die [Momententabelle](results/ensemble_moments.csv) enthält Mittelwerte, Standardabweichungen und obere Dreiecke der Kovarianzmatrizen einschließlich der Kreuzterme. Der Bereich margins hat stets volle Masse. Im Bereich fuel_common verwenden beide Methoden dieselbe Auswahl. Unbedingte theoretische Werte bleiben bei Selektion leer.

| Gemeinsame Masse | Ausgeschlossen | Ensembles | Bedeutung |
|---:|---:|---:|---|
| 0 % | 100 % | 62 | Kein Vergleich, davon 60 mit wahrem Defizit |
| 25 % | 75 % | 2 | Ein Paar, bedingte Streuung definitionsgemäß null |
| 50 % | 50 % | 52 | Zwei Paare |
| 75 % | 25 % | 4 | Drei Paare |
| 100 % | 0 % | 90 | Vollständiger Vergleich zulässig |

Bei gleicher Gewichtung der Ensembles verbleiben 478/840 bzw. 56,90 % der Masse. In den Richtungsfällen sind 131/224 und bei REF 8/16 Paare zulässig. Zusammen ergeben sich 617/1080 Fälle (57,13 %). Die übrigen 463 (42,87 %) entfallen auf 304 wahre Defizite, 154 geschätzte Defizite bei wahrer Zulässigkeit und fünf offene Schätzungen. Ein nicht erreichter Sollschub bekommt keine Verbrauchsstrafe.

Im START-Beispiel ohne Bias oben sind nur zwei der vier Paare gemeinsam zulässig. Der bedingte mittlere Fehler des Brennstoffstroms beträgt direkt −0,001087 kg/s und linear −0,001088 kg/s. Die bedingten Varianzen betragen 1,196·10⁻⁸ und 1,199·10⁻⁸ (kg/s)². Die Auswahl bevorzugt hier günstig geschätzte Zustände. Ein Mittelwert der ursprünglichen Faktorfehler von null erzwingt deshalb keinen bedingten Verbrauchsfehler von null.

Das Vierpunktmodell liefert weder eine Messkalibrierung noch eine Posteriorverteilung oder empirische Häufigkeiten extremer Diagnosefehler. Auch eine perfekte Fortpflanzung seiner ersten beiden Momente würde die [Betriebsentscheidung](FEASIBILITY_DECISION_REPORT.md) am Rand nicht absichern.
