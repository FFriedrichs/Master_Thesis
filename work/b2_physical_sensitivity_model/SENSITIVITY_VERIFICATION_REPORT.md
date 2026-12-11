# Phase 5.3a · HPC-Sensitivität im gekoppelten Triebwerksgleichgewicht

**Bedingtes Go für Phase 5.3b.** Die Leistungs- und Gleichgewichtsableitung erklärt, wie eine HPC-Kennfeldänderung gleichzeitig Druckverhältnis, Durchsatz, Leistungsbedarf und Drehzahl verschiebt. Die numerische Validierung unterscheidet glatte lokale Ableitungen von Sekanten über Kennfeldzellen. Der Einsatz in DS05 soll als prüfbare Auswahlhypothese erfolgen, mit foldlokal geschätzten DS05-Sensitivitäten. [Herleitung](PHYSICAL_MODEL_DERIVATION.pdf) · [Protokoll 5.3b](PHASE53B_PROTOCOL.md)

## Versuchsaufbau

Neun gültige Betriebspunkte des etablierten High-Bypass-Turbofan-Modells wurden reproduziert, von bodennah bis 35.000 ft. Der Schwerpunkt liegt am REF-Punkt (Mach 0,8, 35.000 ft, T4-Sollwert 2.857 °R). Fixiert sind der T4-Sollwert je Betriebspunkt, Flugbedingungen, Geometrie, übrige Kartenfaktoren und die ursprüngliche Designkalibrierung. Die Drehzahlen, der Betriebslinienpunkt und der Schub ergeben sich aus dem Abgleich. Der leicht degradierte REISE_M07-Zustand mit beiden Faktoren 0,985 dient einer lokalen Zusatzkontrolle. [Betriebszustände](operating_states.csv) · [Historische Versuchsbedingungen](../b2_operating_identifiability/OPERATING_IDENTIFIABILITY_REPORT.md)

Die Messanaloga sind T24, T30, T48, P24, Ps30, Nc und Wf. Die Stationswerte P24 und T24 stammen vom LPC-Austritt. Der korrigierte HPC-Durchsatz und die korrigierte Drehzahl verwenden den tatsächlichen modellinternen Eintritt hinter Duct 6 (REF: 641,883 °R und 16,919 psia, statt P24 = 17,092 psia). Die Druckratio des HPC kombiniert Gesamtdrücke. $Ps30$ bewertet den statischen Austrittsdruck als Messsignal. [Phasenübergreifende Stationenkarte](../b2_thermodynamic_framework/SENSOR_STATE_MAPPING.csv)

## Was „direkt“ in diesem Versuch bedeutet

**Auf der HPC-Karte** hält die analytische Leistungszerlegung $n,r,T_\mathrm{in},p_{t,\mathrm{in}}$ fest. Dadurch gibt es je eine unmittelbare logarithmische Steigung von −1 für den Effizienzfaktor und +1 für den Durchflussfaktor. Die anschließende Bewegung auf der Karte sowie Eintrittsdruck und -temperatur tragen separat zum Leistungsdifferenzial bei. Am REF-Punkt ändert eine linearisierte Verringerung des Effizienzfaktors um 1 % die Leistung bei festem Kartenzustand um +1,000 %. Mit der Betriebspunktbewegung ergibt das Konstantstoffmodell −1,300 % und CEA −1,290 %. Die alternative $c_p(T)$-Näherung ergibt −1,288 %. Für die Kapazitätsreduktion ergeben sich −0,231 % (konstant), −0,229 % (variabel) und −0,229 % (CEA). Die Stoffwertvariation ist ein Sensitivitätscheck. Die absoluten Leistungs- und Wirkungsgradwerte verbleiben in der CEA-Referenz. [Leistungsbeiträge](power_contributions.csv) · [Kennfeldprüfung](component_map_checks.csv)

**Auf Triebwerksebene** hält $h_\theta$ FAR, Eintrittsmassenstrom, Bypassverhältnis, beide Wellendrehzahlen und vier Turbinenkennfeld-Koordinaten fest. HPC-Rline darf unter diesen Bedingungen reagieren, damit der interne Durchsatzabgleich bei geänderter Kapazität erfüllt bleibt. Die neun Gleichgewichtsresiduen sind T4-Sollabweichung, zwei Düsenflächenabgleiche, zwei Wellenleistungsbilanzen und für beide Turbinen je ein Drehzahl- und Durchsatzabgleich. Das instrumentierte Modell misst die partiellen $R_z,R_\theta,h_z,h_\theta$. Die Summe vergleicht es mit automatischen Totalableitungen des geschlossenen Modells und unabhängigen Finite-Differenzen. [Instrumentierung](equilibrium.py) · [Matrizen](closure_blocks.csv)

| REF-Signal | Effizienz −1 % direkt | über neue Schließung | total | Kapazität −1 % direkt | über neue Schließung | total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| T30 | +0,479 % | −0,564 % | −0,085 % | −4,073 % | +4,071 % | −0,003 % |
| Ps30 | −0,021 % | −1,217 % | −1,237 % | −19,100 % | +18,843 % | −0,257 % |
| Nc | 0,000 % | −0,394 % | −0,394 % | 0,000 % | +0,158 % | +0,158 % |
| HPC-Leistung | +1,000 % | −2,290 % | −1,290 % | −8,499 % | +8,270 % | −0,229 % |
| HPT-Leistung | +0,189 % | −1,451 % | −1,263 % | −1,602 % | +1,378 % | −0,224 % |

Die Tabelle verwendet eine lokale automatische Ableitung in den jeweils gewählten Interpolationszellen. Prozentwerte je Spalte sind auf dasselbe Nominalsignal bezogen. Besonders große gegenläufige Beiträge bei festgehaltenen Schließungsgrößen sind lokale Rechenterme. Sie entsprechen keiner isoliert beobachtbaren Änderung eines stationären Triebwerks. [Vollständige Signaltabelle](direct_and_coupled.csv)

![Direkte und gekoppelte Anteile am REF-Punkt](figures/direct_and_coupled_ref.png)

## Warum Nc auf die beiden Faktoren gegenläufig reagiert

An REF betragen nominell 14.705,7 rpm für Nc, 13.219,1 rpm für korrigiertes Nc, 56,397 lbm/s tatsächlicher und 54,495 lbm/s korrigierter HPC-Massenstrom. HPC-Druckverhältnis und tatsächliche isentrope Effizienz liegen bei 9,369 bzw. 0,8707. Die HPT liefert 12.083,79 hp und der HPC nimmt 11.833,79 hp auf. Die verbleibenden 250 hp entsprechen dem konfigurierten Leistungsentzug auf der HP-Welle. Die Nettoleistung der eingebundenen HP-Welle bleibt daher nahe null, obwohl sich die Leistungen der Komponenten ändern. [Referenzzustand](operating_states.csv)

Für eine physisch festgesetzte HP-Drehzahl kann man nur die übrigen acht Abgleiche erneut erfüllen. Dann bleibt ein HP-Leistungsfehler, den eine externe Leistung aufnehmen müsste. Bei einer Kapazitätsreduktion um 1 % ergibt dieses Modell am REF-Punkt −0,750 % Ps30. Die nach Freigabe der Drehzahl hinzukommende Änderung beträgt +0,493 %, zusammen −0,257 %. Ein bekannter Sensor-Gain ist ein anderer Versuch. [Physisch festes Nc](fixed_nc_physics.csv)

Das HP-Schur-Komplement ergibt an REF $K_H=+2{,}011$ hp/rpm. Nach erneuter Erfüllung der acht übrigen Abgleiche ist der effektive HP-Bilanzantrieb für die beiden **Faktorerhöhungen** −11.646 bzw. +4.676 hp je Faktoreinheit. Aus $\mathrm dN_c/\mathrm d\theta=-G_H/K_H$ folgen +5.792 und −2.326 rpm je Faktoreinheit. Der große feste Flow-Beitrag zur HP-Bilanz (ca. +81.221 hp je Faktoreinheit) wird durch die Anpassung der übrigen Bilanzen weitgehend kompensiert (ca. −76.545 hp je Faktoreinheit). Die netto verbleibende Vorzeichenumkehr gilt für das gekoppelte, T4-geführte Gleichgewicht. Aus dem Vorzeichen von $K_H$ folgt keine Aussage über transiente Stabilität. [HP-Schur-Komplement](shaft_schur_complement.csv)

Über die neun Punkte liefern die archivierten zentralen $h=0{,}001$-Sekanten pro linearisierter Faktorreduktion von 1 % einen Nc-Rückgang von 0,353–0,464 % für Effizienz und einen Anstieg von 0,146–0,182 % für Kapazität. Beide einseitigen Varianten bestätigen die Vorzeichen. Die separaten archivierten −1-%-Versuche liefern an REF −0,402 % und +0,157 %. Damit bleibt der Vorzeichenbefund über das untersuchte HBTF-Regime stabil. [Physikalische Sensitivitäten](physical_separability.csv) · [Endliche Änderungen](controlled_amplitude_nc.csv)

## Validierung der numerischen Ableitungen

Die erste Partition mit nur fünf äußeren Zuständen zeigte in der offenen Auswertung sehr große, sich fast aufhebende Ableitungsbeiträge. Mit festgehaltenen Turbinenkennfeld-Koordinaten wird der bei nahezu flachen korrigierten Turbinen-Durchflusskurven schlecht lösbare Zwischenabgleich in die explizite Schließungsmatrix aufgenommen. Dadurch wird die Abhängigkeit von der lokalen Turbinenkennfeldzelle sichtbar. Die interne Gleichungsliste von CEA und allen Teilkomponenten wird dabei nicht rekonstruiert. [Turbinen-Teilblock](turbine_subblock.csv) · [Schließung](closure_scaling.csv)

**An acht nominalen Punkten** stimmt die direkt ausgewertete Summe $h_\theta-h_zR_z^{-1}R_\theta$ mit der geschlossenen automatischen Sensorableitung überein. Der größte relative Abstand der siebenkanaligen Sensitivitätsvektoren ist $1{,}27\cdot10^{-9}$. Der nur auf die Turbinengleichungen beschränkte normierte Teilblock hat eine Konditionszahl zwischen $3{,}6\cdot10^{12}$ und $5{,}9\cdot10^{13}$. Das gesamte normierte Neun-Zustände-System liegt in den qualifizierten Fällen zwischen rund 403 und 3.105. Die analytische Rekonstruktion aus der HPC-Karte, der korrigierten Zustandsänderung und dem Eintrittszustand reproduziert die damit verglichenen Komponentensteigungen bis auf $6{,}22\cdot10^{-15}$ in relativen Sensitivitätseinheiten. Die Kartenpartialableitungen wurden separat mit zentralen Koordinatenschritten verglichen.

**Unabhängige numerische Kontrollen.** Alle 44 neuen geschlossenen Perturbationen erfüllen die archivierten Bilanz- und Gültigkeitsprüfungen. Mit $h=0{,}00025$ beträgt die relative Abweichung zur automatischen geschlossenen Sensorantwort an den acht nominalen Punkten außer REF höchstens 0,00041 %. Am REF-Punkt wechselt die zentrale Sekante Interpolationszellen. Der Abstand zum automatischen Zweig bleibt bei diesem Schritt etwa 32,7 % für Effizienz und 28,9 % für Kapazität. Die Effizienzspalte liegt auf der Degradationsseite nahe an der analytischen Ableitung (0,04 % Differenz bezogen auf die zentrale Norm). Die Kapazitätsspalte weicht dort etwa 3,8 % ab, was auch gleichzeitig wechselnde Zellen einschließt. Die Unterschiede bleiben bei Variation der Schrittweite sichtbar. [Schrittweiten-Grafik](figures/finite_difference_branch_check.pdf)

**Offene Kontrolle und fehlende Zerlegung.** Am BODEN-Punkt sind alle 494 numerischen Einzelvergleiche der vorgeschriebenen Residuen, Sensoren und Modellzustände verfügbar. Der größte relative Fehler einer der siebenkanaligen offenen Sensitivitätsspalten liegt bei 0,56 %. Am REISE_M07-Punkt bleibt die offene Faktorisierung sowohl nominal als auch bei beiden Faktoren 0,985 singulär. Die geschlossene automatische Ableitung besteht dort die unabhängigen Schrittprüfungen. Die Ursache der offenen Singularität in den verbleibenden inneren Gleichungen wurde nicht eindeutig isoliert. Die beiden direkten Zerlegungen werden als fehlend ausgewiesen. [Numerischer Audit](verification.json)

Eine analytische Ableitung in einer Zelle und eine zentrale Sekante über einen Zellenwechsel prüfen unterschiedliche Dinge. Die einseitigen Steigungen, die wechselnden Koordinaten und beide automatischen Systeme stehen separat in den Tabellen. Bei einer singulären analytischen Faktorisierung wird kein direkter Pfad aus den Finite-Differenzen rückgerechnet. [Numerische Schritte](step_checks.csv) · [Offene Prüfung](prescribed_fd_summary.csv) · [Status je Punkt](analytic_gate.csv)

## Trennbarkeit und Rolle der Nc-Kalibrierung

Die beiden siebenkanaligen, relativ zum Nominalsignal normierten physischen Spalten liegen bei $h=0{,}001$ unter Winkeln von 22,9–51,7°. Ihre kleineren Singulärwerte betragen 0,214–0,234 je Faktoreinheit. Es gibt lokale Rang-zwei-Information für diese zwei variierten Faktoren. Die schwächere Flow-Richtung reagiert auf die Wahl des Betriebspunkts und der Sensorik. [Physikalische Spalten und Singulärwerte](physical_separability.csv)

Für ein unabhängiges 0,1-%-Sensorrauschen gelten die folgenden **modellbasierten lokalen** Flow-SD in Faktor-Prozentpunkten. Ein bekannter Gain bedeutet eine kalibrierte Nc-Messung, während die physische Drehzahl im Gleichgewicht weiterhin veränderlich ist. Das physische Festhalten von Nc wurde separat in $h_\theta$ behandelt. [Tabelle mit vier Kovarianzvarianten](weighted_information.csv)

| Messpunkte | Nc-Gain bekannt | Nc-Gain frei, gemeinsam | Ohne Nc |
| --- | ---: | ---: | ---: |
| 1 × REF | 0,428 | 4,010 | 4,010 |
| 9 × REF | 0,143 | 1,337 | 1,337 |
| 9 verschiedene Punkte | 0,129 | 0,265 | 0,267 |

Bei heterogener korrelierter Arbeitskovarianz lauten die letzten Werte 0,069 / 0,405 / 0,446 pp. Der Einzelpunkt verliert mit freiem Gain dieselbe Information wie beim Weglassen des Nc-Kanals. Mehrere verschiedene Betriebspunkte können zusätzliche relative Drehzahlinformation behalten und zugleich die übrigen Sensorantworten unterschiedlich ausrichten. Diese theoretischen SD sind keine empirischen DS05-Fehler und keine Konfidenzintervalle für reale Flüge. [Rechenkonvention](../b2_mathematical_framework/MATHEMATICAL_FRAMEWORK.md)

![Drehzahlantwort und theoretische Informationswirkung](figures/nc_and_information.png)

## Folgerung

**Go für die physikalische Struktur als Hypothese und Diagnosewerkzeug in 5.3b.** Der direkte und gekoppelte Anteil werden mit festgelegten Koordinaten bestimmt. Die empirische DS05-Antwort und ihre Unsicherheit bleiben aus den jeweiligen Trainingsengines zu lernen. **No-go** für eine numerische Übernahme von HBTF-Kennfeldsteigungen, feste Vorzeichenrestriktionen in DS05 oder eine Behauptung globaler Identifizierbarkeit. Die offiziellen DS05-Testdaten wurden in Phase 5.3a nicht geöffnet. [Literatur und Reichweite](RESEARCH_NOVELTY_AND_LIMITATIONS.md)
