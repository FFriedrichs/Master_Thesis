# pyCycle-Machbarkeitsprüfung für HPC-Kennfeldvariation

**Masterarbeit B2 · 4. Dezember 2026**

**Technischer Nachweis PASS, wissenschaftliche Verwendung CONDITIONAL.** Im offiziellen High-Bypass-Referenzmodell lassen sich HPC-Efficiency und Flow Capacity am selben Off-Design-Punkt über zwei getrennte Kennfeldfaktoren variieren. Alle neun Rasterfälle und vier symmetrischen Zusatzläufe konvergierten und bestanden die festgelegten Bilanz- und Kennfeldprüfungen. Die sieben Sensoranaloga zeigen unterschiedliche Antworten. Die deutlich nichtlineare Reaktion begrenzt die Aussage eines einzelnen lokalen Jacobians. Der Versuch verwendet ausschließlich pyCycle-Ausgaben und dient keinem Abgleich von DS05-Health-Skalen.

| Kriterium | Bewertung | Beleg |
|---|---|---|
| Reproduzierbarkeit | **PASS** | Separate Codex-Umgebung, Paketversionen fixiert, Git-Tag und Commit verifiziert. Simple Turbojet und Mixed-Flow liefen unverändert. |
| Unabhängige HPC-Variation | **PASS** | Jeweils nur der gewünschte Faktor wird an den Full-Power-Punkt weitergegeben. Der ungestörte Lauf stimmt mit dem Originalmodell überein. |
| Konvergenz | **PASS** | Neun Rasterläufe und vier zentrale Differenzläufe. Alle Hauptkennfeld-Koordinaten und beide Wellenleistungsbilanzen erfüllen die Prüfgrenzen. |
| DS05-beobachtbare Outputs | **CONDITIONAL** | Sieben vergleichbare Stations- und Betriebsgrößen sind verfügbar. Die Stationszuordnung ist dokumentiert. Das Modell liefert idealisierte Größen mit eigenen Kennfeldern und Geometrien. |
| Wissenschaftliche Eignung | **CONDITIONAL** | Für einen modellbezogenen kontrollierten Versuch geeignet. Übertragbarkeit, Messrauschen und das Verhalten an weiteren Betriebspunkten bleiben offen. |

## Installation und offizielle Beispiele

Verwendet wurden **Python 3.12.14**, **om-pycycle 4.4.0**, **OpenMDAO 3.45.2**, **NumPy 2.3.5**, **SciPy 1.18.1** und **Matplotlib 3.10.8**. Die Runner verwenden das installierte PyPI-Paket. Die Originalbeispiele stammen aus Tag 4.4.0, Commit `867f1d6acb340d5a9840ce5a53345aa8893ce133`. `pip check` meldet keine defekten Abhängigkeiten. [Offizielles Repository und Release](https://github.com/OpenMDAO/pyCycle/tree/4.4.0)

| Beobachtung | Lösung und Prüfung |
|---|---|
| Die automatische Installation löste NumPy 2.5.5 auf. Das High-Bypass-Original scheiterte in `pycycle/thermo/cea/props_rhs.py:99` mit `ValueError: setting an array element with a sequence`. | Die Stelle weist ein Array mit einem Element einem Array-Skalar zu. Derselbe Minimalfall schlägt in 2.5.5 fehl. NumPy wurde in der separaten Umgebung auf 2.3.5 fixiert. Der OpenMDAO-Abhängigkeitsbereich erlaubt diese Version. |
| Der Simple Turbojet berechnete seine Betriebspunkte, brach beim Kennfeldplot mit `NoneType.figure` ab. | Matplotlib 3.10.8 wurde als Plot-Abhängigkeit ergänzt. Der unveränderte Plotcode läuft mit dem Headless-Backend Agg. |
| Eine erste Residualprüfung des Simple Turbojet hatte nur die absolute Toleranz angewandt. | Die erneute Prüfung wertet die originalen absoluten und relativen Newton-Kriterien aus. Alle drei Punkte erfüllen das relative Kriterium. |
| Beim Auslesen des High-Bypass-Zustands waren mehrere Einheitenschreibweisen am promoteten HPC-Druckeingang mehrdeutig. | Der Runner liest die eindeutigen verbundenen Stationsausgänge. Die Modelldefinition und der Löser bleiben dabei unverändert. |

Der **Simple Turbojet** endete mit Exit-Code 0. Die finalen relativen Newton-Residualnormen für Design, OD0 und OD1 sind 8,09·10⁻¹⁰, 7,17·10⁻⁷ und 1,17·10⁻⁸ bei `rtol=1e-6`. Der Design-Nettoschub beträgt rund 11.800 lbf. Das Original schreibt Stations-, Burnerkammer-, Wellen- und Kennfeldinformationen.

Der **Mixed-Flow Turbofan** endete ebenfalls mit Exit-Code 0. Die finalen absoluten Newton-Residualnormen betragen 4,69·10⁻⁸ für Design und 3,05·10⁻⁸ für Off-Design bei `atol=1e-6`. Für Off-Design gibt das Original 5.124,48 lbf Nettoschub, 1.254,60 °R HPC-Austrittstemperatur und 148,49 psia HPC-Austrittsgesamtdruck aus. Der Nachbrenner verbraucht in diesem Zustand 2,0172 lbm/s Kraftstoff. Für die Sensitivitätsmatrix dient deshalb das offizielle, nachbrennerfreie **High-Bypass-Referenzmodell**. [Mixed-Flow-Beispiel](https://github.com/OpenMDAO/pyCycle/blob/4.4.0/example_cycles/mixedflow_turbofan.py) · [High-Bypass-Beispiel](https://github.com/OpenMDAO/pyCycle/blob/4.4.0/example_cycles/high_bypass_turbofan.py)

## Kontrollierte Intervention

Im Design berechnet das Verdichterkennfeld `s_eff = eff / effMap` und `s_Wc = Wc / WcMap`. Im Off-Design multipliziert der Kennfeldblock `effMap` und `WcMap` mit den jeweiligen Skalierungen und löst den Kennfeldarbeitspunkt gegen den korrigierten Zustrom und die korrigierte Drehzahl. Das Mixed-Flow-Beispiel verbindet die beiden Faktoren explizit mit dem Design. Im High-Bypass-Beispiel kommen dieselben Verbindungen aus den Standard-Design-to-Off-Design-Verbindungen des Verdichters. [Kennfeldformeln](https://github.com/OpenMDAO/pyCycle/blob/4.4.0/pycycle/elements/compressor_map.py#L79-L148) · [Design-to-Off-Design-Verbindungen](https://github.com/OpenMDAO/pyCycle/blob/4.4.0/pycycle/mp_cycle.py#L250-L278)

Der eigene Runner legt einen OpenMDAO-Multiplikator ausschließlich in die beiden Verbindungen zum Off-Design-Punkt `OD_full_pwr`. Dabei bleiben die Designfaktoren, die Hochdruckverdichter-Skalierungen für Druckverhältnis und Drehzahl, die Querschnitte, die Regelungsform des zweiten Off-Design-Punkts (mit Schubreferenz aus dem Full-Power-Punkt) sowie alle offiziellen Komponenten erhalten. Der Lauf mit beiden Faktoren gleich eins stimmt mit dem Originalmodell am selben Punkt für alle protokollierten Ausgänge numerisch überein. Alle pyCycle-Originaldateien sind unverändert.

Der Betriebspunkt bleibt bei **35.000 ft, Mach 0,8, ISA-Abweichung 0 °R und T4-Sollwert 2.857 °R**. T4 ist die Hauptbrenner-Austritts- und HPT-Eintrittstemperatur. Der Löser stellt Kraftstofffluss, Drehzahlen, Ströme und Schub entsprechend den eingebauten Gleichgewichtsbedingungen ein. Der Eingriff hält die äußeren Randbedingungen sowie den T4-Sollwert fest. Er erlaubt, dass sich der innere Arbeitspunkt verschiebt. Die Faktoren `{1,00; 0,99; 0,97}` sind relative Multiplikatoren der Kennfeldskalierungen des Referenzmodells. Ihr direkter numerischer Bezug zu den DS05-Health-Modifikatoren ist ungeprüft.

Zuerst werden die beiden Einzeländerungen um −1 % geprüft. Das Raster umfasst neun Fälle. Vier Zusatzläufe mit je einer symmetrischen Änderung um ±0,5 % liefern zentrale Differenzen. Jede Variante startet vom gleichen Nominalzustand. Die Prüfung umfasst die tatsächliche Weitergabe der beiden Faktoren, die Solver-Residualnormen, Wirkungsgrade zwischen null und eins, Kennfeldkoordinaten, die HPC-Massenbilanz mit drei Zapfströmen, die HPC-Enthalpie- und Schaftleistungsbilanz sowie die Nettowellenleistungen von HP- und LP-Welle. Die geprüften Kennfeldgrenzen betreffen die Hauptkennfeld-Koordinaten von Fan, LPC, HPC, HPT und LPT.

Für den Jacobian wird die zentrale Differenz durch den Betrag des nominalen Sensorwerts geteilt. Dadurch werden °R, psia, rpm und lbm/s als relative Antworten vergleichbar. Diese Gewichtung entspricht einer Betrachtung bei gleicher relativer Skala je Signal. Sensorunsicherheiten und Kovarianzen wurden nicht kalibriert. Die Konditionszahl, der Rang und die Kosinusähnlichkeit beziehen sich auf die sieben dokumentierten Sensoranaloga an diesem Betriebspunkt.


## Ergebnisse der Sensitivitätsmatrix

Maximale Residualnorm des ausgewerteten Off-Design-Punkts **2,70·10⁻⁷**. Die größte Abweichung in der HPC-Massenbilanz beträgt 7,11·10⁻¹⁵ lbm/s, in der HPC-Energiebilanz 3,64·10⁻¹² Btu/s und in der Wellenleistungsbilanz 5,31·10⁻⁵ hp. Alle Prüfwerte sind in `sensitivity_runs.csv` zusammen mit den Grenzen und pro Run ausgewiesenen Prüffeldern dokumentiert. Die korrigierte Stromformel, die tatsächlichen Faktoren und die zentralen Differenzen wurden aus den CSV-Werten separat nachgerechnet. Der Auslassdruck Ps30 ist in jedem Lauf kleiner als der HPC-Austrittsgesamtdruck.

| Messgröße | Einheit | Nominal | Nur Eff-Faktor 0,99 | Nur Flow-Faktor 0,99 |
|---|---|---:|---:|---:|
| HPC-Eintrittstemperatur | °R | 641,883 | 641,024 | 641,674 |
| HPC-Austrittstemperatur T30 | °R | 1276,476 | 1275,373 | 1276,387 |
| HPT-Austrittstemperatur T48 | °R | 2052,072 | 2052,065 | 2051,930 |
| LPC-Austrittsgesamtdruck P24 | psia | 17,092 | 17,094 | 17,089 |
| HPC-Eintrittsgesamtdruck | psia | 16,919 | 16,921 | 16,916 |
| HPC-Austrittsgesamtdruck | psia | 158,515 | 156,536 | 158,095 |
| HPC-Austrittsstatikdruck Ps30 | psia | 152,230 | 150,335 | 151,828 |
| Kernwellendrehzahl Nc | rpm | 14705,700 | 14646,511 | 14728,751 |
| Kraftstoffmassenstrom Wf | lbm/s | 1,033680 | 1,021410 | 1,030998 |
| Korrigierter HPC-Eintrittsstrom | lbm/s | 54,495 | 53,772 | 54,351 |
| HPC-Wirkungsgrad | 1 | 0,870700 | 0,863395 | 0,868971 |
| Nettoschub | lbf | 5900,000 | 5823,764 | 5883,619 |

Bei −1 % Eff-Faktor sinkt die mechanische Kernwellendrehzahl um 59,19 rpm. Bei −1 % Flow-Faktor steigt sie um 23,05 rpm. Der korrigierte Eintrittsstrom sinkt im Eff-Fall stärker als im Flow-Fall. Das illustriert, dass die voneinander unabhängig eingespeisten Kennfeldfaktoren mehrere gekoppelte Zustandsgrößen verändern.

Simulierte relative Änderungen bei den beiden Einzelfällen:

| Signal | −1 % Eff-Faktor | −1 % Flow-Faktor |
|---|---:|---:|
| T24 | −0,134 % | −0,033 % |
| T30 | −0,086 % | −0,007 % |
| T48 | −0,000 % | −0,007 % |
| P24 | +0,011 % | −0,016 % |
| Ps30 | −1,245 % | −0,264 % |
| Nc | −0,402 % | +0,157 % |
| Wf | −1,187 % | −0,259 % |

Der über sieben Sensoranaloga normierte Jacobian hat **Rang 2**, eine **Kosinusähnlichkeit von 0,736** und eine **2-Norm-Konditionszahl von 6,36**. Seine Singulärwerte betragen 1,483 und 0,233. Die beiden lokalen Antwortprofile sind damit linear unabhängig und deutlich korreliert. Die Balkengrafik zeigt die **aus der zentralen Differenz linearisierten** Antworten, während die Tabelle die tatsächlich simulierten Einzelfälle zeigt.

Die Norm des Linearisierungsfehlers relativ zur Norm der jeweiligen simulierten Sensoränderung beträgt bei −1 % **31,65 % für den Eff-Faktor** und **25,37 % für den Flow-Faktor**. Bei −3 % beträgt sie 48,40 % bzw. 28,19 %. Schon die getrennt ausgewerteten einseitigen Steigungen aus ±0,5 % unterscheiden sich relativ zur mittleren Steigung um 77,1 % bzw. 59,0 %. Auch kombinierte Änderungen weisen 33,6–49,8 % relativen Fehler auf. Ein einzelner linearer Sensitivitätsvektor bildet daher selbst dieses kleine Raster nur eingeschränkt ab. Der Rang-2-Befund beschreibt die zentrale Sekante des gewählten Schritts. Er trägt keine umfassende Aussage über die Parameterrückschätzung.

## Übertragbarkeit und Alternative

Für DS05 sind insbesondere Ps30, Wf und Nc als Vergleichsgrößen interessant. Ps30 und Wf ändern sich in beiden Einzelversuchen gleichgerichtet, während Nc sein Vorzeichen wechselt. Der Befund gilt für die T4-Regelung und ein generisches Kennfeld. Bei einer anderen Regelgröße, anderen Kennfeldern oder Messfehlern kann sich das Muster ändern. Die genaue Zuordnung von T24 und P24 zum LPC-Austritt, T48 zum HPT-Austritt und Ps30 zum statischen HPC-Austrittsdruck steht in `sensor_mapping_DS05.md`. [N-CMAPSS-Datenpublikation, Tabelle 5](https://doi.org/10.3390/data6010005)

NASA **AGTF30/T-MATS** wurde dokumentarisch geprüft. `setup_HPC.m` definiert `MWS.HPC.s_Eff` und `MWS.HPC.s_Wc` getrennt. Das Simulink-Modell bindet sie an zwei unterschiedliche Maskenparameter des HPC-Kompressorblocks. Im geprüften Modell sind dies kalibrierte Kennfeldgrößen. Eine externe DS05-kompatible Health-Schnittstelle wurde dabei nicht bestätigt. MATLAB/Simulink und eine passende T-MATS-Version sind die Ausführungsabhängigkeiten. Die README nennt MATLAB 2015aSP1 und T-MATS 1.3. Verfügbare MATLAB-Lizenz, Versionskompatibilität und Parameterübertragbarkeit wären die offenen Voraussetzungen für diesen Alternativweg. [AGTF30-README](https://github.com/nasa/AGTF30#readme) · [HPC-Parameter](https://github.com/nasa/AGTF30/blob/a1521a76930df92ae5611f3454fc612a8b574cdf/AGTF30/SimSetup/setup_HPC.m) · [Simulink-HPC-Block](https://github.com/nasa/AGTF30/blob/a1521a76930df92ae5611f3454fc612a8b574cdf/AGTF30/AGTF30_eng.mdl#L3900-L3920) · [T-MATS](https://github.com/nasa/T-MATS)

## Ausführungsort und Übergabe

Installation und Rechnung liefen im separaten Codex-Projekt `/workspace/work/b2_pycycle` mit eigener Linux-Umgebung `.venv`. Die Experimentdateien liegen unter `work/b2_physics_feasibility`. Für Auswertung und Diskussion lassen sich Bericht, CSVs und Grafik direkt verwenden. Für eine lokale Wiederholung in PyCharm sind der Ergebnisordner, der Code und die fixierte Paketliste übertragbar. Die Windows-Umgebung wird im separaten lokalen Ordner neu erstellt. `environment.txt` enthält die Befehle für beide Systeme.

## Brief for Prof. Xiaowei

We can independently perturb the HPC efficiency and corrected-flow map scalars in the official pyCycle high-bypass turbofan at fixed Mach, altitude and turbine inlet temperature. All 13 cases met the numerical checks, and the seven DS05 sensor analogs showed distinct yet correlated response patterns. The finite-difference Jacobian has rank two at this operating point, while linearization errors for the individual 1% reductions were 25–32%. The open questions are how the pyCycle scalars relate to the DS05 health modifiers and how the response patterns change under realistic measurement noise and different control modes. A representative compressor map or simulator with documented health-parameter definitions would help address those questions.
