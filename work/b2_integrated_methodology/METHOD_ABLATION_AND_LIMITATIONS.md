# Was ändert sich durch Kalibrierung, Wf und Bias?

Alle Vergleiche verwenden dieselben drei Flugpunktwahrheiten und dieselbe feste lokale Box. Der freie Gain ist die Referenz. Ergebnisse sind deskriptive Beobachtungen aus [Einzelfällen](results/cases.csv) und [Paarvergleichen](results/paired.csv).

## Saubere Kontrolle

Mit sechs Kanälen und ohne Störungen liegen die absoluten mittleren Fehler bei frei geschätztem Gain bei 0,000025 und 0,000098 Faktor-pp. Mit dem fehlerfreien Messwert bei weiter angenommener endlicher Kalibrier-SD sind es 0,000026 und 0,000104 pp. Es gibt keinen durchgängigen Vorteil. Die Wahrheit stammt aus dem nichtlinearen Modell und liegt neben dem lokalen Entwicklungspunkt. Schon ohne Sensorrauschen kann deshalb ein kleiner Modellrest als scheinbarer Gain oder als Änderung der Faktoren erscheinen.

## Wf als siebter Kanal

Gestörte Paare, jeweils sechs Fälle und vier vergleichbare Verbrauchspaare. In beiden Kanalsätzen sind die Endpunkte derselben beiden negativen Rauschfälle unzulässig.

| Messungen und Gain | Effizienz pp | Durchsatz pp | M_T in K | M_F in lbf | q in mg/s |
|---|---:|---:|---:|---:|---:|
| 6 frei | 0,06318 | 0,34057 | 0,05287 | 1,44721 | 9,890 |
| 7 frei | 0,06206 | 0,33517 | 0,04885 | 1,25501 | 7,769 |
| 6 kalibriert | 0,00548 | 0,02708 | 0,04057 | 1,13083 | 11,981 |
| 7 kalibriert | 0,00627 | 0,02668 | 0,03453 | 0,88212 | 9,459 |

Mit Wf sinkt bei kalibriertem Gain der mittlere Durchsatzfehler geringfügig, während der Effizienzfehler steigt. Der gewonnene Kanal beschreibt weitgehend die starke Richtung. Bei START steigt der kleinste kalibrierte Eigenwert nur von 266,226 auf 266,320. Ein tatsächlich separat verfügbarer Durchflussmesser mit dem unterstellten unabhängigen Fehler ist nicht belegt. Der kleinere Verbrauchsfehler bei zusätzlicher Beobachtung derselben Modellgröße ist nur als Vergleich der Messkonfigurationen interpretierbar.

## Systematischer Kalibrierfehler

Der Stress erhöht ausschließlich die externe Gain-Ablesung um 0,05 Gain-Prozentpunkte. Verglichen wird nur mit den identischen positiven Rauschfällen, sechs Kanäle, N = 3. Die lokale Arbeitsinformation am Zentrum bleibt unverändert.

| Variante | Effizienz pp | Durchsatz pp | M_T in K | M_F in lbf |
|---|---:|---:|---:|---:|
| Frei | 0,05033 | 0,27524 | 0,05147 | 1,41123 |
| Kalibriert | 0,00549 | 0,02711 | 0,04063 | 1,13234 |
| Kalibriert mit Bias | 0,03964 | 0,22099 | 0,04954 | 1,25855 |

Beim Teillastpunkt verschlechtert sich der Durchsatzfehler von 0,00486 auf 0,21599 pp. Zugleich sinkt der Schubfehler von 0,10469 auf 0,02449 lbf. Der geschätzte Zustand wechselt im Fn-Modus die HPC-NcMap-Zelle. Die thermische Fehlerprognose beträgt +0,01107 K, der direkte Fehler −0,01561 K. Mit Wf ergibt sich ebenfalls eine Umkehr (+0,00753 gegenüber −0,01942 K). Die Klasse bleibt dank großer Teillastreserve eindeutig. Eine richtige Klasse kann somit auch einen ungenauen lokalen Effekt verdecken.

## Belastbarkeit

Die Rückgewinnung formaler Information bei festen Spalten ist algebraisch gesichert. Die getrennten Schätzfehler sanken bei beiden Kanalsets unter beiden Störungsvorzeichen in diesen drei Punkten. Der Pilot prüft nur einen gezielt tangentialen Wahrheitsversatz pro Zentrum und eine einzige Rauschskala. Die drei antithetischen Paare sind keine sechs unabhängigen Stichproben. Die Stressrichtung ist einseitig. Weder eine Kalibrierkennlinie noch eine erforderliche Mindestpräzision ist ableitbar.

Wahrheit und Vorwärtsableitung beruhen auf demselben stationären HBTF. Die Diskrepanz besteht hier vorwiegend aus lokaler Approximation und numerischen Resten. Unbekannte Last, andere Degradationsarten, Drift und korrelierte Modellfehler können die Ergebnisse verändern. Das feste Schubziel ist Teil der Modellbedingung. Die 2857 °R sind ein Szenariowert. Es fehlen eine instrumentenspezifische Kalibrierung, eine belastbare Abbildung auf DS05 und Wahrheiten mit tatsächlichem Defizit.
