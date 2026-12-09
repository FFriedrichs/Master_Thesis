# Referenzpunkt vor Betriebspunktausweitung

Der Nominalzustand bei 35.000 ft, Mach 0,8 und T4 2.857 °R reproduziert alle sieben archivierten Sensoranaloga mit relativer und absoluter Toleranz von je 10⁻⁹. Die ersten beiden zentralen Sekanten bei ±0,1 % und ±0,25 % ändern sich für Efficiency um 0,040 % und für Flow um 0,015 %, bezogen auf die jeweilige Vektornorm bei ±0,1 %. Auch die einseitigen Vektoren ändern sich innerhalb derselben Seite um höchstens 0,193 %.

Die einseitigen Vektoren unterscheiden sich bei ±0,1 % dennoch um 65,2 % für Efficiency und 59,2 % für Flow, gemessen an der Norm ihrer jeweiligen zentralen Sekante. Die beiden Richtungen kreuzen gleichzeitig Tabellenknoten in Fan-, LPC-, HPT- und LPT-Kennfeldern. Da die offiziellen Kennfelder abschnittsweise linear interpoliert werden, ist ein Knick in der Modellantwort plausibel. Das gemeinsame Auftreten belegt die betroffene Interpolationsstelle als mögliche Ursache. Der Beitrag eines einzelnen Kennfelds bleibt ungeklärt.

Die folgenden Versuche verwenden die gemessene zentrale Sekante für einen festen Interventionsmaßstab und weisen ihre beiden einseitigen Richtungen separat aus. Vor der Betriebspunktausweitung wird zusätzlich geprüft, ob engere Solver-Toleranz und entgegengesetzte Startzustände dieselben kleinen Sekanten liefern. Die Entscheidung steht in `stability_gate.json`.

Die strengere Solver-Toleranz 10⁻⁹ und die jeweils entgegengesetzten konvergierten Startzustände ändern die zentralen Vektoren gegenüber dem Standardlauf mit 10⁻⁸ um höchstens 0,000062 %. Die Solver- und Startzustandskontrollen liefern somit dieselbe Sekante. Die beiden einseitigen Vektoren bleiben verschieden. Die Ausweitung wurde als Vergleich von Sekanten und Richtungsantworten freigegeben.
