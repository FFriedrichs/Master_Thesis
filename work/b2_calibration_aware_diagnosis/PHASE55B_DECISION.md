# Entscheidung zu Phase 5.5b

**Bedingtes Go für einen kleinen, diagnostisch gewichteten KI-Piloten auf Development.** Phase 5.5a zeigt einen empirischen Vorteil der klassischen Inversion bei einer simulierten, unabhängigen Gain-Beobachtung mit hinreichend kleiner Standardabweichung. Der Vorteil besteht auch gegenüber dem Random Forest mit derselben Zusatzinformation. Der mögliche zusätzliche Vorteil einer diagnostisch gewichteten KI-Verlustfunktion ist die Hypothese für den Folgeversuch.

## Vorab festgelegte Entscheidung

Der primäre Fall ist 0,5 % historischer Gain-SD. Beide Punktbudgets müssen bei derselben Kalibrier-SD mindestens 15 % Flow-MAE gegenüber dem besten nichtkalibrierten Vergleich und 5 % gegenüber dem gleich kalibrierten Forest einsparen. Weitere Bedingungen sind mindestens vier Engine-Gewinne gegenüber dem Forest ohne Nc, höchstens 5 % Mehrfehler bei starken Flow-Fällen gegenüber der besten nichtkalibrierten Variante, im Mittel mindestens 20/26 richtige schwierige Flow-Richtungen und ein sauberer MAE von höchstens 150 % (Flow) bzw. 110 % (Efficiency) der sauberen J2-Referenz.

| Kalibrier-SD | 8 Punkte | 64 Punkte | Interpretation |
| --- | --- | --- | --- |
| 0,005 % | Bestanden | Bestanden | Der Flow-MAE bei 0,5 % Gain-SD liegt nahe am Oracle |
| 0,01 % | Bestanden | Bestanden | Größte geprüfte gemeinsame Stufe |
| 0,025 % | Verfehlt | Verfehlt | Saubere Health-Fehler überschreiten beide Toleranzen |
| 0,05 % und gröber | Verfehlt | Verfehlt | Der ebenso kalibrierte Forest hat bei 0,5 % Gain-SD den kleineren Flow-MAE |

Der formale Rückgewinnungstest ist separat. Er erfordert bei 64 Punkten 0,005 % auf dem Raster, obwohl die empirischen Gates auch bei 0,01 % erfüllt sind. Eine systematische Verschiebung von ±0,05 Gain-Prozentpunkten verschlechtert die ansonsten günstige 0,01-%-Variante merklich. Der größte Flow-Schaden in Engine 5 liegt auch bei gutem Gain-Signal außerhalb des Trainingszielbereichs. [Prüftabellen](results/empirical_precision_gates.csv) · [Formale Schwellen](results/formal_precision_threshold.csv)

## Forschungsauftrag für einen späteren Pilot

Der nächste Pilot sollte nur ein eng gefasstes Experiment prüfen. Identische Daten und Gain-Beobachtungen werden mit einem reinen Sensor-Loss und einem festen, trainingsseitig crossgefitteten und gedämpften Diagnoseoperator verglichen. Die kalibrierte klassische Inversion und der korrigierte Forest bleiben gleich informierte Referenzen. Der Diagnose-Loss muss einen zusätzlichen Health-Vorteil in bislang gehaltenen Engines, auf starken Flow-Fällen und bei schwierigen Kontrasten liefern. Bias der Zusatzmessung und aktive Grenzen werden als gesonderte Belastungen geprüft. Ein besserer Sensorfit oder formale Information reichen für eine Freigabe nicht aus.

**No-go für einen Einsatz- oder Spezifikationsanspruch.** Die Kalibrierunsicherheiten sind hypothetisch. Die Beobachtbarkeit eines hinreichend präzisen, unabhängig kalibrierten Gain-Signals am realen Triebwerk muss separat begründet werden. Der Pilot wurde ausschließlich auf DS05-Development vorbereitet. Es wurde kein neuronales Modell trainiert. [Diagnostischer Loss-Entwurf](DIAGNOSTIC_AI_LOSS_PROPOSAL.md) · [Genauigkeitsbericht](CALIBRATION_ACCURACY_REPORT.md)
