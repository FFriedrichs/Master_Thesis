# Phase 5.5a · Kalibrierung und diagnostische Genauigkeit auf DS05

## Versuchsaufbau

Sechs äußere Leave-One-Engine-Out-Folds decken dieselben 390 DS05-Development-Flugzyklen ab. Pro Flug werden die acht historischen S4-Punkte und die vollständige 64-Punkte-Stichprobe getrennt ausgewertet. Das Vorwärtsmodell, die Healthy Reference, die Trainingsgrenzen und die konstante Sensorkovarianz A folgen den vorherigen Phasen. B ist die ungruppierte bedingte Kovarianz aus Phase 5.4a. Offizielle DS05-Testdaten bleiben reserviert.

Der historische simulierte Gain hat in den gestörten Szenarien eine SD von 0,01, 0,05, 0,1, 0,25 oder 0,5 %. Zusätzlich wird je Flug eine unabhängige Kalibrierbeobachtung mit SD **0,005, 0,01, 0,025, 0,05, 0,1, 0,25 oder 0,5 %** erzeugt. Die beiden kalibrierten Methoden erhalten pro Flug und Seed genau denselben Wert. Zur Sensitivität setzen wir ±0,05 Gain-Prozentpunkte Bias hinzu. Diese Tests nutzen identische Zufallsziehungen und sind auf saubere Messungen und 0,5 % Gain-SD begrenzt. Die wahren Gain-Werte steuern ausschließlich die Simulation, das ausdrücklich markierte Oracle und die spätere Fehlerauswertung. [Protokoll](protocol.json) · [Kalibrierziehung](results/calibration_draw_audit.csv)

Der Kalibrierterm bewertet in relativer Skala $(b-b_{\rm cal})^2/\sigma_{\rm cal}^2$. Bei der separaten Forest-Kontrolle wird der absolute Nc-Wert durch $1+b_{\rm cal}$ dividiert. J2 mit Null-Gain, J2 mit wahrem Gain (Oracle), freie Inversion, historische Null-Mittelwert-Regularisierung sowie Random Forest mit und ohne Nc bilden die Vergleichsreihe. Die beiden Health-Zielgrößen werden in DS05-Modifikator-Prozentpunkten berichtet. Gain-Fehler stehen separat in Gain-Prozentpunkten. Bei 0,5 % SD werden sechs historische Ziehungen je Flug gleich gewichtet. Die starken Fälle sind zehn Flüge mit Ist-Flow ≤ −0,04. [Mathematik und Einheiten](CALIBRATION_INFORMATION_FRAMEWORK.md) · [Ergebnistabelle](results/calibration_health_metrics.csv)

## Welche Genauigkeit genügt auf DS05-Development?

**0,01 % Kalibrier-SD ist die größte geprüfte Stufe, die alle vorab festgelegten empirischen Kriterien bei beiden Punktbudgets erfüllt.** Auch 0,005 % besteht. Bei 0,025 % liegt die kalibrierte Inversion unter starker Gain-Störung weiter vor dem ebenso kalibrierten Forest. Im sauberen Szenario verfehlt sie bei dieser Genauigkeit jedoch die vorgegebenen Toleranzen für Efficiency und Flow. Bei 0,05 % dreht sich der Vergleich der Flow-MAE zugunsten des kalibrierten Forests. [Empirische Entscheidungstabelle](results/empirical_precision_gates.csv)

| Methode bei 0,5 % historischer Gain-SD | Flow-MAE · 8 Punkte [pp] | Flow-MAE · 64 Punkte [pp] |
| --- | ---: | ---: |
| J2, Gain null | 1,084 | 1,100 |
| J2, historische Null-Mittelwert-Regularisierung | 0,981 | 0,883 |
| J2, Gain frei | 0,497 | 0,469 |
| Random Forest mit Nc | 0,418 | 0,402 |
| Random Forest ohne Nc | 0,373 | 0,382 |
| Random Forest, kalibriert mit 0,01 % SD | 0,135 | 0,157 |
| **J2, kalibriert mit 0,01 % SD** | **0,074** | **0,076** |
| J2, idealer Oracle mit wahrem Gain | 0,063 | 0,061 |

Die Verbesserung des Forests zeigt den Wert der zusätzlichen Kalibrierinformation. Die Inversion mit derselben Beobachtung senkt den Flow-MAE zusätzlich um **45,7 % bei acht** und **51,6 % bei 64 Punkten** gegenüber dem kalibrierten Forest. Gegenüber dem Forest ohne Nc gewinnt sie bei beiden Budgets in allen sechs Engines. Der Efficiency-MAE der kalibrierten Inversion liegt bei **0,0293 / 0,0298 pp** (acht / 64). Der Flow-Makro-RMSE liegt bei **0,121 / 0,122 pp**, der Bias bei **+0,023 / +0,021 pp**. Der kalibrierte Inversfit mit der bedingten Kovarianz B liegt im selben Szenario bei **0,069 / 0,073 pp** Flow-MAE. Die primäre Entscheidung nutzt A. [Health-Metriken je Engine, Regime und Verfahren](results/calibration_health_metrics.csv)

![Empirischer Flow-MAE nach Kalibrierpräzision und Messbudget](figures/kalibrierung_flow_fehler.png)

## Formale Information und empirischer Fehler

Der vorab gewählte Informationsschwellwert verlangt die Rückgewinnung von 80 % des durch freien Gain verlorenen Rang-eins-Anteils bei mindestens 80 % der Flüge. Daraus folgen für A kontinuierliche Modellwerte von **0,02026 %** bei acht Punkten und **0,00731 %** bei 64. Auf dem vorgegebenen Raster entsprechen sie 0,01 % bzw. 0,005 %. Der relative Informationsverlust beim Übergang von bekanntem zu freiem Gain ist eine andere Messgröße als der empirische MAE. **0,01 % besteht bei 64 Punkten die empirischen Tests, obwohl dort nur 16,7 % der Flüge den formalen Rückgewinnungsschwellwert erfüllen.** [Theoretische Genauigkeitsschwelle](results/formal_precision_threshold.csv)

| Budget | Median der Verstärkung, Gain frei | Verstärkung bei 0,01 % Kalibrier-SD | Formale Flow-SD frei → 0,01 % [pp] |
| --- | ---: | ---: | ---: |
| 8 | 1,836 | 0,233 | 1,713 → 0,226 |
| 64 | 0,530 | 0,091 | 0,511 → 0,093 |

Die formalen Werte beruhen auf der lokalen Antwort am äußeren Trainingszentrum und der A-Arbeitskovarianz. Der Rückgewinnungsanteil ist monoton mit der Präzision. Die stärkere relative Anforderung bei 64 Punkten folgt aus der höheren Informationssumme entlang der Gain-Spalte. Ein fester relativer Rückgewinnungsanteil illustriert diesen Effekt, während die **absolute** formale Flow-SD bei 64 Punkten weiterhin kleiner ist. Prognosefehler, Zielgrenzen und die Verteilung der Modellabweichungen wirken zusätzlich auf den empirischen MAE. [Informationskurven](results/calibration_information_curves.csv) · [Information und Fehler je Regime](results/information_vs_empirical_error.csv)

![Formale Informationsrückgewinnung und schwache Richtung](figures/kalibrierung_information.png)

## Gain-Genauigkeit, Bias und aktive Grenzen

Bei acht Punkten, 0,5 % Gain-SD und 0,01 % Kalibrier-SD erreicht die kalibrierte Inversion einen Gain-MAE von **0,0080 pp**. Für den freien Fit beträgt er **0,108 pp**, für die historische Null-Mittelwert-Regularisierung **0,296 pp**. Der gemessene Kalibrierwert ist beim korrigierten Forest selbst der Gain-Schätzwert. Auf diesem Regime sind bei der Inversion 12,4 % der Flow-Koordinaten und 1,2 % der Efficiency-Koordinaten an der Health-Grenze. Die Flow-Grenze ist bei freiem Gain in 49,0 % der Fälle aktiv. Die ±5-%-Gain-Grenze ist in diesen Versuchen inaktiv. Die Kennzahlen pro Koordinate unterscheiden sich vom Anteil aller Flüge mit mindestens einer aktiven Grenze. [Gain-Metriken](results/gain_metrics.csv)

Ein systematischer Kalibrierfehler verändert die mittleren Flussschätzungen trotz gleicher unterstellter Präzision. Bei acht Punkten und 0,01 % SD erhöht ein Bias von **−0,05 pp** den Flow-MAE von **0,074 auf 0,216 pp** und verschiebt den Flow-Bias auf **−0,193 pp**. Bei **+0,05 pp** beträgt der Flow-MAE **0,165 pp**, der Flow-Bias **+0,164 pp**. Die aktive Flow-Grenze nimmt bei positivem Bias auf 56,3 % zu. Die beiden Richtungen sind durch die asymmetrische Zielverteilung und Box unterschiedlich wirksam. In der linearen, am Istwert rückblickend ausgewerteten Diagnose sind bei 0,05 % Kalibrier-SD die Abweichungen zwischen lokal approximiertem und tatsächlich geschätztem Flow-Fehler ohne aktive Grenze im Mittel rund **0,00014 pp**, mit aktiver Grenze **0,192 pp**. [Bedingte Fehlerfortpflanzung](results/diagnostic_propagation.csv)

![Systematischer Kalibrierfehler und Bias](figures/kalibrierung_systematischer_fehler.png)

## Schwere Flow-Fälle und Trainingszielbereich

Bei 0,01 % Kalibrier-SD und acht Punkten verbessert sich der Flow-MAE auf den sechs starken Flügen von Engine 5 von **2,418 auf 0,449 pp** gegenüber freier Inversion. Auf den vier starken Flügen von Engine 6 verbessert er sich **4,468 → 0,448 pp**. Bei Engine 5 bleiben drei Endflüge außerhalb der auf den anderen Engines bestimmten marginalen Flow-Box. Für den äußersten Fall (Zyklus 100) beträgt der mathematische Mindestfehler **1,748 pp**, auch bei genau bekanntem Gain. Der über sechs starke Flüge gemittelte Mindestfehler von Engine 5 liegt bei **0,407 pp**. Insgesamt befinden sich sechs Flüge außerhalb der marginalen Flow-Box, drei außerhalb der marginalen Efficiency-Box und 40 außerhalb der globalen gemeinsamen Health-Hülle. Eine lokale Auswertung verlangt gemeinsame Zielabdeckung durch die historischen 512 W-Nachbarn auf mindestens 75 % der gewählten Zeilen. Das trifft bei acht Punkten auf 295 und bei 64 auf 273 Flüge zu. Die außerhalb der Box mathematisch erzwungenen Fehler sind von Modellfehlern innerhalb der Box und von einer dünnen lokalen Zielabdeckung zu unterscheiden. Die Hüllen werden nur mit Trainingsdaten gebildet und die Istwerte erst in der retrospektiven Zuordnung benutzt. [Trainingsziel-Support](results/retrospective_target_support.csv) · [Fehler und Mindestabstände je Gruppe](results/calibration_health_metrics.csv)

Bei acht Punkten und 0,01 % SD werden in allen sechs Ziehungen die Richtungen aller **26 schwierigen historischen Flow-Kontraste** richtig geschätzt. Die freie Inversion erreicht 8/26, der Forest ohne Nc 15/26. Der Forest mit derselben Kalibrierbeobachtung trifft im Mittel 1/26. Sein durchschnittlicher Flow-MAE sinkt dennoch deutlich. Auf diesen gezielt schwierigen Paaren unterscheidet sich deshalb der Gewinn bei der Einzelprognose vom Gewinn bei der Trennbarkeit. Die paarweise Differenz-MAE liegt bei 0,136 pp für die kalibrierte Inversion, 0,121 pp für das Oracle und 0,818 pp für den ebenso kalibrierten Forest. Die Paare teilen Flüge und sind keine unabhängigen Interventionsdaten. [Cross-Target-Auswertung je historischer Ziehung](results/cross_target_contrasts.csv)

## Reichweite und Überprüfung

Die beobachtete Grenze von 0,01 % bezieht sich auf das gewählte Raster und die historischen DS05-Development-Flüge. Die technischen Anforderungen an ein reales Kalibrierverfahren, seine Stabilität über Flüge und Triebwerke und seine unabhängige Fehlerverteilung bleiben offen. Der Audit vergleicht 120.900 historische Baseline-Vorhersagen, prüft die Schur- und Grenzwertbeziehungen und löst 48 Profile unabhängig mit mehreren Startwerten. Ein kompletter Engine-Fold wurde erneut gerechnet. Alle 28.416 triebwerksbezogenen MAE-, RMSE- und Bias-Tabellenzeilen wurden aus den ausgegebenen Prognosen und Referenzwerten nachgerechnet. Die offiziellen DS05-Testdaten wurden nicht geöffnet. [Numerischer Audit](results/audit.json) · [Wissenschaftliche Entscheidung](PHASE55B_DECISION.md)
