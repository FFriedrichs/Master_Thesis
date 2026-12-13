# Vorschlag für eine diagnostisch gewichtete KI-Verlustfunktion

**Forschungsentwurf.** Phase 5.5a prüft die verfügbare Gain-Information mit dem historischen inversen Modell und dem kalibrierten Forest. Dieser Entwurf legt fest, was ein späteres Lernexperiment zusätzlich zeigen müsste. Ein neues Netz ist in Phase 5.5a nicht Teil des Versuchs.

## Lokale Begründung und feste Skalierung

Sei $r_i=L_i(y_i-\hat y_i)$ der mit der historischen A-Arbeitskovarianz aufgehellte Vektor für einen Flug. Das Gestaltungsziel ist die normierte Health-Abweichung in den beiden äußeren Trainings-SD. Dann bildet der Sensoroperator $K_y$ aus der Kalibrierherleitung die erste Ordnung der durch die Vorwärtsabweichung induzierten Health-Schätzung ab. Beide Fehlerblöcke werden auf denselben festen S4-/64-Punkten bewertet. Mit $m$ verfügbaren Beobachtungskomponenten und $d_\theta=2$ könnte der Lernverlust lauten

$$
\mathcal L_f=\frac{\|r_f\|_2^2}{m}+
 \lambda\frac{\|K_{y,f}^{\rm damp}r_f\|_2^2}{d_\theta}.
$$

Der erste Summand hält den gesamten Sensorraum sichtbar. Der zweite legt zusätzlich Gewicht auf Diagnosefehler. Für Kanalvergleiche ist $r$ dimensionslos und nutzt dieselbe physikalische Sensorreihenfolge und Skalierung wie die Referenz. In der Berichterstattung werden die beiden Zielgrößen getrennt in Modifikator-Prozentpunkten ausgewiesen. Eine vertretbare erste Vergleichsreihe wäre $\lambda=0$ als Kontrolllauf und ein einziger vorab gesetzter nichtnull Wert, etwa $\lambda=0{,}1$. Die Komponenten sollten auf den Trainingsflügen vorab auf Größenordnung und Gradienten geprüft werden. Der Wert ist eine Entwurfsentscheidung für den Folgeversuch.

## Bekannter, unsicherer und unbekannter Gain

Ein bekannter Gain hat keinen freien Störparameter, und eine exakte vorhergesagte Vorwärtsantwort kann auf das kalibrierte Signal bezogen werden. Bei unsicherem Gain ergänzt $\tau^{-1}$ die $\beta$-Spalte im augmentierten Design. Bei unbekanntem Gain entfällt diese Kalibrierzeile, und die gemeinsame Gain-Richtung wird vollständig herausprojiziert. Fehlt Nc, wird zuerst der Kanal aus den Eingaben und der Sensorkovarianz entfernt. Diese Situation ist vom freien Gain bei mehreren vorhandenen Nc-Werten zu unterscheiden.

Für simulierte Systemtests kann erweiternd $K_y r+k_\beta\xi$ mit unabhängig gezogener Kalibrierabweichung $\xi$ bewertet werden. Bei festem Operator, erwartungstreuem unabhängigem $\xi$ und quadratischem Verlust ist der zusätzliche Erwartungswert $\mathbb E\|k_\beta\xi\|^2$ bezüglich der Sensorprognose konstant. Eine systematische Kalibrierabweichung erzeugt einen Kreuzterm. Die Robustheit gegen Bias gehört in einen vorab festgelegten Test und erfordert bei Anwendung eine begründete Fehlerannahme. Die beobachtete Kalibrierung darf im Inferenzpfad nur als real verfügbare Zusatzmessung eingehen.

## Stabiler Operator und aktive Grenzen

Der Operator wird in jedem äußeren Fold aus den historischen Ridge-Modellen und inneren OOF-Kovarianzen bestimmt und **eingefroren**. Die Health-Skalierung und der Linearisierungspunkt stammen aus dem äußeren Training. Für Trainingsverluste werden die Operatoren für innere Validierungs-Engines mit Fits ohne deren Daten gebildet. Die äußeren Health-Istwerte dienen der Evaluation. Der Operator ist kein trainierbarer Gewichtungskopf. Würde er aus demselben gleichzeitig optimierten Modell gebildet, könnte das Netz die Loss-Geometrie über steilere Health-Gradienten oder über Rotationen der geschätzten schwachen Richtung beeinflussen.

Mit $P$ als Gain-Projektor im augmentierten gewichteten Raum liefert $P J_\theta=U\operatorname{diag}(s_i)V^T$ einen reproduzierbaren Dämpfungsansatz. Ersetzt man $1/s_i$ im Pseudoinversen durch $s_i/(s_i^2+s_0^2)$, sind die Gewichte durch $1/(2s_0)$ beschränkt. Ein vorab festgelegtes, ausschließlich aus inneren Trainingsflügen bestimmtes $s_0$ pro Budget und Kalibrierregime kann an niedrigen positiven Singularwerten ansetzen. Zusätzlich ist eine feste Kappung der Frobeniusnorm des Operators oder des einzelnen Verlustsummanden möglich. Eine reduzierte diagnostische Gewichtung bei numerisch schwach gestütztem Design begrenzt die Trainingsgradienten. Solche Gewichte verändern die Lernpriorität, während die vorhandene Sensorgeometrie gleich bleibt.

Bei einer aktiven Health-Grenze variiert die beschränkte Schätzung nur tangential zur aktuellen zulässigen Fläche. Die aktive Fläche kann sich ändern, und wenn der Istwert bereits außerhalb der Box liegt, ist die Mindestabweichung positiv. Der unbeschränkte Operator ist deshalb ein lokales Trainingssignal. Ein späterer End-to-End-Zielverlust könnte die tatsächliche, beschränkte Gain-/Health-Schätzung nach einer differenzierbaren Optimierung mit wahrem Health *im Training* vergleichen. Eine Ableitung über die KKT-Bedingungen ist bei eindeutigem regulärem aktivem Satz geeignet. Bei Wechseln der aktiven Menge muss die numerische Umsetzung separat geprüft werden. Ein solcher Zielverlust kann den linearen Term ergänzen oder ersetzen und benötigt eine unveränderte Inferenzregel sowie dieselben Kontrollen und Störziehungen.

## Prüfbarkeit

Die spätere Prüfung braucht mindestens den kalibrierten Random Forest, die kalibrierte klassische Inversion und einen sensorbasierten Lernlauf mit $\lambda=0$ auf demselben Datensplit. Die Modelle erhalten dieselbe unabhängige Zusatzinformation. Entscheidend sind Health-Fehler pro Engine, starke Flow-Fälle, schwierige Health-Kontraste und Kalibrierbias. Ein Vorteil unter ideal simulierter Kalibrierung würde eine kontrollierte Development-Hypothese stützen. Er würde eine Kalibrierspezifikation und unabhängige Validierung realer Messdaten offenlassen. [Entscheidung für Phase 5.5b](PHASE55B_DECISION.md)
