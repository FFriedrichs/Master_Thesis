# Vorgeschlagene Phase 5.3b · Bias-robuste DS05-Messpunktauswahl

## Hypothese

Bei acht Punkten pro Flug erhöht eine Auswahl, die einen gemeinsamen Nc-Gain **und** die Unsicherheit der empirischen Health-Antwort berücksichtigt, die Stabilität der schwächsten Health-Richtung. Der vorab prüfbare praktische Effekt ist ein kleinerer gepaarter Flow-MAE unter injiziertem persistentem Nc-Gain als bei der historischen S4-Auswahl, wenn beide dieselbe Inversion nutzen. Ein besserer theoretischer Informationswert ohne geringeren Schätzfehler zählt als negatives Ergebnis. Die in Phase 5.3a nachgewiesenen HBTF-Pfade motivieren das Bias- und Stabilitätsmodell. Die DS05-Sensitivitäten werden vollständig aus DS05-Trainingseingaben und -zielen geschätzt.

## Formale Messauswahl

Sei $S$ ein Teilset der 64 archivierten Kandidaten eines der 390 Development-Flüge und $|S|=8$. In äußerem Fold $e$ sei $k$ ein inneres Ridge-Vorwärtsmodell, trainiert nach Auslassung von $e$ und einer weiteren Engine. Es liefert die bedingte Zeilenantwort $J_{k,i}=\partial f_k(W_i,\theta)/\partial\theta$ in **DS05-Health-Skalen**. $\theta$ besteht aus den beiden HPC-Modifikatoren. Alle inneren Ableitungen werden mit derselben Health-SD des zugehörigen äußeren Trainingsfolds skaliert. Bei Auswahl wird stets am äußeren Trainingszentrum $\theta_0$ linearisiert. $\Sigma_e$ ist die aus inneren OOF-Fehlern gebildete Arbeitskovarianz mit 15 % Diagonalschrumpfung. Mit $D_e=\operatorname{diag}(\sigma_{\theta,e})$, $\mu_{k,c}$ als erwarteter absoluter Nc-Wert und $e_c$ als Nc-Kanal ergibt sich

$$
 A_k(S)=\operatorname{stack}_{i\in S}\!\left(\Sigma_e^{-1/2}J_{k,i}D_e\right),\qquad
 v_k(S)=\operatorname{stack}_{i\in S}\!\left(\Sigma_e^{-1/2}e_c\,\mu_{k,c}(W_i,\theta_0)\,10^{-3}\right).
$$

Für einen gemeinsamen unbekannten Nc-Gain gilt

$$
 F_{k,\mathrm{eff}}(S)=A_k(S)^\top
 \left[I-\frac{v_k(S)v_k(S)^\top}{v_k(S)^\top v_k(S)}\right]A_k(S).
$$

Wenn Nc fehlt, wird der Kanal vor Kovarianzbildung und Gewichtung entfernt. Mit $v=0$ ist die Projektion die Identität. Die Abweichung der $J$ über innere Engine-Populationen geht über das feste Kriterium $Q(S)=\min_k\lambda_{\min}(F_{k,\mathrm{eff}}(S))$ ein. Ein nomineller Selektor verwendet nur den äußeren Trainingsfit als Kontrolle. Bei fixem Nc-Gain ist ein separater Vergleich mit $F_k=A_k^\top A_k$ möglich. Das $\min$-Kriterium bevorzugt Sätze, deren schwache Richtung in allen inneren Modellen regulär bleibt.

Für vorhersagbare Vergleiche wird die Auswahl mit denselben Kandidatenzweierpaaren gestartet. Von allen Paaren wird jenes mit größtem $Q$ gewählt, dann fügt man iterativ den Punkt mit maximalem neuem $Q$ hinzu. Gleichstände werden nach HDF5-Zeilenindex aufgelöst. Die Auswahl benutzt nur Betriebsgrößen, ausschließlich auf Training fitbare Modelle und zulässige vorhersagbare Gesundreferenzen. Gemessene äußere Sensoren, wahre Health-Werte, virtuelle Sensoren und der injizierte Offset gehen nicht in die Auswahl ein. Das vermeidet einen Vorteil durch Kenntnis aktueller Nc-Störungen. Zusätzlich wird eine vorab trainierte KNN-Betriebspunktabdeckung ausgewiesen. Die Hauptanalyse behält sämtliche Flüge im Nenner.

## Protokoll und Entscheidung

1. **Feste Daten.** Sechs äußere LOEO-Folds, dieselben 390 DS05-Development-Flüge und 64 Zeilen wie in Phase 5.1. Die offiziellen Testtriebwerke bleiben reserviert. Referenzbasis aus den ersten zehn Zyklen mit KNN $k=15$. Trainingseigene Residuen sind engineübergreifend berechnet. Keine zusätzlichen Vorhersagefeatures oder neuen Modellarchitekturen.
2. **Gepaarte Kontrollen.** A historische S4, B deterministische W-Abdeckung ohne Health-Sensitivitäten (Farthest-first in foldlokal standardisiertem W, erster Punkt am Trainingszentrum), C nominelles bias-projiziertes Kriterium und D robustes Minimum über innere Engine-Modelle. R ohne Nc und alle 64 Punkte dienen als Referenzen bei passendem Budget bzw. als zusätzliche 64-Punkte-Orientierung. Für R ohne Nc wird auch auf jeder der vier achtpunktigen Auswahlen aggregiert. Der Hauptvergleich verwendet für A–D jeweils denselben J2-Vorwärtsfit und dieselbe exakte Inversion mit frei profiliertem Gain. Fest-Null-Offset-J2 und J2 ohne Nc bleiben Vergleichsfälle.
3. **Störung und Outcome.** Identische historisch injizierte flugpersistente Nc-Gains für 0, 0,05, 0,1, 0,25 und 0,5 % SD mit denselben sechs Ziehungen je Nichtnull-Stufe. Der geschätzte Gain steht als separates Outcome. Die Priors sind identisch oder entfallen. Die Gesundheitsbox verwendet in allen Varianten nur Trainingsgrenzen. Kein wahrer Gain steuert eine Entscheidung.
4. **Primäre Entscheidung.** Bei 0,5 % SD und acht Punkten muss D im Makro-Flow-MAE sowohl A mit derselben freien Inversion als auch den historischen Forest ohne Nc unterschreiten, gegenüber A in mindestens vier Engines gewinnen und den Efficiency-MAE bei sauberer Messung gegenüber A um höchstens 5 % erhöhen. Die gemeinschaftliche Anforderung vermeidet eine Freigabe auf Grund nur eines mittleren Geometriewerts. Die Auswertung weist alle sechs Engine-Differenzen aus. Sekundär werden RMSE, vorhergesagt minus tatsächlich (Bias), die zehn starken Flow-Fälle, Sättigung, 689 historische Flow-Paare und die 26 schwierigen Paare getrennt gezeigt.
5. **Negativkontrollen.** Kleine projizierte Eigenwerte, wenig Trainingssupport, unstabile Sensitivitäten und Unterschiede zwischen 8 und 64 Punkten werden separat berichtet. Die Analysen trennen die tatsächliche Modifikator-Schätzung und empirische Fehler von einer Verbesserung formal geschätzter Information. Eine Auswertung mit zeitlich korrelierten Blöcken oder erhöhtem Modellfehler ist eine dokumentierte Sensitivitätskontrolle. Parametervarianz oder gar Konfidenzintervalle für reale Flüge werden aus der Arbeitskovarianz allein nicht abgeleitet.
