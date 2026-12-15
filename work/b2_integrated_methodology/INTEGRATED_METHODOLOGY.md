# Zwei HPC-Faktoren aus Messungen schätzen und Folgen getrennt prüfen

Das Ziel ist die getrennte Schätzung von Effizienz und Durchsatz. Die Kette verläuft von Messungen und externer Kalibrierung zur Diagnose und anschließend zum physikalischen Vergleich. Ein aus der Diagnose berechneter Betriebsrand liefert keine weitere unabhängige Beobachtung. [Prüfplan](PHASE63A_PROTOCOL.md) · [Herleitung](INTEGRATED_DERIVATIONS.tex)

## 1 · Parameter und Messmodell

**Projektwahl.** In jedem Simulator setzen wir $\varphi=S_\theta^{-1}(\theta-\theta_0)$. Für pyCycle sind die beiden Einträge HPC-Kartenmultiplikatoren, $\theta_0=(0.99,0.99)^T$ und $S_\theta=0.01I$. Für DS05 sind es HPC_eff_mod und HPC_flow_mod mit Zentrum und diagonalen Standardabweichungen des jeweiligen äußeren Trainingsfolds, im inneren Fit ausschließlich des inneren Trainingssets. Alle Skalen sind positiv und vor der Auswertung fixiert. Der Abstand im Faktorraum ist $\|S_\theta^{-1}\Delta\theta\|_2$. Richtungen gelten nur innerhalb desselben Bezugssystems.

**Vorarbeit P01–P03.** Für $R(z,\theta)=0$ ist die totale Antwort $H=h_\theta-h_zR_z^{-1}R_\theta$ am regulären Gleichgewicht. Im HBTF enthält R den festen Schub. DS05 nutzt stattdessen die empirische W-abhängige affine Ridge-Antwort. Für Arbeitsskalierung $L L^T=\Sigma_y$, absoluten Bezugsvektor $y_0$, Auswahlmatrix E des Nc-Kanals und $s_b=10^{-3}$ lauten die aufgehellten Größen

$$
x=L^{-1}(y_{obs}-y_0),\quad A_0=L^{-1}HS_\theta,\quad
a=s_b L^{-1}E y_0,\quad D=s_b L^{-1}E H S_\theta.
$$

Mit $\beta=b/s_b$ liefert die Multiplikation der absoluten Drehzahl das bilineare Modell $m=A_0\varphi+\beta(a+D\varphi)$. J2 minimiert bei festen Grenzen $\|x-m\|^2+p(\beta-\beta_{cal})^2$, frei mit $p=0$, unabhängig kalibriert mit $p=(s_b/\sigma_{cal})^2$. Eine Strafe um null wäre eine andere Annahme.

## 2 · Störparameter, Bias und Unsicherheit

**Standardtheorie und P04.** Für das augmentierte Design mit Health-Spalten A und Störspalten V, Gewicht W und unabhängiger Präzision P der Störung ist die effektive Information

$$
F=A^TWA-A^TWV(V^TWV+P)^{-1}V^TWA.
$$

Sie folgt durch Auflösen der zweiten Blockzeile der Normalgleichungen und Einsetzen in die erste. Im aufgehellten skalaren Fall sind $A=A_0+\beta D$, $v=a+D\varphi$, $s=v^Tv$, $c=A^Tv$. Dann gilt

$$
F=A^TA-cc^T/(s+p),\quad K_y=F^{-1}(A^T-cv^T/(s+p)),\quad k=-F^{-1}cp/(s+p).
$$

Dies ist exakt die Struktur von Phase 5.5a. Für $s=0$ entfällt der störungsfreie Kanalbeitrag des Gains, für $p\to\infty$ ist der Gain vorgegeben. Bei $s>0$ gibt die Kalibrierung den Anteil $p/(s+p)$ der entfernten Rang-eins-Information zurück. Die Ableitung nach p ist positiv semidefinit. Eigenrichtungen dürfen sich drehen.

Für einen kleinen aufgehellten Sensorfehler r einschließlich Bias, Modellabweichung und Messrauschen sowie den skalierten Kalibrierfehler e gilt lokal $\delta\varphi=K_y r+k e$. Eine Störung der Gleichungen trägt über $L^{-1}(d_h-h_zR_z^{-1}d_R)$ bei. Das Mittel ist $K_y E[r]+kE[e]$. Mit $K=[K_y,k]$ ergibt sich $K\Sigma_{r,e}K^T$ einschließlich möglicher Kreuzterme. Nur bei passender Aufhellung, unabhängiger Kalibrierung mit Varianz $1/p$, lokaler Linearität und innerer Lösung reduziert sich dies auf $F^{-1}$, frei entsprechend ohne Kalibrierterm. Ein Modellbias kann auch bei korrekter Varianz bleiben. Keine empirische Intervallgarantie.

Die Störblockelimination setzt Invertierbarkeit auf den wirksamen Störkoordinaten voraus. Die augmentierten Health-Spalten müssen nach Projektion vollen Rang zwei besitzen. Bei Singularität ist mindestens eine Kombination lokal nicht identifizierbar. Keine Pseudoinverse als endliche Präzisionsaussage. Bei festen aktiven Flächen gilt höchstens die reduzierte Ableitung auf freien Koordinaten, beim Wechsel eine Richtungsableitung auf dem zulässigen Kegel. Die Box fügt keine Messinformation hinzu.

## 3 · Physikalische Anwendung

**Vorarbeiten E61, E01–E07 und U01–U06.** Bei fester Geometrie und Flugbedingung sei F hier der nach innerem Matching verbleibende Schub als Funktion der Faktoren und der Brennkammeraustrittstemperatur u in K. Der Sollschub definiert $u_r$, das Szenario die Grenze $u_l$. Für $q=\dot m_f$, $M_T=u_l-u_r$, $M_F=F(\theta,u_l)-F_{req}$ gilt mit totalen inneren Ableitungen

$$
J_T=(F_\theta/F_u)_r,\quad J_F=(F_\theta)_l,\quad
J_q=(q_\theta)_r-(q_u)_r J_T,\qquad J_g=[J_q;J_T;J_F].
$$

Verbrauch nur bei erreichbarem Sollschub. Bei glattem aktivem Limit ist $J_F=F_uJ_T$. Die Zeilen haben dann gemeinsam Rang eins bei nicht verschwindendem Gradienten. Bei konstantem Schub ist auch für jeden Sensor die Lastkorrektur $H=(h_\theta)_r-(h_u)_r J_T$ nötig.

**Integrierter Vorschlag.** Mit $B=J_g S_\theta$ ist der lokale Folgenoperator $BK$. In der Faktorwelt gilt $\Delta g\approx J_g\Delta\theta$ und bei begründeter Kovarianz $\Sigma_g\approx J_g\Sigma_\theta J_g^T$. Die nichtlineare Differenz $g(\hat\theta)-g(\theta_*)$, der Faktorfehler $\hat\theta-\theta_*$ und der Rest nach Abzug von $J_g(\theta_0)(\hat\theta-\theta_*)$ sind getrennte Größen. Bei versetzter Wahrheit ist dieser Rest eine Differenz zweier Taylorreste. Für Entscheidungen wird ausschließlich $g_0+B\hat\varphi$ prognostiziert.

## 4 · Diagnosegeometrie und prüfbare Frage

**Vorschlag für diese Arbeit auf Basis der Spektralzerlegung.** Für orthonormale Eigenvektoren $v_w,v_s$ von F mit aufsteigenden Eigenwerten und eine Zeile $b_g$ von B definieren wir bei positiver Norm $n_g=b_g^T/\|b_g\|$. Die Ausrichtung $\alpha_g=|n_g^Tv_w|$ ist vorzeicheninvariant. Ergänzend berichten wir $|b_gv_i|$ und $R_{g,i}=|b_gv_i|/\sqrt{\lambda_i}$ für positive Eigenwerte. Bei normierter Zeile entfällt der Nenner der Ausrichtung. Für R verwenden wir die physikalische Zeile, damit die Einheit erhalten bleibt. Das Quadrat der lokalen formalen Streuung ist unter den obigen Annahmen die Summe der beiden quadrierten R-Terme. Bei verschwindender Zeile oder Eigenwertgleichheit ist die entsprechende Ausrichtung undefiniert.

Eine fast tangentiale schwache Richtung kann trotz kleiner Projektion durch geringe Information erheblich beitragen. Umgekehrt lässt eine Störung entlang der gemeinsamen Tangente beide Margen in erster Ordnung unverändert. Wir prüfen deshalb die beiden Faktoren und die Folgen direkt am gleichen Fall. Es gibt keinen Rückkanal von den abgeleiteten Margen zur Inversion und keine Interpretation als Ausfallwahrscheinlichkeit.
