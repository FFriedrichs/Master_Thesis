# Phase 5.5b · Kalibrierungsbewusster Diagnose-Loss

## Lokaler Fehleroperator

Das Vorwärtsmodell gibt bei festen Flugbedingungen $W$ für einen standardisierten HPC-Zustand $q$ sensorische Residuen relativ zur Healthy Reference aus. Der inverse Sensorfit verwendet absolutes $Nc_{\rm obs}=(1+b)Nc$ mit $\beta=b/10^{-3}$. Sei $r$ der aufgehellte Sensorfehler eines Flugs, $A=\partial_q m$ die aufgehellte Health-Antwort und $v=\partial_\beta m$ die aufgehellte Gain-Antwort am eingefrorenen Trainingsanker. Bei unabhängiger Kalibrier-SD $\sigma_{\rm cal}=0{,}01\,\%=10^{-4}$ beträgt $\tau=\sigma_{\rm cal}/10^{-3}=0{,}1$ und die Präzision in $\beta$-Koordinaten ist $p=\tau^{-2}=100$. Der Schur-Term für die Health-Information lautet

$$
F=A^TA-\frac{cc^T}{v^Tv+p},\qquad c=A^Tv.
$$

Mit $J=[A;0]$, $u=[v;\sqrt p]$, $P=I-uu^T/(u^Tu)$ und der Einbettung $E:r\mapsto[r;0]$ gilt $F=J^TPJ$. Ist der Gain frei, entfällt die Kalibrierzeile. Bei exakt bekanntem Gain ist das Sensordesign direkt $A$. Eine fehlerhafte Gain-Beobachtung trägt zur Schätzung separat bei. Phase 5.5a leitet hierfür $k_\beta=-F^{-1}cp/(v^Tv+p)$ her. Der Lernterm variiert ausschließlich den Sensorabschnitt $K_y r$. Die Inferenz verwendet weiterhin die reale Beobachtung des simulierten Kalibrierinstruments und den exakten Gain-Term in der beschränkten Inversion. [Phase 5.5a](../b2_calibration_aware_diagnosis/CALIBRATION_INFORMATION_FRAMEWORK.md)

Für die Singulärwertzerlegung $PJ=U\operatorname{diag}(s_i)V^T$ ist der gedämpfte Sensoroperator

$$
K=K_y^{\rm damp}=V\operatorname{diag}\left(\frac{s_i}{s_i^2+s_0^2}\right) U^TPE
 =(F+s_0^2I)^{-1}\left(A^T-\frac{cv^T}{v^Tv+p}\right).
$$

Die Dämpfung ist $s_0=\max(0{,}25,0{,}1s_{\max})$ pro Flug, Messbudget und festem Operator. Der Verstärkungsfaktor erreicht höchstens $1/(2s_0)$ und verschwindet im Grenzfall $s_i\to0$. Damit gilt $\lVert K\rVert_2\le2$. Der absolute Boden verhindert große Zusatzgewichte bei schwachen Richtungen. Der relative Boden beschränkt schwache Richtungen auch in Fällen mit einer dominanten starken Richtung. Beide Zahlen sind vor dem Lauf festgesetzte Modellierungsentscheidungen.

## Quadratische Form und Gradienten

Mit $m=14n_{\rm Messpunkte}$ und $r=L(\hat y-y)$ in aufgehellten, dimensionslosen Sensoreinheiten gilt

$$
\ell(r)=\frac{r^Tr}{m}+\frac{\lambda}{2}(Kr)^T(Kr)
       =r^T Q r,\qquad Q=\frac{I}{m}+\frac{\lambda}{2}K^TK.
$$

$Q$ ist für $\lambda\ge0$ symmetrisch positiv definit. Für einen beliebigen Vektor $a$ ist $a^TQa=\|a\|^2/m+\lambda\|Ka\|^2/2\ge\|a\|^2/m$. Der diagnostische Zusatz ist positiv semidefinit und hat Rang höchstens zwei. Die Eigenwerte von $Q$ liegen zwischen $1/m$ und $1/m+\lambda/(8s_0^2)$. Die Ableitungen im Residualraum sind

$$
\nabla_r\ell=2Qr=2r/m+\lambda K^TKr,\qquad
\nabla^2_r\ell=2Q.
$$

Das Netz sagt Residuen in StandardScaler-Einheiten voraus. Sei $D_s$ die Diagonalmatrix der Sensorskalen des äußeren Trainingsfolds, $W_s=I_n\otimes LD_s$ und $o$ die gestapelte standardisierte Netzausgabe. Dann ist $\nabla_o\ell=W_s^T(2Qr)$. Bei den Parametern $\phi$ des Netzes folgt $\nabla_\phi\ell=J_o(\phi)^T W_s^T(2Qr)$. Die gemeinsame $L_2$-Strafe kommt nur auf die Gewichtsmatrizen. Für die Kombination beider Messbudgets werden die Gradienten gleich gewichtet und im gemeinsamen 64-Zeilen-Array addiert. Die S4-Teilmenge trägt damit in beiden Budgets bei. Die positive Definitheit gilt für den Residualraum. Die Netzanpassung in $\phi$ bleibt nichtkonvex.

## Herkunft, Einheiten und Gültigkeitsbereich

- **Etablierte Mathematik.** Schur-Komplement, Projektion, SVD, Tikhonov-Dämpfung, quadratische Form und Kettenregel. Die kalibrierte Profilierung baut auf den vorherigen projektinternen Phasen auf. [Formelkatalog](../../MATHEMATICAL_FORMULA_CATALOG.md)
- **Modellwahl dieser Arbeit.** Ein aus Training abgeleiteter, dann eingefrorener Operator koppelt das Training des Vorwärtsnetzes an die lokale inverse Empfindlichkeit. Das Netz hat dieselben Eingaben wie in Phase 5.2. Die Gain-Gleichung bleibt außerhalb des Netzes. Die dimensionslosen Health-Koordinaten des Operators stammen je innerem Fold aus vier Trainingsengines. Die beiden Health-Fehler gehen mit gleichem Gewicht in die quadratische Norm ein.
- **Analytische Grenzen.** Der Operator bildet eine lokale Tangente am Trainingszentrum bei Null-Gain ab. Bei aktiven Health-Grenzen folgt die lokale Inversion nur den freien Koordinaten und kann an Flächenwechseln anders reagieren. Ein kleiner gewichteter Sensorfehler kann zudem mit einer ungeeigneten gelernten Health-Steigung einhergehen. Diagnostische Verluste lernen mit den vorhandenen Daten eine andere Fehlerpriorität. Die Messdaten, die verfügbare Gain-Beobachtung und die strukturelle Identifizierbarkeit des physikalischen Systems bleiben dieselben.
- **Empirischer Status.** Projektion und Modellentscheidung werden separat geprüft. Der Residualoperator ist in der numerischen Prüfung gegen eine unabhängige SVD auf dem augmentierten Design verifiziert. Die gerichteten Gradienten werden vor dem Trainieren für beide Losses über zentrale Differenzen geprüft. Die Health-Leistung folgt aus derselben nichtlinearen, beschränkten Inversion für beide Netze. [Numerischer Audit](results/verification.json)
