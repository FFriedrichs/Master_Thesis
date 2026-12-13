# Phase 5.5a · Unabhängige Nc-Kalibrierung und Health-Information

Die zusätzliche Beobachtung eines über den Flug konstanten relativen Nc-Gains liefert Information, die bei ausschließlicher Nutzung der Flugmessungen fehlt. Phase 5.5a misst getrennt, welchen Anteil der formalen Information die Kalibrierung zurückgewinnt und wie stark sie die tatsächlichen Health-Fehler verändert. Das übrige Vorwärtsmodell entspricht Phase 5.4a. [Fehlerprojektion aus Phase 5.4a](../b2_model_discrepancy/DIAGNOSTIC_ERROR_PROJECTION_REPORT.md)

## Kalibrierbeobachtung und inverse Schätzung

Der beobachtete absolute Nc-Kanal ist $Nc_{\rm obs}=(1+b)Nc$. Das unabhängige Instrument liefert pro Flug $b_{\rm cal}=b+\varepsilon_{\rm cal}$. Die nominelle Unsicherheit ist die Standardabweichung $\sigma_{\rm cal}$ des relativen Gain-Fehlers. Eine Prozentangabe von 0,05 % entspricht 0,0005 auf der relativen Skala. Der exakte gewichtet affine Health-Ansatz mit bilinearem Gain-Term lautet

$$
m(q,\beta)=A_0q+\beta(g+Dq),\qquad
q=D_\theta^{-1}(\theta-\bar\theta_{\rm train}),\quad
\beta=b/s_b,\quad s_b=0{,}001.
$$

$D_\theta$ enthält die beiden äußeren Trainings-SD. $A_0$ ist die mit der Arbeitskovarianz gewichtete Antwort auf $q$. $g$ hängt vom vorhergesagten absoluten Nc am Trainingszentrum ab, $D$ von dessen Health-Steigungen. Mit $\tau=\sigma_{\rm cal}/s_b$ und $\beta_{\rm cal}=b_{\rm cal}/s_b$ minimiert der kalibrierte Schätzer

$$
\|x-m(q,\beta)\|^2+\frac{(\beta-\beta_{\rm cal})^2}{\tau^2},
$$

unter der historischen Health-Box und $|b|\le0{,}05$. Im linearen lokalen Problem gilt $A=\partial_qm=A_0+\beta D$ und $v=\partial_\beta m=g+Dq$. Bleibt $\beta$ exakt bekannt, ist das Health-Problem affin. Die historische Null-Gain-Regularisierung hat einen festen Null-Mittelwert und liefert keine unabhängige Beobachtung. Die kalibrierte Forest-Kontrolle setzt den gemessenen absoluten Kanal durch Division durch $1+b_{\rm cal}$ zurück. Die historische Healthy Reference wird erst danach abgezogen.

## Effektive Information und Grenzfälle

Mit $H=A^TA$, $c=A^Tv$, $s=v^Tv$ und $p=\tau^{-2}$ ist die effektive Information

$$
F(p)=H-\frac{cc^T}{s+p}
    =F(0)+\underbrace{\frac{p}{s+p}}_{f_{\rm rec}}\frac{cc^T}{s}.
$$

In relativen Gain-Koordinaten lautet derselbe Ausdruck $I_{\theta\theta}-I_{\theta b}(I_{bb}+1/\sigma_{\rm cal}^2)^{-1}I_{b\theta}$. In der historischen $\beta$-Skala ist die korrekte Präzision $(s_b/\sigma_{\rm cal})^2$. Für $s>0$ ergibt $p=0$ die freie Gain-Projektion auf das Komplement von $v$. Für $p\to\infty$ ergibt sich $H$, die Information bei bekanntem Gain. Bei $v=0$ beeinflusst der Gain die Sensoren lokal nicht und die Health-Information ist $H$.

Die Ableitung $\partial F/\partial p=cc^T/(s+p)^2$ ist positiv semidefinit. Jeder feste Health-Richtungswert und jeder geordnete Eigenwert ist damit bei identischer lokaler Geometrie mit steigender Kalibrierpräzision monoton nichtfallend. Nur die durch den gemeinsamen Gain entfernte Rang-eins-Komponente wird direkt zurückgewonnen. Der kleinste Eigenvektor kann rotieren. Die Fraktion $f_{\rm rec}$ ist der zurückgewonnene Anteil der verlorenen Information **in jeder festen Richtung mit von null verschiedenem Gain-Verlust**. Das gilt auch für die schwache Richtung des freien Fits. Die Fraktion ist von der Rückgewinnung des gesamten kleinsten Eigenwerts zu unterscheiden.

Als vorab definierte theoretische Orientierungsgröße sollen mindestens 80 % des Verlustes bei mindestens 80 % der Flüge zurückgewonnen werden. In einem Flug ist für $f_{\rm rec}\ge0{,}8$ die Grenze $\sigma_{\rm cal}\le s_b\sqrt{0{,}2/(0{,}8s)}$. Die Kurven werden am Trainingszentrum bei Null-Gain berechnet. Mehr Messpunkte können die formale Health-SD reduzieren und zugleich die Kalibrierpräzision erhöhen, die für dieselbe *relative Rückgewinnungsfraktion* erforderlich ist, weil $s$ wächst. Die empirischen Kriterien verwenden tatsächliche Flugfehler und sind separat festgelegt. [Eingefrorenes Protokoll](protocol.json)

## Fortpflanzung von Sensor- und Kalibrierfehlern

Aus den gewichteten Normalgleichungen folgt bei vollem Health-Rang

$$
\Delta\hat q=K_y r + k_\beta\epsilon_\beta,\qquad
K_y=F^{-1}\left(A^T-\frac{cv^T}{s+p}\right),\quad
k_\beta=-F^{-1}c\frac{p}{s+p},\quad
\epsilon_\beta=\varepsilon_{\rm cal}/s_b .
$$

Die Kalibrierabweichung wirkt mit negativem Vorzeichen über die Health-Gain-Kopplung. Bei voneinander unabhängigen Fehlern ist die Varianz $K_y\Sigma_rK_y^T+k_\beta\sigma_\beta^2 k_\beta^T$. Mit $\Sigma_r=I$ und $\sigma_\beta^2=1/p$ folgt $F^{-1}$. Missspezifizierte Kovarianzen, zwischenflugliche Modellabweichungen, ein systematischer Kalibrierfehler, geänderte Tangenten sowie aktive Health- und Gain-Grenzen können den empirischen Fehler und Bias verändern. Der lokale Bias ist $K_y\mathbb E[r]+k_\beta\mathbb E[\epsilon_\beta]$. Ein systematischer Gain-Bias kann auch bei hoher angenommener Präzision bestehen bleiben. Historische OOF-Fehler liefern hier eine Arbeitskovarianz, und die simulierte unabhängige Kalibrierbeobachtung ist ein Versuchsszenario.

Der kleinste Singularwert des augmentierten, von der Gain-Richtung bereinigten Designs ist $\sqrt{\lambda_{\min}(F)}$. Seine inverse Größe ist die größte lokale Verstärkung einer Störung mit Einheitsnorm im gemeinsamen gewichteten Sensor-/Kalibrierraum. Die Kurven weisen zusätzlich die Norm des reinen Sensoroperators und den Effekt eines Kalibrierbias für Flow aus. Der Bias-Test setzt systematisch ±0,05 Gain-Prozentpunkte bei derselben Zufallsrealisierung zu. Die formale Information bei gleicher angenommener SD bleibt in diesem Test gleich. [LaTeX-Herleitung](CALIBRATION_DERIVATIONS.pdf)

## Versuchsgrenzen

Die Inversion, die Forest-Referenzen und die Messpunktauswahl folgen den historischen sechs Development-LOEO-Folds und 390 Flugzyklen mit acht S4- bzw. allen 64 Punkten. Die konstante Arbeitskovarianz A ist primär. Die ungruppierte betriebspunktabhängige Kovarianz B aus Phase 5.4a ist eine vorab definierte Sensitivitätsprüfung. Die Kalibrierbeobachtung ist pro Flug gemeinsam und der Zufallsfehler unabhängig von der historischen Gain-Ziehung erzeugt. Die DS05-Health-Modifikatoren behalten ihre Simulatorskala. Reale Kalibrierunsicherheiten, über Flüge gemeinsame systematische Fehler und eine unabhängige Triebwerkspopulation sind mit diesem Design nicht validiert.
