# Formelkatalog · Masterarbeit B2

Version 1.0 · 13. Dezember 2026. Dieser Katalog hält die im Projekt verwendeten Gleichungen, Voraussetzungen und ihre Herkunft fest. Die Nummern G, P und D sind projektinterne Referenzen. GTM-Nummern bezeichnen das Originalskript. DS05-Modifier und pyCycle-Kennfeldfaktoren verwenden getrennte Skalen.

## G · Thermodynamik und Kennfelder

| ID | Gleichung oder Beziehung | Herkunft und Voraussetzungen |
| --- | --- | --- |
| G01 | $a+q_h=\Delta(h+c^2/2+gz)$ | Erster Hauptsatz, stationärer Einzelstrom. RWTH GTM WS 2024/25, Gl. (5.34), PDF-S. 81. Wärme $q_h$ und spezifische Arbeit $a$ positiv in das Fluid. |
| G02 | $P_C/\dot m=h_{t,\rm out}-h_{t,\rm in}$ | Verdichterarbeit, RWTH GTM Gl. (4.1), PDF-S. 62. Stationär, adiabatisch, ohne relevante Höhenänderung, ein Strom. Bei Zapfluft sind die einzelnen Enthalpieströme zu bilanzieren. |
| G03 | $a=u_2 c_{u2}-u_1 c_{u1}=h_{t,2}-h_{t,1}$ | Euler-Rotorarbeit, RWTH GTM Gl. (5.133)–(5.134), PDF-S. 101. Die vereinfachte Form setzt vernachlässigbare Reibarbeit am Gehäuse voraus. Totalenthalpiegleichheit unter den Energieannahmen des Skripts. |
| G04 | $\eta_{is,tt}=a_s/a$ und $\eta_{is,ss}=(h_{a,s}-h_e)/(h_a-h_e)$ | RWTH GTM Gl. (7.20), (7.26), PDF-S. 128–129. Statische und totale Definitionsgrößen separat führen. Die GTM-Fassung für polytrope statisch-zu-statische Effizienz steht in Gl. (7.17), PDF-S. 127. |
| G05 | $P_C=\dot m c_p T_{t,in}(\pi^{(\gamma-1)/\gamma}-1)/\eta_{is,tt}$ | Projektableitung aus G01–G04 unter idealer Kalorik mit konstantem $c_p,\gamma$ und einem adiabatischen Einzelstrom. $\pi=p_{t,out}/p_{t,in}$. RWTH GTM verwendet $\kappa$ für $c_p/c_v$. |
| G06 | $N_{\rm corr}=N/\sqrt{T_{t,in}/T_*}$ und $\dot m_{\rm corr}=\dot m\sqrt{T_{t,in}/T_*}/(p_{t,in}/p_*)$ | Korrigierte Größen, RWTH GTM Gl. (10.38), (10.43), PDF-S. 204–205. GTM-Referenzen 288 K und 1,01325 bar. Abb. 10.11 zeigt das Kennfeld. |

Die Fundstellen wurden mit dem hochgeladenen GTM-Original abgeglichen. In DS05 liegt T24 am LPC-Austritt und dient als Näherung für den HPC-Eintritt. Ps30 ist ein statischer Druck. P30 und der HPC-Eintrittsmassenstrom W25 stehen als virtuelle Größen im Datensatz. [Quellenabgleich im Projektkontext](PROJECT_CONTEXT.md#4-physikalischer-bezug-aus-grundlagen-der-turbomaschinen) · [Arias Chao et al., 2021, Tabellen 4–8](https://doi.org/10.3390/data6010005)

## P · Gleichgewicht und kalibrierte Inversion

**P01 · Totale Health-Antwort.** Aus $R(z,\theta,W)=0$ und $y=h(z,\theta,W)$ folgt bei festem $W$ und regulärem $R_z$ unter den Voraussetzungen des impliziten Funktionensatzes

$$
\frac{dy}{d\theta}=h_\theta-h_zR_z^{-1}R_\theta .
$$

Die Anwendung auf die gekoppelten Wellen- und Komponentenbilanzen stammt aus Phase 5.3a. Die Zerlegung in direkte und vermittelte Terme hängt von den festgehaltenen Koordinaten ab. [Phase 5.3a, Abschnitt 3](work/b2_physical_sensitivity_model/PHYSICAL_MODEL_DERIVATION.pdf)

**P02 · Vorwärtsabweichung.** Eine additive Gleichgewichtsstörung $d_R$ und direkte Messabweichung $d_h$ ergeben in erster Ordnung $\Delta z=-R_z^{-1}d_R$ und $\Delta y=-h_zR_z^{-1}d_R+d_h$. Dies ist eine Projektanwendung der linearen Störungsfortpflanzung. Die einzelnen Ursachen sind aus der beobachteten Sensor-Kovarianz im Allgemeinen unterbestimmt. [Phase 5.4a](work/b2_model_discrepancy/MODEL_ERROR_DERIVATIONS.pdf)

**P03 · Multiplikativer Gain und unabhängige Kalibrierung.** $Nc_{\rm obs}=(1+b)Nc$, $\beta=b/10^{-3}$. Das Projektmodell verwendet $m(q,\beta)=A_0q+\beta(g+Dq)$ in aufgehellten Einheiten. Die Zusatzbeobachtung $b_{\rm cal}=b+\varepsilon_{\rm cal}$ ergänzt die Fehlerzielfunktion durch $(b-b_{\rm cal})^2/\sigma_{\rm cal}^2$. Der Gain bezieht sich auf den absoluten Nc-Wert. Die Genauigkeit des Zusatzsignals in den Pilotphasen ist simuliert. [Phasen 5.1 und 5.5a](work/b2_calibration_aware_diagnosis/CALIBRATION_DERIVATIONS.pdf)

**P04 · Schur-Information und Fehlerübertragung.** Setze $A=\partial_qm$, $v=\partial_\beta m$, $s=v^Tv$, $c=A^Tv$, $p=(10^{-3}/\sigma_{\rm cal})^2$. Dann

$$
F=A^TA-cc^T/(s+p),\qquad
K_y=F^{-1}(A^T-cv^T/(s+p)),\qquad
k_\beta=-F^{-1}cp/(s+p).
$$

$\delta q=K_y r+k_\beta\varepsilon_{\rm cal}/10^{-3}$ gilt lokal bei voller Health-Information und inaktiven Bounds. Freier Gain entspricht $p=0$, exakt bekannter Gain $p\to\infty$. Die Monotonie von $F$ in $p$ folgt aus einer positiven semidefiniten Rang-eins-Ergänzung. Die Algebra des Schur-Komplements ist etabliert. Phase 5.5a prüft die Kalibrier- und Sensoranwendung in simulierten DS05-Development-Szenarien. [Phase 5.5a](work/b2_calibration_aware_diagnosis/CALIBRATION_INFORMATION_FRAMEWORK.md)

## D · Diagnose-Loss

**D01 · Gedämpfter Operator.** Mit $J=[A;0]$, $u=[v;\sqrt p]$, $P=I-uu^T/(u^Tu)$ und $E:r\mapsto[r;0]$ gilt

$$
K=(F+s_0^2 I)^{-1}J^TPE,\qquad
\frac{1}{s_i}\longmapsto\frac{s_i}{s_i^2+s_0^2},\qquad
\|K\|_2\le\frac{1}{2s_0}.
$$

Die SVD und der Filter sind etablierte lineare Tikhonov-Regularisierung. Der Pilot setzt $s_0=\max(0{,}25,0{,}1s_{\max})$ und friert den crossgefitteten Operator ein. Das sind projektspezifische Modellwahlen. [Hansen, *Discrete Inverse Problems*, 2010](https://doi.org/10.1137/1.9780898718836) · [Phase 5.5b, Herleitung](work/b2_diagnostic_weighted_learning/DIAGNOSTIC_LOSS_DERIVATION.md)

**D02 · Lernpriorität und Gradient.** Für $m$ aufgehellte Sensorbeobachtungen im Flug:

$$
\ell(r)=r^TQr,\qquad Q=I/m+(\lambda/2)K^TK,\qquad
\nabla_r\ell=2Qr,\qquad \nabla_r^2\ell=2Q .
$$

Die Positivität folgt aus $x^TK^TKx=\|Kx\|^2$. Die Kettenregel über die Sensorskalierung und das Vorwärtsnetz steht in der Phasenherleitung. Die projektspezifische Frage ist die Health-Wirkung einer solchen Gewichtung, hier für $\lambda=0$ und $0{,}1$ mit sonst identischem Training. Der gewichtete Loss erhöht in diesem DS05-Pilot den Flow-MAE bei beiden Punktbudgets. Die physikalische Beobachtungsgleichung und ihre strukturelle Identifizierbarkeit bleiben dieselben. [Ergebnis und Entscheidung](work/b2_diagnostic_weighted_learning/PHASE55B_REPORT.md)
