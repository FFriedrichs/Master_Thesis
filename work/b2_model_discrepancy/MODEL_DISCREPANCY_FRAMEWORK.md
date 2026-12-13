# Phase 5.4a · Modellabweichung und diagnostische Unsicherheit

Die inverse HPC-Schätzung hängt davon ab, wie der Vorwärtsfehler relativ zu den Health- und Gain-Richtungen liegt. Eine Verbesserung des mittleren Sensorfits oder des kleinsten Informations-Eigenwerts beantwortet die Frage nach dem Health-Fehler nur zusammen mit einer Beschreibung dieses Fehlers. Phase 5.4a verwendet feste Messpunkte und verändert gezielt die statistische Beschreibung der Fehler. Die Schätzung bleibt auf DS05-Development beschränkt. [Phase 5.3b](../b2_bias_robust_selection/PHASE53B_REPORT.md)

## Physikalisches Gleichgewicht

Für festen Betriebspunkt $W$ und festes Health-Paar $\theta$ lösen wir lokal $R(z,\theta,W)=0$. Eine kleine Störung $d_R$ in den Gleichungen und eine direkte Abweichung $d_h$ im Abbildungsmodell führen bei regulärem $R_z$ zu

$$
\Delta z=-R_z^{-1}d_R+o(\|d_R\|),\qquad
\Delta y=-h_zR_z^{-1}d_R+d_h+o(\|d_R\|).
$$

Die Vorzeichen folgen aus $R(z+\Delta z)+d_R=0$. Der direkte Term kann etwa eine Abweichung der Zuordnung zwischen Strömungszustand und Messstation beschreiben. Die statische HP-Wellenbilanz gehört zu $R$. Änderungen des Verdichterarbeitsumsatzes beeinflussen sowohl Temperatur und Druck als auch den angepassten Betriebspunkt. Im GTM-Skript sind Gl. (4.1) und (5.34) für Arbeit und Energie, Gl. (5.133)–(5.134) für die Euler-Rotorarbeit, Gl. (7.20) für den isentropen Total-zu-Total-Wirkungsgrad und Gl. (10.38), (10.43) für die korrigierten Kennfeldgrößen relevant. Die Kurven und Ableitungen aus pyCycle werden hier nicht auf DS05 übertragen. [Verifizierte GTM-Fundstellen](../../PROJECT_CONTEXT.md#4-physikalischer-bezug-aus-grundlagen-der-turbomaschinen) · [Gekoppelte Herleitung in Phase 5.3a](../b2_physical_sensitivity_model/PHYSICAL_MODEL_DERIVATION.pdf)

Eine mögliche formale Kovarianz wäre $B_R\Sigma_R B_R^T+\Sigma_h+B_R\operatorname{Cov}(d_R,d_h)+\operatorname{Cov}(d_h,d_R)B_R^T$ mit $B_R=-h_zR_z^{-1}$. Die DS05-Sensoren bestimmen weder $d_R$ noch diese vier Terme einzeln. Eine Kovarianz in Sensorraum kann deshalb mit mehreren physikalischen und statistischen Erklärungen vereinbar sein.

## Beobachtungsmodell und trennbare Kontrollen

Mit der Healthy Reference $s_{\mathrm{ref}}(W)$, der bedingten Ridge-Antwort $f(W,\theta)=a(W)+H(W)(\theta-\theta_0)$ und dem Selektor $E_c=e_ce_c^T$ für Nc lautet die Rohmessgleichung

$$
y^{\rm obs}_{fi}=(I+b_fE_c)\{s_{\rm ref}(W_{fi})+f(W_{fi},\theta_f)+\delta(W_{fi})+u_{fi}\}+\epsilon_{fi}.
$$

$b_f$ ist pro Flug gemeinsam. $\delta(W)$ ist eine feste, trainingsbasierte mittlere Modellabweichung. $u_{fi}$ steht für verbleibende Vorwärtsabweichungen, inklusive gemeinsamer Fluganteile. $\epsilon_{fi}$ erfasst nachgelagerte Messfehler. In den DS05-OOF-Daten ist nur die Summe relativ zum jeweiligen Healthy- und Vorwärtsfit verfügbar. Die Aufteilung von $u$ und $\epsilon$ ist eine Modellvorstellung. Die bekannte Gain-Injektion ist eine kontrollierte Messänderung. Sie multipliziert den absoluten Nc-Wert. Die Inversion enthält den bilinearen Gain×Health-Anteil und verwendet dieselben Health- und Gain-Grenzen wie Phase 5.1. Die Grenze für den Gain beträgt ±5 %.

Frühe Messungen mit Zyklen 1–10 prüfen die Übertragbarkeit der Healthy Reference. Verbleibende kleine Degradation, Abdeckungsunterschiede, Simulatorfehler und individuelle Engine-Niveaus können sich in diesem Fehler überlagern. Am tatsächlichen Health-Wert ausgewertete Vorwärtsfehler prüfen die kombinierte Referenz und Ridge-Antwort. Die erneute Berechnung von $H$ nach Auslassung jeweils einer Trainings-Engine isoliert den Effekt der Trainingspopulation auf die geschätzte Steigung. Sie identifiziert keine separat wahre DS05-Sensitivität. Die Varianz zwischen Beobachtungen eines Flugs enthält Betriebspunkt-, Modell- und gegebenenfalls Messanteile. Die gemessene Korrelation darf daher nicht als Sensorauschen interpretiert werden.

## Vorab festgelegte Schätzer

| Modell | Arbeitskovarianz und Mittelwert |
| --- | --- |
| A | Historische gepoolte Sensorkovarianz aus inneren OOF-Fehlern mit 15 % Schrumpfung in Richtung Diagonale. Fehler verschiedener Punkte werden als unabhängig gewichtet. |
| B | Für drei durch Trainings-TRA-Tertile definierte Regime werden 40 % lokale geschrumpfte Vollkovarianz und 60 % A gewichtet. |
| C | Gleiche Regime und Mischgewichte. Die lokale Kovarianz wird zwischen den physikalisch motivierten Sensorgruppen auf null gesetzt. Die globale Komponente bewahrt zwischen Gruppen gemeinsame Fehler. |
| D | C plus ein stark regularisierter W-linearer Mittelwert. Das innere Gate entscheidet vor der Außeninferenz je Fold über dessen Einsatz. |
| A und C mit Flugkorrelation | Ein aus den Trainings-OOF-Fehlern geschätztes austauschbares Korrelationsmodell ergänzt die jeweilige Sensorgewichtung. Die Hauptanalyse verwendet das ursprüngliche unabhängige Punktmodell. |

Für C motiviert die Verdichtung die Gruppe T24, T30, P24, Ps30 und P40. P40 ist der gemessene Gesamtdruck am Brennkammeraustritt. Er bildet einen downstream gekoppelten Druckkanal. P2, P15, P21 und Nf stehen für Eintritt, LP-System und Betriebszustand. Die dritte Gruppe enthält Nc, Wf, T48, T50 und P50 als gemessene Antwort der Wellen-/Verbrennungs-/Turbinenkopplung. Dieses Blockmuster ist eine überprüfbare Annahme. Der wahre HPC-Luftmassenstrom an Station 25 ist virtuell. Wf ist Brennstoffmassenstrom, Ps30 statischer Druck. T24 und P24 liegen am LPC-Austritt. Korrigierter Durchsatz ist hier eine physikalische Erklärung möglicher gemeinsamer Fehler und kein rekonstruiertes Eingabefeature. [DS05-Sensorstationen](../b2_thermodynamic_framework/SENSOR_STATE_MAPPING.csv)

Der Eigenwertboden für B/C liegt bei 0,05 in den historischen marginalen Fehler-SD-Koordinaten. Ein Regime benötigt mindestens 256 Zeilen aus mindestens drei Engines. Außerhalb des marginalen Trainingsbereichs oder oberhalb einer gruppiert kalibrierten 32-Nachbar-Distanz gilt A und die lokale Mittelwertkorrektur ist null. Der Distanzschwellwert ist das 95. Perzentil der Leave-One-Engine-Out-Distanzen im Kalibrierungspool. Dies ist eine Prüfung anhand von W. Ein separater Kennwert beschreibt die Abdeckung der frühen Healthy Reference.

Bei D wird die in der historischen Punktwolke feste Korrektur im gewählten C-Metrikraum auf die Flugrichtungen von Health und Gain projiziert. Die Projektion bleibt auf abgedeckte Punkte beschränkt. Es bleiben höchstens 15 % dieser Projektionskomponente erhalten. Der Rest des Mittelwerts ist orthogonal zu den neutralen Richtungen. Der Mittelwert ist bereits um 75 % geschrumpft. Korrekturwerte werden aus W berechnet und sind bei der Inversion fest. Es gibt keine zusätzlichen freien Health-ähnlichen Koeffizienten pro Flug. Für die kalibrierte Version werden alle fünf inneren Validierungs-Engines nacheinander auch aus den OOF-Fits für die Korrektur ausgeschlossen. Bewertet werden die diagnostische Flow-/Efficiency-Fehlerapproximation und das gewichtete Sensor-MSE auf acht Punkten. Die zulässigen Grenzwerte stehen in der eingefrorenen Konfiguration. [Protokoll](protocol.json)

## Diagnostische Projektionen

Im aufgehellten Raum $L=\Sigma_{\rm work}^{-1/2}$ entsteht aus der Ableitung nach den zwei standardisierten Health-Parametern das Design $A=LH$, aus der Ableitung nach $b$ der Gain-Vektor $v=Lg$. Die tatsächliche Implementierung verwendet bei $b$ eine dimensionslose Skalierung auf 0,1 %. Bei unbekanntem Gain projizieren wir mit $P_v=I-v(v^Tv)^{-1}v^T$. Bei festem Gain oder fehlendem Nc gilt die Identität auf den jeweils verfügbaren Kanälen. Mit $\tilde A=P_vA=U\operatorname{diag}(s_1,s_2)V^T$ und $r=L(y^{\rm obs}-\hat y)$ ergibt sich

$$
\widehat{\Delta\theta}_{\rm lin}=V\operatorname{diag}(1/s_1,1/s_2)U^TP_vr=Kr.
$$

Die Projektionen auf die normierten Effizienz- und Flow-Spalten sind deskriptiv und können überlappen. Gain, starke und schwache Health-Richtung nach Gain-Eliminierung sowie das orthogonale Komplement bilden dagegen eine Energiezerlegung. Für die schwache Richtung beträgt die Verstärkung $1/s_2$. Die modellbasierte Bias- und Varianzfortpflanzung ist $K\mu_r$ bzw. $K\operatorname{Cov}(r)K^T$. Nur unter der verwendeten Arbeitskovarianz ist $\operatorname{Cov}(r)=I$. Der wahre Fehler kann einen anderen Bias, andere Abhängigkeiten und unterschiedliche Populationsstruktur aufweisen.

Der empirische Abgleich linearisiert nach der Vorhersage an den wahren Health- und Gain-Werten. Bei festem Null-Gain bleibt ein injizierter Gain Bestandteil des Beobachtungsfehlers. Ein zweiter Vergleich löst die linearisierte Box exakt über alle aktiven Flächen. Ohne freies Nc ist das Basismodell affin. Deshalb stimmt der beschränkte Tangentenfit hier algebraisch bis auf Rundung mit der ursprünglichen Inversion überein. Im freien Fall können die Gain×Health-Terme, entfernte Grenzen und Änderungen aktiver Flächen zu Abweichungen führen. Inferenz und Freigabe hängen nicht von solchen wahren Werten ab. [LaTeX-Herleitung](MODEL_ERROR_DERIVATIONS.pdf)

## Reichweite und möglicher Beitrag

Ein frei geschätzter zusätzlicher Abweichungsraum $U_d$ würde die Health-Information weiter auf $A^T P_{[v,U_d]}A$ reduzieren. Überschneidet sich sein Raum mit beiden Health-Antworten stark, kann Rang verloren gehen. Die untersuchten Kovarianz- und Mittelwertmodelle ändern Arbeitsmetriken oder verschieben einen festen Mittelwert. Sie ergänzen keine freien Flugparameter. Ein kleineres $\lambda_{\min}$ gegenüber A wird als Verlust formaler Information in der jeweiligen Arbeitsmetrik berichtet.

Gleichgewichtslinearisierung, Schur-Komplement, Singulärwertdiagnostik, GLS und Schrumpfkovarianzen sind etablierte Methoden. Der prüfbare Beitrag dieses Piloten ist die kontrollierte Untersuchung, wo diese Größen im DS05-Transfer mit tatsächlichen Diagnosefehlern zusammenfallen und ob die physikalische Gruppierung eine zusätzliche Verbesserung liefert. Strukturelle Identifizierbarkeit und Übertragbarkeit auf reale Flüge bleiben eigenständige Fragen. [N-CMAPSS](https://doi.org/10.3390/data6010005) · [Gas-Path-Diagnostics-Überblick](https://doi.org/10.3390/aerospace6070083)
