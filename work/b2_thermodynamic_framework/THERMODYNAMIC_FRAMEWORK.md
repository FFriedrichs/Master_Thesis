# Phase 5.2a · Thermodynamischer Rahmen für die HPC-Diagnose

Die Diagnose schätzt die beiden dimensionslosen DS05-Simulatormodifikatoren `HPC_eff_mod` und `HPC_flow_mod`. Absolute Wirkungsgrade, Gasströme und Wellenleistungen sind physikalische Zwischenzustände. §2.1 der Datensatzpublikation beschreibt die Health-Parameter als nicht beobachtbare Modellparameter, §3.1 als Anpassungen an Effizienz und Durchflusskapazität. Die Publikation legt in diesen Abschnitten keine allgemeine, betriebspunktunabhängige Umrechnungsfunktion vom Label in den tatsächlichen Wirkungsgrad oder Massenstrom fest. [Arias Chao et al. 2021](https://doi.org/10.3390/data6010005)

## Daten, Stationen und Einheiten

Die fünf `*_var`-Arrays enthalten die Variablennamen und ihre tatsächliche Reihenfolge. Die 24.960 historischen Zeilen wurden mit `W_dev`, `X_s_dev`, `T_dev[:,4:6]` und den Engine-/Zyklus-IDs aus `A_dev` abgeglichen. In den geprüften HDF5-Attributen steht keine Einheit. Einheiten und Stationstexte stammen aus Tabellen 4–8. Tabelle 7 bezeichnet in der letzten Beschreibung den Durchfluss als HPT, während das Symbol und die HDF5-Spalte beide `LPT_flow_mod` lauten. Die Zuordnung folgt dem Symbol. [Vollständige Spaltenkarte](SENSOR_STATE_MAPPING.csv) · [Datensatzpublikation](https://doi.org/10.3390/data6010005)

| Gruppe | Verfügbarkeit und Bedeutung |
| --- | --- |
| `W` | `alt` [ft], `Mach` [1], `TRA` [%], `T2` [°R, Gesamttemperatur am Fan-Eintritt]. |
| `X_s` | 14 gemessene Kanäle im DS05-Messschema. `T24/P24` am LPC-Austritt (24). `T30` ist die Gesamttemperatur am HPC-Austritt (30), `Ps30` der statische Druck an 30. `Nc` ist die physische Kerndrehzahl. |
| `X_v` | `P30` ist der Gesamtdruck an 30, `W25` der Einlassmassenstrom des HPC. `W22` verlässt den LPC, `W31/W32` sind HPT-Kühlluftströme, `W48` verlässt die HPT. `T40` ist die Gesamttemperatur am Brennkammeraustritt, `P45` der Gesamtdruck am in der Publikation so benannten HPT-Austritt. Alle acht sind in DS05 vorhanden und nur für Oracle-Analysen oder Trainingsaufsicht verfügbar. |
| `T`, `A` | Nur die zwei HPC-Spalten von `T_dev` sind Schätzlabels. `unit` und `cycle` aus `A_dev` bestimmen den Split und das frühe Referenzfenster. `Fc`, `hs`, RUL und weitere Health-Spalten sind für die Diagnose ausgeschlossen. |

Alle Druckwerte in dieser Analyse sind absolut. Statischer Druck gehört zum lokalen Strömungszustand. Gesamtdruck entspricht idealisiert dem Druck nach isentroper Abbremsung auf Geschwindigkeit null. Die Beziehung $p_t/p=[1+(\gamma-1)M_{\mathrm{lokal}}^2/2]^{\gamma/(\gamma-1)}$ benötigt die **lokale** Machzahl und beschreibt keinen Totaldruckverlust. Die Flugmachzahl in `W` ist dafür ungeeignet. `Ps30/P24` ist ein Mischverhältnis. Auch `P30/P24` bleibt ein Proxy für $p_{t30}/p_{t25}$. `T24` nähert $T_{t25}$ an. [Datensatzpublikation, Tabellen 4–6](https://doi.org/10.3390/data6010005)

## Herleitung und Voraussetzungen

**Massenerhaltung und erster Hauptsatz.** Für ein festes Kontrollvolumen gilt
$\mathrm dM/\mathrm dt=\sum_{\rm ein}\dot m-\sum_{\rm aus}\dot m$.
Für einen stationären HPC mit Abzweigungen $b$ folgt
$\dot m_{25}=\dot m_{30}+\sum_b\dot m_b$, sofern keine weiteren Zuflüsse vorliegen. Mit Wellenleistung positiv *in* den HPC, Wärmefluss positiv *in* das Volumen und vernachlässigbarer Höhenenergie lautet die stationäre Energiebilanz
$P_{\rm HPC}=\dot m_{30}h_{t30}+\sum_b\dot m_b h_{t,b}-\dot m_{25}h_{t25}-\dot Q$.
Bei transientem Volumen kommt $\mathrm dE/\mathrm dt$ hinzu. $h_t=h+V^2/2$ enthält die Geschwindigkeitsenergie. Im adiabaten Ein-/Austrittsfall ohne Nebenströme erhält man
$w_{\rm HPC}=h_{t30}-h_{t25}$ [J/kg] und $P_{\rm HPC}=\dot m_{25}w_{\rm HPC}$ [W]. Mit konstantem $c_p$ ergibt sich $w_{\rm HPC}=c_p(T_{t30}-T_{t25})$. Diese Gasleistung und mechanische Wellenleistung können sich bei Verlusten unterscheiden.

**Verdichterwirkungsgrad und Druckverhältnis.** Für absolutes $T$, ideales Gas, konstante $c_p$ und $\gamma$, $\kappa=(\gamma-1)/\gamma$ sowie $\pi=p_{t30}/p_{t25}>1$ gilt $T_{t30,s}/T_{t25}=\pi^\kappa$. Der Total-zu-Total-Wirkungsgrad ist
$\eta_{\rm is}=(h_{t30,s}-h_{t25})/(h_{t30}-h_{t25})=(\pi^\kappa-1)/(T_{t30}/T_{t25}-1)$.
Daraus folgt $T_{t30}/T_{t25}=1+(\pi^\kappa-1)/\eta_{\rm is}$. Unter denselben Stoffannahmen und bei konstanter polytroper Verdichtereffizienz liefert $\mathrm d\ln T_t=\kappa\,\mathrm d\ln p_t/\eta_{\rm p}$ die Gleichungen $T_{t30}/T_{t25}=\pi^{\kappa/\eta_{\rm p}}$ und $\eta_{\rm p}=\kappa\ln\pi/\ln(T_{t30}/T_{t25})$. Die beiden Effizienzdefinitionen stimmen im Grenzfall eines infinitesimalen Druckschritts überein. Für veränderliches $c_p(T)$ verwendet man Enthalpie- und Entropieintegrale.

**Relatives Leistungsdifferential.** Die Näherung lautet
$P=\dot m c_p T_{\rm in}(\pi^\kappa-1)/\eta_{\rm is}$. Logarithmieren und differenzieren ergibt bei konstantem $c_p$, $\gamma$, ohne Wärmeübertragung, Zapfleistung und mechanische Verluste:
$$
\frac{\mathrm dP}{P}=\frac{\mathrm d\dot m}{\dot m}-\frac{\mathrm d\eta_{\rm is}}{\eta_{\rm is}}
+\frac{\mathrm dT_{\rm in}}{T_{\rm in}}+K_\pi\frac{\mathrm d\pi}{\pi},
\qquad K_\pi=\frac{\kappa\pi^\kappa}{\pi^\kappa-1}.
$$
Der letzte Faktor entsteht aus $\mathrm d\ln(\pi^\kappa-1)$. Nahe $\pi=1$ wächst $K_\pi$, weil der angenäherte spezifische Verdichteraufwand gegen null geht. Sinkende Effizienz erhöht die Leistung *bei festem* Druckverhältnis, Eintrittszustand und Massenstrom. Nach einer Neuanpassung am gekoppelten Betriebspunkt kann das Vorzeichen von $\Delta P$ wechseln.

**Korrigierte Drehzahl und korrigierter Massenstrom.** Bei fester Geometrie, Gaszusammensetzung und ähnlichem Strömungszustand skalieren Drehzahl und Massenstrom mit $N/\sqrt{T_t}$ und $\dot m\sqrt{T_t}/p_t$. In den Ausgangseinheiten rpm und kg/s ergeben sich
$N_{\rm corr}=N_c/\sqrt{T_{t25}/T_{\rm ref}}$ und
$\dot m_{\rm corr}=\dot m_{25}\sqrt{T_{t25}/T_{\rm ref}}/(p_{t25}/p_{\rm ref})$.
Die Arbeit verwendet 288,15 K und 101.325 Pa. Die Einheitenumrechnung verwendet °R × 5/9 → K, psia × 6.894,757293168 → Pa, lbm/s × 0,45359237 → kg/s und rpm × $2\pi/60$ → rad/s. Die beiden Referenzwerte sind Rechenkonventionen, keine Eintrittsmessungen.

**Kennfeld und Modifikatoren.** Eine übliche multiplikative Darstellung ist beispielhaft $\eta=s_\eta\eta_{\rm map}(n,r)$, $\dot m_{\rm corr}=s_W\dot m_{\rm map}(n,r)$, $\pi-1=s_\pi(\pi_{\rm map}(n,r)-1)$, mit korrigierter Drehzahlkoordinate $n$ und Betriebslinienkoordinate $r$. Off-Design-Kopplung ändert $n,r,T_{t25},p_{t25}$ mit. Daher enthält $\mathrm d\ln\dot m=\mathrm d\ln s_W+\mathrm d\ln\dot m_{\rm map}+\mathrm d\ln p_{t25}-\tfrac12\mathrm d\ln T_{t25}$, und $\mathrm d\ln\eta=\mathrm d\ln s_\eta+\mathrm d\ln\eta_{\rm map}$. Ein nur im pyCycle-Pilot eingesetztes Beispiel ist $s_\eta=s_{\eta,0}f_\eta$, $s_W=s_{W,0}f_W$; die archivierte Phase 1 fixierte übrige Design-Skalierungen. Die pyCycle-Faktoren $f$ sind vom DS05-Label getrennt. [pyCycle-Code](https://github.com/OpenMDAO/pyCycle/blob/867f1d6acb340d5a9840ce5a53345aa8893ce133/pycycle/elements/compressor_map.py) · [Mathioudakis et al.](https://doi.org/10.3390/en17143409)

**Hochdruckwelle.** Mit $\omega=2\pi N_c/60$, konstantem Trägheitsmoment $I$ und einem Vorzeichen für Leistung in Rotationsrichtung gilt
$I\omega\dot\omega=P_{\rm HPT}-P_{\rm HPC}-P_{\rm Zubehör}-P_{\rm mech,V}$.
Im stationären Modell steht links null. Für ein transient beschleunigendes Triebwerk ist die zusätzliche Leistung $P_{\rm accel}=I\omega\dot\omega$. $I$ [kg m²] und ein Zeitschritt in s werden für eine quantitative Schätzung benötigt. Für DS05 wird hier die beobachtete benachbarte Drehzahländerung pro Messschritt genutzt. [Yang et al.](https://doi.org/10.33737/jgpps/150548)

**Strukturierte Sensitivitäten und Offset.** Für $y=g(W,q(W,\theta),\theta)$ ist die Ableitung bei festem $W$ gleich $J_{yq}J_{q\theta}+\left.\partial_\theta g\right|_{W,q}$. Den expliziten Anteil darf man nur bei nachweislich vollständigem Vermittlungsmodell weglassen. Mit $x_c=x_{c,\rm ref}+f_c(W,\theta)$ ist die gemessene Kerndrehzahl $(1+b)x_c$. Der zusätzliche Residualterm ist exakt $b[x_{c,\rm ref}+f_c]$. Das lokale Whiten, Projektieren und Invertieren wird im separaten Sensitivitätsbericht beschrieben. [Phase 5.1](../b2_mathematical_framework/MATHEMATICAL_FRAMEWORK.md) · [Vollständige Herleitung als PDF](THERMODYNAMIC_DERIVATIONS.pdf)

## Quellen und Reichweite

| Quelle und eingesehener Stand | Beitrag zu Phase 5.2a |
| --- | --- |
| RWTH Aachen, Grundlagen der Turbomaschinen, WS 2024/25, Kap. 4–7, 9–10 und Gleichungskatalog | Der frühere Upload `Skriptum_GTM.pdf` ließ sich im aktuellen Arbeitskontext nicht abrufen. Der Gleichungskatalog war ebenfalls nicht verfügbar. Obige Bilanzen, Stoffannahmen und Differenziale sind eigenständig hergeleitet. Kapitel- und Gleichungsnummern des Skriptums sind offen. |
| Arias Chao et al. (2021), *Aircraft Engine Run-to-Failure Dataset under Real Flight Conditions for Prognostics and Diagnostics* (Volltext) | DS05, Simulationsmodell, Sensoren und Health-Definitionen. [DOI](https://doi.org/10.3390/data6010005) |
| Mathioudakis et al. (2024), *Signatures of Compressor and Turbine Faults in Gas Turbine Performance Diagnostics: A Review* (Abstract) | Aerodynamische Fehlersignaturen aus Änderungen von Kapazität und Effizienz. Das relative Muster hängt von Fehlerart und Maschine ab. [DOI](https://doi.org/10.3390/en17143409) |
| Simon und Rinehart (2016), *Sensor Selection for Aircraft Engine Performance Estimation and Gas Path Fault Diagnostics* (Abstract) | Gewichtete Sensorwahl und formale Schätzfehler als Vergleichsgrundlage. [DOI](https://doi.org/10.1115/1.4032339) |
| Qin et al. (2022), *Performance Degradation Evaluation of Low Bypass Ratio Turbofan Engine Based on Flight Data* (Abstract) | Mehrbetriebspunktanalyse bei begrenzter Sensorik ist publiziert und dient als methodischer Vergleich. [DOI](https://doi.org/10.3390/su14138052) |
| Yang et al. (2022), *Parameter selection for aeroengine transient state gas path analysis* (Abstract) | Transiente Zustände und Sensitivitätsanalyse motivieren eine getrennte Bewertung der Flugbereiche. [DOI](https://doi.org/10.33737/jgpps/150548) |
| Stenfelt et al. (2025), *Handling of model uncertainties for underdetermined gas path analysis* (Abstract) | Trennung von Mess-, Modell- und numerischen Unsicherheiten bei einer Mehrpunktdiagnose. [DOI](https://doi.org/10.1017/aer.2025.40) |
| Ren et al. (2023), *A Hybrid Degradation Evaluation Model for Aero-Engines* (Abstract) | Beispiel für die Kopplung thermodynamischer und gelernter Modellkomponenten, relevant für den Architekturvergleich. [DOI](https://doi.org/10.3390/su15010029) |
| Baldo et al. (2026), *Physics-Constrained Autoencoder for Interpretable Health Representation Learning in Turbofan Engines* (Preprint-Abstract) | Physikalisch strukturierte Zustandsrepräsentation in N-CMAPSS ist bereits Gegenstand aktueller Forschung. [arXiv](https://arxiv.org/abs/2611.14266) |
| Arias Chao et al. (2022), *Fusing physics-based and deep learning models for prognostics* (bibliografischer Eintrag) | Vergleichsliteratur für hybride Prognostik. Daraus wird hier keine diagnostische Trennbarkeit abgeleitet. [DOI](https://doi.org/10.1016/j.ress.2021.107961) |

Offen bleiben insbesondere die Einsicht in die genannten RWTH-Kapitel, eine breitere Volltextprüfung zur wissenschaftlichen Neuheit und die unabhängige Validierung an einer zweiten Triebwerkspopulation.
