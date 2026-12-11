# Physikalische HPC-Zwischenzustände

Die 24.960 historischen Messpunkte auf 390 DS05-Development-Flügen zeigen einen klaren Zusammenhang zwischen mehreren physikalischen Proxys und beiden HPC-Modifikatoren. Innerhalb der sechs einzelnen Triebwerkstrajektorien folgen die meisten Proxys beiden Zielgrößen ähnlich. Eine getrennte physikalische Antwort der beiden Modifikatoren ergibt sich aus diesen Korrelationen allein nicht.

## Berechnung und Abdeckung

Die Hauptauswertung verwendet 64 Messpunkte je Flug. Die Kontrolle verwendet dieselben acht historischen S4-Punkte wie Phase 5.1. Der Eintritt verwendet die LPC-Austrittsgrößen T24/P24, der Druckproxy verwendet zusätzlich den virtuellen Gesamtdruck P30. Korrigierter Massenstrom und Leistungsproxy benötigen den virtuellen Eintrittsmassenstrom W25. Für die Konstantstoff-Näherung gelten $c_p=1005$ J/(kg K) und $\gamma=1{,}4$. Alle Zeilen erfüllten positive absolute Druck-, Temperatur-, Drehzahl- und Massenstrombedingungen sowie Druck- und Temperaturzunahme. Kein Wirkungsgrad-Proxy lag über eins und kein Wert wurde abgeschnitten. [Definitionen und Einheiten](THERMODYNAMIC_FRAMEWORK.md) · [Datenprüfung](development_audit.json)

| Quantität | P05 | Median | P95 |
| --- | ---: | ---: | ---: |
| $\Delta T=T30-T24$ [K] | 375,53 | 427,29 | 473,53 |
| Spezifisches Werk [kJ/kg] | 377,41 | 429,43 | 475,90 |
| Gesamtdruckverhältnis $P30/P24$ [1] | 12,733 | 15,920 | 17,515 |
| Isentroper Wirkungsgrad-Proxy [1] | 0,876 | 0,895 | 0,906 |
| Korrigierte Kerndrehzahl [rpm] | 7.627,6 | 7.879,9 | 7.997,5 |
| Korrigierter Eintrittsmassenstrom [kg/s] | 64,84 | 76,27 | 81,45 |
| HPC-Gasleistungsproxy [MW] | 23,33 | 33,02 | 53,85 |

P05–P95 beschreibt die beobachtete Messpunktverteilung. Die Kennzahlen sind keine Unsicherheitsintervalle für die tatsächlichen HPC-Größen. [Quantile und Extremwerte](intermediate_summary.csv)

## Einfluss der physikalischen Annahmen

- **Station 24 als Eintrittsnäherung.** Wenn P25 hypothetisch 1 % bzw. 3 % unter P24 liegt, steigen Druckverhältnis und korrigierter Massenstrom um 1,01 % bzw. 3,09 %. Der Wirkungsgrad-Proxy steigt im Median um 0,53 % bzw. 1,60 % relativ. $T_{25}=1{,}01T_{24}$ senkt den Arbeits- und Leistungsproxy im Median um 0,75 % und erhöht den Wirkungsgrad-Proxy um 1,76 %. Die Szenarien schätzen keine realen Stationsfehler. [Sensitivitätstabelle](proxy_sensitivity.csv)
- **Druckart.** $Ps30/P30$ liegt im Median bei 0,9381 (P05–P95 0,9341–0,9401). Ein Ersatz von P30 durch Ps30 lässt den Druckquotienten in dieser Stichprobe im Median um etwa 6,2 % relativ sinken. Beide Signale beschreiben dieselbe Station bei unterschiedlichen Druckdefinitionen. [Quantile](intermediate_summary.csv)
- **Kühlluft und Seitenströme.** $(W22-W25)/W25$ liegt im Median nahe null, $(W31+W32)/W25$ bei 18,45 %, $W48/W25$ bei 93,63 %. W31/W32 bezeichnen HPT-Kühlluftpfade. Abzweigenthalpien, Arbeit bis zur Entnahme und die vollständige Komponenten-Massenbilanz fehlen. Ein illustrativer Abzweig von 5 % vor jeder Kompressionsarbeit senkt den HPC-Leistungsproxy um 5 %. Bei Entnahme nach der gesamten Kompressionsarbeit verschwindet dieser Effekt auf die bereits geleistete Arbeit. 5 % ist eine Rechengrenze dieses Szenarios. Die 18,45 % sind kein geschätzter Leistungskorrekturterm. [Zwischenzustände](intermediate_summary.csv) · [Annahmen](proxy_sensitivity.csv)
- **Variable Stoffwerte.** Die illustrative Kurve $c_p(T)=1005+0{,}18(T-300)$ J/(kg K), mit $R=287{,}05$ J/(kg K) für das Isentropenintegral, hebt den Arbeits- und Leistungsproxy im Median um 4,09 % und senkt den Wirkungsgrad-Proxy relativ um 4,88 %. Sie dient der Größenordnung, ohne die Simulator-Stoffwerte zu kalibrieren. Die Bilanz verwendet keine unabhängige tatsächliche Wellenleistungsmessung. [Stoffmodell-Sensitivität](proxy_sensitivity.csv)
- **Transienten.** Für alle 24.960 Zeilen lag der unmittelbar folgende Rohmesspunkt im gleichen Flug. $\Delta N_c$ über einen nativen Zeilenschritt hat P05 −2,25 und P95 +1,74 rpm. Die größten negativen Schritte reichen bis −159 rpm. Der Faktor $\omega\,\Delta\omega=P_{\rm accel}\Delta t/I$ liegt zwischen P05 −202,4 und P95 +158,7 s⁻². Ohne verifizierten Zeitschritt pro Zeile und Trägheitsmoment lässt sich daraus keine gemessene Leistung in MW ableiten. Die Trennung verwendet das foldlokale 75. Perzentil von $|\Delta N_c|$ (0,433–0,454 rpm je Messschritt). Sie trennt beobachtete Bewegungsstärke einschließlich möglicher Messschwankungen. Auch die bewegungsstärkere Gruppe deckt in jedem Fold alle 65 Flüge ab. [Rohdifferenzen](intermediate_summary.csv) · [Stratifizierte Auswertung](state_health_correlations.csv)

## Zusammenhang mit den beiden Labels

Die Betriebspunktbereinigung verwendet Ridge mit quadratischen Termen aus den vier W-Größen, separat mit den fünf äußeren Trainingsengines fit. Für jedes ausgelassene Triebwerk stehen die Medianwerte der korrigierten Messpunkte je Flug und die jeweiligen Health-Labels zur Verfügung. Angegeben ist der Median der sechs Spearman-Korrelationen. Die Grafik zeigt zusätzlich Minimum und Maximum über die sechs Engines. Dabei bleiben Engine, Zyklus und Label außerhalb der Bereinigungsfeatures. [Korrelationen je Fold, Auswahl und Betriebsbereich](state_health_correlations.csv)

| Zwischenzustand | Roh Eff | Roh Flow | W-bereinigt Eff | W-bereinigt Flow |
| --- | ---: | ---: | ---: | ---: |
| Temperaturhub / spezifisches Werk | −0,394 | −0,410 | −0,952 | −0,933 |
| Druckverhältnis-Proxy | +0,077 | +0,104 | +0,898 | +0,892 |
| Isentroper Effizienz-Proxy | +0,760 | +0,747 | +0,972 | +0,953 |
| Korrigierte Kerndrehzahl | −0,076 | −0,047 | −0,211 | −0,254 |
| Korrigierter Massenstrom | +0,224 | +0,212 | +0,932 | +0,920 |
| Leistungsproxy | −0,148 | −0,168 | −0,665 | −0,664 |

Bei acht S4-Punkten liegen die bereinigten Korrelationen des Wirkungsgrad-Proxys bei 0,958 und 0,939. In der ruhigeren Teilmenge liegen sie bei 0,973 und 0,952, in der bewegungsstärkeren bei 0,965 und 0,950. Die Hauptrichtungen bleiben also sichtbar. Der gemeinsame Verlauf der Modifikatoren und fehlende unabhängige Health-Perturbationen begrenzen die Aussage auf beobachtete Zusammenhänge. [Abbildung als PDF](figures/intermediate_associations.pdf)

![HPC-Zwischenzustände und Health-Modifikatoren](figures/intermediate_associations.png)
