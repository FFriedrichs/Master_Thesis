# Masterarbeit Aviation AI – Forschungsstand

**Stand:** 13. Dezember 2026

**Status:** DS05-Exploration, Rohsensor-Baseline, Feature-Ablation und Healthy-Reference-Pilot mit Robustheits- und Cross-Target-Analyse abgeschlossen. pyCycle-Machbarkeit, betriebspunktabhängige HPC-Sensitivitäten, modellinterne Schätzunsicherheit und nichtlineare Rückschätzung untersucht. Der Transfer auf DS05 wurde als Machbarkeitsprüfung ausgewertet. Die Fehlermechanismen und die gemeinsame inverse Schätzung wurden in Phase 4.1 und 4.2 untersucht. Phase 5.1 hat die mathematische Trennbarkeit und die Schätzung bei unbekanntem Nc-Offset geprüft. Phase 5.2 umfasst den strukturierten Vorwärtsmodell-Piloten und die Zwischenzustandsrekonstruktion. Phase 5.3a hat die physikalische Sensitivitätszerlegung im gekoppelten HBTF-Modell geprüft.

Phase 5.3b ist abgeschlossen. Die bias-robuste DS05-Messpunktauswahl verfehlt die vorab festgelegten Flow-MAE-Kriterien.

Phase 5.4a ist abgeschlossen. Die physikalisch gruppierte Fehlerkovarianz verfehlt die vorab festgelegten Diagnosekriterien. Die Fehlerprojektion zeigt die Bedeutung der schwachen Flow-Richtung und aktiver Health-Grenzen.

Phase 5.5a ist abgeschlossen. Eine unabhängige hypothetische Nc-Kalibrierbeobachtung mit bis zu 0,01 % SD auf dem geprüften Raster ermöglicht bei beiden Messpunktbudgets einen diagnostischen Vorteil der klassischen Inversion.

Phase 5.5b ist abgeschlossen. Der kalibrierungsbewusste diagnostische Loss verfehlt die vorab festgelegten KI-Kriterien. Die kalibrierte klassische Inversion bleibt die Referenz für die gemeinsame Schätzung.

## 1. Forschungsrichtung B2
**Arbeitstitel:** *Physics-Guided Estimation of High-Pressure Compressor Efficiency and Flow-Capacity Degradation under Varying Flight Conditions.*

**Problem:** Unterschiedliche Flug-/Betriebsbedingungen beeinflussen Temperatursignale, Drücke, Drehzahlen und Kraftstoffmassenstrom. Diese Schwankungen überlagern die Sensorfolgen einer langfristigen HPC-Degradation.

**Ziel:** Die zwei simulierten HPC-Degradationsparameter aus verfügbaren Sensor- und Betriebsgrößen schätzen und prüfen, ob physikalische Features/Modellbedingungen Generalisierung und Differenzierung verbessern.

**Vorgesehene Schritte:** (A) reine Daten-Baseline, (B) thermodynamisch motivierte Features, (C) gegebenenfalls stärkere Physikintegration. Eine tatsächliche Forschungslücke ist noch zu belegen; einfache Physikfeatures und Gas-Path-Analysis sind nicht neu.

## 2. Datensatz und Zugriff
**NASA N-CMAPSS DS05**, HDF5-Dateiname `N-CMAPSS_DS05.h5`.

- Der Datensatz wurde in **Google Colab** unter `/content/NCMAPSS/data/data_set/N-CMAPSS_DS05.h5` gefunden. **Dieser Pfad ist temporär und nur in der damaligen Colab-Laufzeit gültig.**
- Google Drive wurde unter `/content/drive` gemountet. Ein Kopieren von DS05 nach `/content/drive/MyDrive/Masterarbeit/NCMAPSS/N-CMAPSS_DS05.h5` wurde vorgeschlagen; **die erfolgreiche Kopie ist hier nicht bestätigt**.
- **Codex muss zuerst einen tatsächlich erreichbaren Dateipfad feststellen.** Nutze bei Bedarf eine konfigurierbare Umgebungsvariable `NCMAPSS_DS05_PATH`; keine automatische Gleichsetzung von Colab, Drive, lokalem PC und Codex Cloud.
- Keine großen HDF5-Daten in Git committen.

**Datenaufbau:**
- `A_dev`: (4.350.606, 4), Namen `['unit', 'cycle', 'Fc', 'hs']`.
- `W_dev`: (4.350.606, 4), Namen `['alt', 'Mach', 'TRA', 'T2']`.
- `X_s_dev`: (4.350.606, 14), Namen `['T24', 'T30', 'T48', 'T50', 'P15', 'P2', 'P21', 'P24', 'Ps30', 'P40', 'P50', 'Nf', 'Nc', 'Wf']`.
- `T_dev`: (4.350.606, 10), Namen `['fan_eff_mod', 'fan_flow_mod', 'LPC_eff_mod', 'LPC_flow_mod', 'HPC_eff_mod', 'HPC_flow_mod', 'HPT_eff_mod', 'HPT_flow_mod', 'LPT_eff_mod', 'LPT_flow_mod']`.
- Entsprechende `_test`-Matrizen haben 2.562.046 Zeilen. `X_v_*` sind virtuelle Sensoren, `Y_*` RUL-Zielgrößen.
- Es wurden 6 Development-Triebwerke und 491 Entwicklungsflüge gezählt. Separater offizieller Testteil bleibt für die Modellvalidierung zunächst unberührt.

## 3. Bestätigte explorative Ergebnisse

### Simulierte HPC-Degradation (letzter Flug pro Development-Engine)
| Engine | Flüge | `HPC_eff_mod` | `HPC_flow_mod` |
|---|---:|---:|---:|
| 1 | 80 | -0.024471 | -0.008560 |
| 2 | 80 | -0.024164 | -0.017599 |
| 3 | 65 | -0.023401 | -0.015008 |
| 4 | 99 | -0.023846 | -0.020451 |
| 5 | 100 | -0.009095 | -0.076793 |
| 6 | 67 | -0.014420 | -0.059308 |

**Beobachtung:** 1–4 zeigen im Endzustand relativ größere Efficiency-Modifikationen; 5–6 relativ größere Flow-Modifikationen. Das belegt unterschiedliche *simulierte* Trajektorien, nicht automatisch unterschiedliche realphysikalische Schadensmechanismen. Endwerte sind wegen verschiedener Lebensdauern nicht als gleiche Degradationsraten zu interpretieren.

### Early-/Late-Matching
- Früh-/Spät-Vergleich mittels nearest-neighbor Matching anhand `alt`, `Mach`, `TRA`, `T2` in skalierten Betriebsvariablen; explorativer Distanz-Schwellenwert 0.35. Die späten Messpunkte konnten mehrfach verwendet werden.
- Engine 1: 1.074 Paare, 238 als mehrfach genutzt gemeldete späte Partner, Median der gepaarten Δ(T30/T24) = **+0.01634**.
- Engine 5: 703 Paare, 175 mehrfach genutzte späte Partner, Median Δ(T30/T24) = **+0.01313**.
- Der Vergleich der absoluten standardisierten Mittelwertunterschiede (`alt`, `Mach`, `TRA`, `T2`) vor/nach Matching zeigte bei allen sechs Engines nach Matching Werte **unter ca. 0.03** (aus einer bereitgestellten Heatmap). Dies beschreibt verbesserte Balance der *Mittelwerte*, noch nicht die Ähnlichkeit aller Einzelpaare oder Verteilungen.
- Die P05-P95-Darstellungen gepaarter *relativer* Änderungen zeigten aus den Plots ungefähr: `T30/T24` bei allen sechs Engines im Median **+0.6 bis +0.8 %**; `T48` **+1.1 bis +1.7 %**; `Nc` in Engines 1–4 nahe 0 %, Engines 5–6 etwa **+0.7 bis +0.8 %**; `Wf` Mediane positiv; `Ps30` Mediane negativ. Dies sind **grob abgelesene Werte**, keine gesicherten exakten Messzahlen.
- P05-P95 beschreibt Beobachtungsstreuung, **keine Konfidenzintervalle**. 4,35 Mio. Messzeilen sind nicht 4,35 Mio. unabhängige Triebwerke; Korrelations- und Wiederverwendungseffekte beachten.

## 4. Physikalischer Bezug aus „Grundlagen der Turbomaschinen“
RWTH-Vorlesungsskript *Grundlagen der Turbomaschinen*, Wintersemester 2024/25, 290 PDF-Seiten. Relevant:
- Kapitel 3.3: Flugtriebwerke.
- Kapitel 4.1: Verdichterarbeit und Totalenthalpieänderung, `a_V = h_t,a - h_t,e`.
- Kapitel 7: Isentroper/polytroper Wirkungsgrad.
- Kapitel 9: Ähnlichkeitsgesetze.
- Kapitel 10: Off-Design-Verhalten, Betriebsgrenzen, Verdichterkennfelder.
- Kapitel 13: Verschleiß/Verschmutzung/Erosion.

**Direkter Quellenabgleich vom 13. Dezember 2026.** Die hochgeladene Originaldatei `Skriptum_GTM.pdf` (WS 2024/25, 290 Seiten) war für diesen Abgleich verfügbar. Die Nummern unten bezeichnen PDF-Seiten. Frühere Phasenberichte dokumentieren den damaligen Zugriffsstand.

- **Arbeit und Energie.** GTM Gl. (4.1), PDF-S. 62, und (5.34), PDF-S. 81, begründen die Verdichterarbeit aus dem Totalenthalpiehub im stationären adiabaten Fall bei vernachlässigbarer Höhenänderung. Bei mehreren Ein- oder Austritten braucht die Bilanz die einzelnen Enthalpieströme. GTM Gl. (5.133) und (5.134), PDF-S. 101, setzen für die vereinfachte Euler-Rotorarbeit $u_2c_{u2}-u_1c_{u1}$ ausdrücklich vernachlässigbare Reibarbeit am Gehäuse voraus. Die Drallkomponenten sind in DS05 nicht direkt gemessen.
- **Wirkungsgrad und Notation.** GTM Gl. (7.17), PDF-S. 127, behandelt den polytropen statisch-zu-statischen Verdichterwirkungsgrad. Gl. (7.20), PDF-S. 128, und Gl. (7.26), PDF-S. 129, definieren den isentropen Total-zu-Total- bzw. Statisch-zu-statisch-Wirkungsgrad. Die für B2 verwendete ideale Total-zu-Total-Temperatur-Druck-Formel ist eine Ableitung unter angegebenen Stoff- und Prozessannahmen. Das GTM-Symbol κ bezeichnet $c_p/c_v$. In der Herleitung zu Phase 5.3a ist γ der Isentropenexponent und κ steht dort für $(\gamma-1)/\gamma$. Bei Übernahmen die Notation ausdrücklich abgleichen.
- **Ähnlichkeit und Kennfeld.** GTM Gl. (9.5), (9.6) und (9.18), PDF-S. 166 und 169, definieren Durchsatz-, Enthalpie- und Druckkenngröße. Gl. (10.38) und (10.43), PDF-S. 204–205, geben die korrigierte Drehzahl und den korrigierten Massenstrom mit **288 K** und **1,01325 bar** als Skriptreferenz an. Abb. 10.11, PDF-S. 206, zeigt das Verdichterkennfeld. Projektbezogene Referenzen wie 288,15 K sind separat anzugeben. Für DS05 bleibt T24 eine Näherung für die HPC-Eintrittstemperatur und Ps30/P24 ein Druckindikator. Die durch die Triebwerkskopplung bedingte Änderung des Betriebspunkts, die DS05-Health-Skala und ein unbekannter Nc-Sensorgain sind eigenständige Modellannahmen und getrennt zu begründen.

Mögliche physikalisch motivierte Features (nach Prüfung von Sensorverfügbarkeit und Einheiten):
- Temperaturverhältnis `T30 / T24`.
- Temperaturhub `T30 - T24`, mit konsistenten Einheiten.
- Korrigierte Core-Drehzahl `Nc / sqrt(T24/T_ref)` mit korrektem Temperatureinheitensystem (DS05-Sensortemperaturen liegen in °R vor. Für die Korrektur werden sie in K umgerechnet).
- `Ps30 / P24` nur als empirischer Druckindikator, **nicht** als HPC-Gesamtdruckverhältnis.
- Zusatzsignale `Wf`, `T48`, `Nc`, `P24`, `Ps30`.

## 5. Aktuelle offene Fragen
1. Lassen sich `HPC_eff_mod` und `HPC_flow_mod` unter zurückgehaltenen Triebwerken zuverlässig und separat schätzen?
2. Generalisiert ein Modell auf die flow-dominierten Engines 5/6, wenn solche Profile nicht im Training vorkommen?
3. Welche physikalischen Features verbessern die getrennte Schätzung tatsächlich, gegenüber einer starken Rohsensor-Baseline?
4. Wie empfindlich sind die Early-/Late-Ergebnisse gegenüber Matching-Schwelle, mehrfachen Late-Partnern, Flugzyklen und Betriebsfenstern?
5. Wie verlässlich sind relative Sensoränderungen pro Triebwerk, wenn mehrere Beobachtungen aus demselben Flug stammen?

## 6. Abgeschlossene Rohsensor-Baseline
**Referenzmodell A: Random-Forest-Regressor** für zwei Ziele `HPC_eff_mod`, `HPC_flow_mod`.
- Input ausschließlich `W_dev` + `X_s_dev`.
- Leave-One-Engine-Out-Cross-Validation auf allen sechs Development-Engines.
- Dokumentierte reproduzierbare und nach Triebwerk/Flug ausgewogene Stichprobe bei Rechenlimits.
- Engine-spezifische MAE/RMSE pro Zielgröße, Ist-vs.-Prognose-Abbildungen, Fehleranalyse insbesondere Engines 5 und 6.
- Offizielle Testdaten nicht für Training, Tuning oder Modellwahl nutzen.
- **Noch keine** zusätzlichen Physics-Guided-Features im ersten Baseline-Experiment.

## 7. Zuständigkeiten und Aktualisierung
- Wissenschaftliche Diskussion in ChatGPT-Projekt **Masterarbeit**.
- Codex für Umsetzung, Debugging, reproduzierbare Auswertung.
- Nach jedem größeren Experiment bestätigte Ergebnisse und Annahmen in diese Datei eintragen. Das ist eine **manuell bzw. per explizitem Codex-Auftrag gepflegte Übergabe**, keine automatische Synchronisierung mit ChatGPT-Unterhaltungen.

## 8. Abgeschlossenes Experiment B2 – Physics-Guided Feature Engineering

### Methode und Annahmen

- Development-Engines 1–6 mit den originalen Leave-One-Engine-Out-Folds und identischen nullbasierten HDF5-Zeilen. Je Engine 65 Zyklen und je Zyklus 64 Messpunkte. Pro Fold 20.800 Trainings- und 4.160 Validierungszeilen.
- A verwendet die überprüften Out-of-Fold-Vorhersagen der Rohsensor-Baseline. B ergänzt alle vier Features. C ergänzt je Variante genau ein Feature zu denselben 18 Rohgrößen.
- Gemeinsamer Random Forest für beide Zielgrößen mit 100 Bäumen, max_depth=14, min_samples_leaf=8, max_features=1.0, Bootstrap und Seed 42. Der Zielwert-Scaler wird je Fold ausschließlich auf dessen Training gefittet. Die Formeln der Features sind zeilenweise und enthalten keine angepassten Parameter. Offizielle Testdaten blieben für die spätere Bewertung reserviert.
- Die N-CMAPSS-Publikation gibt T24 und T30 in °R, Nc in rpm und P24/Ps30 in psia an. Die DS05-HDF5-Datei enthält an den Sensorfeldern keine Einheitenattribute. T24/T30 wurden für die Formeln in K umgerechnet (°R × 5/9). [Arias Chao et al., Tabelle 5](https://doi.org/10.3390/data6010005)
- Temperaturverhältnis T30/T24 dimensionslos, Temperaturhub T30−T24 in K, korrigierte Core-Drehzahl Nc/√(T24/T_ref) in rpm. T_ref = 288,15 K = 518,67 °R entspricht der Standardtemperatur auf Meereshöhe. Ps30/P24 ist dimensionslos und verwendet den statischen HPC-Austrittsdruck und den Gesamtdruck am LPC-Austritt. P24 kennzeichnet laut N-CMAPSS-Tabelle 5 den LPC-Austritt. [U.S. Standard Atmosphere 1976](https://ntrs.nasa.gov/api/citations/19770009539/downloads/19770009539.pdf)

### Ergebnisse

Die Mittelwerte gewichten alle sechs Engines gleich. Positive relative Änderungen bezeichnen eine Verringerung des MAE gegenüber A.

| Variante | Efficiency MAE | Verbesserung | Flow MAE | Verbesserung |
|---|---:|---:|---:|---:|
| A Rohsensoren | 0,00174 | +0,00 % | 0,00414 | +0,00 % |
| B Alle vier | 0,00201 | -15,68 % | 0,00370 | +10,42 % |
| C T30/T24 | 0,00208 | -19,50 % | 0,00441 | -6,69 % |
| C T30−T24 | 0,00171 | +1,44 % | 0,00415 | -0,34 % |
| C Nc korrigiert | 0,00239 | -37,21 % | 0,00423 | -2,23 % |
| C Ps30/P24 | 0,00175 | -0,54 % | 0,00415 | -0,31 % |

| Flow-Fold | MAE A → B | Bias A → B | MAE bei Istwert ≤ −0,04 A → B |
|---|---:|---:|---:|
| Engine 5 | 0,00773 → 0,00622 | +0,00701 → +0,00496 | 0,04191 → 0,03083 |
| Engine 6 | 0,00697 → 0,00576 | +0,00551 → +0,00441 | 0,03775 → 0,02315 |

- Die vier gemeinsamen Features verbessern den mittleren Flow-MAE um 10,42 % bei einem um 15,68 % höheren Efficiency-MAE. Keine Einzelergänzung verbessert den mittleren Flow-MAE. Die korrigierte Drehzahl allein verbessert den Flow-RMSE um 3,60 %, während der Efficiency-MAE um 37,21 % steigt. Der kleine Efficiency-MAE-Vorteil des Temperaturhubs allein beträgt 1,44 %.
- Der kleinste mittlere Flow-MAE in diesem Vergleich stammt aus „B Alle vier“, der größte aus „C T30/T24“. Der jeweils separat hinzugefügte Sensorableitungseffekt gilt für dieses Modell, diese Stichprobe und diese sechs Folds. Die Variantenwahl anhand dieser Folds ist explorativ.
- Stark negative Flow-Werte (≤ −0,04, zehn Flüge aus Engines 5 und 6) zeigen weiterhin positiven Bias. A: +0,04006, B: +0,02721. Positives Vorzeichen bedeutet eine Vorhersage näher an null.
- Engine 5: Trainingsminimum -0,05931, Validierungsminimum -0,07679. 192 Zeilen aus drei Flügen liegen unter dem Trainingsbereich. Auf diese Zeilen entfallen in A 51,9 % der quadrierten Fehler. Der Fehler innerhalb des Bereichs bleibt mit MAE 0,00568 relevant. Engine 6 liegt vollständig im Trainingszielbereich.
- Ein Random Forest kann mit Mittelwerten aus Trainingszielen nicht über deren Bereich hinaus extrapolieren. Die mittlere Distanz zum Trainingsintervall beträgt bei Engine 5 über alle Validierungszeilen 0,000376 und ist eine untere Schranke des MAE durch die Bereichsgrenze. Ein hoher Fehleranteil in den Zeilen außerhalb des Intervalls misst daher nicht unmittelbar den durch die Grenze verursachten Fehleranteil.

### Offene Fragen

- Bleibt der Vorteil einer ausgewählten Variante bei weiterer gruppierter Validierung erhalten? Die sechs Development-Folds werden bereits für den Variantenvergleich verwendet.
- Welche Rolle spielen Betriebsregime, die Trainingsdichte bei starker Flow-Degradation und Unterschiede zwischen Triebwerken für die verbleibenden Fehler innerhalb des Trainingszielbereichs?
- Ist der Vorteil über weitere Engine-Populationen und Degradationsverläufe stabil? Die offizielle DS05-Testauswertung steht weiterhin aus.

Ergebnisdateien: `metrics_by_engine.csv`, `metrics_macro.csv`, `severity_by_engine.csv`, `severity_pooled.csv`, `fold_target_ranges.csv`, `errors_by_range_position.csv`, `severity_and_range_by_engine.csv`, `flow_engines_5_6.csv`, die Out-of-Fold-Vorhersagen, die Konfiguration und drei Vergleichsdiagramme.

## 9. Vollständiger Feature-Vergleich B2

### Versuchsaufbau

- Alle 16 Teilmengen der vier bereits eingeführten Features, jeweils zusätzlich zu denselben 18 Rohgrößen. Das ergibt 96 Kombination-Fold-Auswertungen mit identischen DS05-Development-Zeilen, sechs LOEO-Folds, denselben Forest-Parametern und Seed 42. Die Scaler der Zielwerte wurden nur mit der jeweiligen Trainings-Engine-Gruppe gefittet. Die offiziellen Testdaten sind weiterhin reserviert.
- Gespeicherte OOF-Prognosen der vier Einzelergänzungen wurden nach Stichproben- und Konfigurationsabgleich wiederverwendet. A und B wurden für die Importance reproduziert. Alle sechs Zweier- und vier Dreierkombinationen wurden erstmals auf allen sechs Development-Folds trainiert.
- MAE und RMSE werden je Engine ausgewiesen. Die Makrowerte sind Mittelwerte der sechs Engine-Kennzahlen. Positive prozentuale Änderungen bezeichnen eine Verbesserung gegenüber A. Die Interaktion einer Feature-Paarung ist der Unterschied der bedingten Verbesserungen mit und ohne das zweite Feature, gemittelt über die übrigen Kombinationen.
- MDI misst die gemeinsame Split-Nutzung des Multioutput-Forests. Zusätzlich wurden bei A und B auf den zurückgehaltenen Engines gemeinsam permutierte Rohsensorblöcke je Ziel untersucht, fünf Wiederholungen pro Fold. Die Betriebszustandszellen basieren auf Trainingstertilen von alt, Mach, TRA und T2. Abgeleitete Spalten werden aus den veränderten Rohwerten neu berechnet. Überlappende Blöcke und Korrelationen schließen eine additive Interpretation aus.
- Der deskriptive Grenzwert für starke Flow-Degradation ist HPC_flow_mod ≤ −0,04. Bereichsvergleiche verwenden das Minimum und Maximum des jeweiligen Trainingsfolds.

### Bestätigte Befunde

| Variante | Efficiency MAE | Δ Efficiency MAE | Flow MAE | Δ Flow MAE |
|---|---:|---:|---:|---:|
| 00 A Rohsensoren | 0,00174 | +0,00 % | 0,00414 | +0,00 % |
| 01 T-Verhältnis | 0,00208 | -19,50 % | 0,00441 | -6,69 % |
| 02 T-Hub | 0,00171 | +1,44 % | 0,00415 | -0,34 % |
| 03 T-Verhältnis + T-Hub | 0,00207 | -18,82 % | 0,00441 | -6,64 % |
| 04 Nc korr. | 0,00239 | -37,21 % | 0,00423 | -2,23 % |
| 05 T-Verhältnis + Nc korr. | 0,00217 | -24,67 % | 0,00419 | -1,33 % |
| 06 T-Hub + Nc korr. | 0,00237 | -36,23 % | 0,00420 | -1,63 % |
| 07 T-Verhältnis + T-Hub + Nc korr. | 0,00216 | -24,43 % | 0,00419 | -1,35 % |
| 08 Druck | 0,00175 | -0,54 % | 0,00415 | -0,31 % |
| 09 T-Verhältnis + Druck | 0,00179 | -2,66 % | 0,00424 | -2,56 % |
| 10 T-Hub + Druck | 0,00173 | +0,68 % | 0,00415 | -0,36 % |
| 11 T-Verhältnis + T-Hub + Druck | 0,00177 | -1,94 % | 0,00422 | -2,05 % |
| 12 Nc korr. + Druck | 0,00226 | -30,05 % | 0,00382 | +7,69 % |
| 13 T-Verhältnis + Nc korr. + Druck | 0,00201 | -15,81 % | 0,00372 | +10,13 % |
| 14 T-Hub + Nc korr. + Druck | 0,00224 | -29,01 % | 0,00378 | +8,70 % |
| 15 T-Verhältnis + T-Hub + Nc korr. + Druck | 0,00201 | -15,68 % | 0,00370 | +10,42 % |

- Kleinster mittlerer MAE für HPC_eff_mod: 02 T-Hub, 0,00171 (+1,44 % gegenüber A). Verbesserung gegenüber A bei 3 von sechs Engines.
- Kleinster mittlerer MAE für HPC_flow_mod: 15 T-Verhältnis + T-Hub + Nc korr. + Druck, 0,00370 (+10,42 % gegenüber A). Verbesserung gegenüber A bei 4 von sechs Engines.
- B verbessert den Flow-MAE bei 4 von sechs Engines. Die Änderung beträgt -1,20 % bei Engine 1–4 und +18,43 % bei Engine 5–6.
- Alle vier Varianten mit besserem mittlerem Flow-MAE enthalten korrigiertes Nc und Ps30/P24. Dieses Paar verbessert den MAE bereits um 7,69 %, zusammen mit T30/T24 um 10,13 %. Bei allen vier Varianten ist der mittlere Flow-MAE für Engines 1–4 höher als in A.
- Für Efficiency erhöht korrigiertes Nc den mittleren MAE über alle gepaarten Feature-Kontexte um 0,000373. B erhöht den Efficiency-MAE auf allen sechs Engines.

| Flow-Bereich | Zeilen | MAE A | MAE B |
|---|---:|---:|---:|
| Engine 5, innerhalb | 3968 | 0,00568 | 0,00475 |
| Engine 5, außerhalb | 192 | 0,04992 | 0,03665 |
| Engine 5, stark innerhalb | 192 | 0,03390 | 0,02501 |
| Engine 5, stark außerhalb | 192 | 0,04992 | 0,03665 |
| Engine 6, innerhalb | 4160 | 0,00697 | 0,00576 |
| Engine 6, außerhalb | 0 | – | – |
| Engine 6, stark innerhalb | 256 | 0,03775 | 0,02315 |
| Engine 6, stark außerhalb | 0 | – | – |

- Der Trainingsfold für Engine 5 umfasst 256 stark negative Flow-Zeilen aus vier Flügen von Engine 6.
- Der Trainingsfold für Engine 6 umfasst 384 stark negative Flow-Zeilen aus sechs Flügen von Engine 5.

- In B entfällt im Mittel 72,3 % der MDI auf die vier abgeleiteten Features.
- Flow, Temperatur T24/T30: MAE-Anstieg unter gemeinsamer Permutation in A 0,00049 und in B 0,01071.
- Flow, Core-Drehzahl Nc: MAE-Anstieg unter gemeinsamer Permutation in A 0,00265 und in B 0,01172.
- Flow, Druck P24/Ps30: MAE-Anstieg unter gemeinsamer Permutation in A 0,00173 und in B 0,00309.
- Flow, Alle fünf Quellsensoren: MAE-Anstieg unter gemeinsamer Permutation in A 0,00306 und in B 0,00245.
- Druckindikator vs. Ps30: Spearman-ρ je Engine zwischen 0,30 und 0,91.
- Nc korrigiert vs. Nc: Spearman-ρ je Engine zwischen 0,68 und 0,96.
- Temperaturverhältnis vs. Temperaturhub: Spearman-ρ je Engine zwischen 0,75 und 0,97.
- Größte mittlere positive Paarinteraktion im Flow-MAE: Nc korrigiert + Ps30/P24 (0,000363 in MAE-Einheiten).

### Interpretation und offene Hypothesen

- Alle vier Feature-Formeln sind deterministische Funktionen derselben gemessenen Rohsensoren. Sie können die Schwellenbildung in achsenparallelen Bäumen erleichtern oder die gemeinsame Aufteilung der zwei Ziele verschieben. Das ist eine mögliche Erklärung für kombinations- und zielabhängige Ergebnisse. MDI und Permutation liefern separate, beschreibende Hinweise.
- Die Analyse der Trainingszielbereiche trennt eine mathematische Extrapolationsgrenze von Fehlern innerhalb der abgedeckten Spanne. Unterschiede in Dichte, Betriebsregimen und Übertragbarkeit zwischen Triebwerken sind mögliche Ursachen für die verbleibenden Fehler. LOEO hält immer nur eine Engine zurück. Beide flow-dominierten Engines gleichzeitig aus dem Training zu entfernen wäre eine separate Fragestellung.
- Das Ranking nutzt sechs Development-Folds und einen Seed. Die 16 Varianten sind daher explorativ zu vergleichen. Kleine Vorteile sollten vor einer bestätigenden Bewertung auf weiteren unabhängigen Triebwerken überprüft werden.

Ergebnisse in `b2_grid`: `metrics_by_engine.csv`, `stability.csv`, `factorial_effects_by_engine.csv`, `factorial_effects_macro.csv`, `feature_mdi.csv`, `feature_permutation_by_engine.csv`, `feature_correlations.csv`, `fold_target_ranges.csv`, `flow_error_partitions.csv` und vier Vergleichsdiagramme.

## 10. Healthy Reference und Sensorresiduen

### Versuchsaufbau

- Die Rohsensor-Baseline A und die Vier-Feature-Variante B verwenden die abgeglichenen Vorhersagen aus denselben sechs DS05-Development-Folds und denselben 24.960 HDF5-Zeilen. R nutzt die vier Betriebsgrößen plus 14 Sensorresiduen. AR ergänzt die 18 Rohgrößen um diese Residuen. Die Random-Forest-Parameter und der Seed 42 entsprechen der Baseline. Die offiziellen Testdaten bleiben reserviert.
- Die Healthy-Referenz schätzt 14 Sensorwerte mit distanzgewichtetem kNN (k=15, euklidisch) aus alt, Mach, TRA und T2. Der Scaler wird auf den jeweiligen frühen Referenzdaten angepasst. Die Stichprobenzeilen der Zyklen 1–10 gelten als annähernd gesund. Der Gesundheitszustand wurde bei der Auswahl nicht über hs oder HPC-Zielwerte verifiziert.
- Sensorresiduum = Messwert minus Referenzprognose. Für jede der fünf Trainings-Engines kommen die Referenzwerte aus den jeweils vier übrigen Trainings-Engines. Die äußere Validierungs-Engine erhält eine Referenz aus allen fünf Trainings-Engines. Engine und Zyklus dienen der Auswahl und Aufteilung.
- Die Abdeckungsdiagnose misst den Abstand zum 15. frühen Nachbarn im standardisierten Betriebsraum. Der Schwellenwert entspricht dem 95. Perzentil früher Trainingspunkte bei einem Vergleich nur mit den jeweils anderen Trainings-Engines. Zusätzlich wird geprüft, ob ein Punkt den frühen Min-Max-Bereich einer einzelnen Betriebsgröße verlässt. Die späte Phase sind die letzten 15 % der Zyklusspanne der jeweiligen Engine.

### Ergebnisse

| Variante | Efficiency MAE | Efficiency RMSE | Flow MAE | Flow RMSE |
|---|---:|---:|---:|---:|
| A Rohsensoren | 0,00174 | 0,00255 | 0,00414 | 0,00712 |
| B Vier Physikfeatures | 0,00201 | 0,00298 | 0,00370 | 0,00598 |
| R Betriebsgrößen + Residuen | 0,00078 | 0,00130 | 0,00183 | 0,00341 |
| AR Rohsensoren + Residuen | 0,00079 | 0,00133 | 0,00191 | 0,00369 |

| Starker Flow ≤ −0,04 | Flüge | A MAE / Bias | B MAE / Bias | R MAE / Bias | AR MAE / Bias |
|---|---:|---:|---:|---:|---:|
| Engine 5 | 6 | 0,04191 / 0,04191 | 0,03083 / 0,03082 | 0,01369 / 0,01324 | 0,01379 / 0,01343 |
| Engine 6 | 4 | 0,03775 / 0,03728 | 0,02315 / 0,02180 | 0,01179 / 0,00954 | 0,01190 / 0,00951 |

| Engine | Späte Punkte über Referenzdistanz | Späte Punkte außerhalb einer Einzelspanne |
|---|---:|---:|
| 1 | 1,41 % | 0,94 % |
| 2 | 0,94 % | 5,31 % |
| 3 | 10,31 % | 0,16 % |
| 4 | 1,41 % | 1,41 % |
| 5 | 1,72 % | 0,16 % |
| 6 | 1,56 % | 9,06 % |

- Die Referenz erzielt bei 84 von 84 Engine-Sensor-Vergleichen in den ausgelassenen frühen Zyklen einen niedrigeren MAE als der konstante Median des jeweiligen frühen Trainingssatzes.
- Relativer MAE-Gewinn gegenüber A (positiv bedeutet kleinerer Fehler): R für Efficiency 55,37 % und Flow 55,81 %. AR für Efficiency 54,84 % und Flow 53,76 %. Bias = Prognose minus Istwert.
- R senkt den MAE für beide Ziele bei allen sechs Engines. Die Ergänzung der Rohsensoren in AR bringt im Mittel keinen zusätzlichen Gewinn. Bei Engine 5 steigt der Efficiency-RMSE von A zu R von 0,00157 auf 0,00174, während der MAE sinkt.
- Von den stark degradierten Fällen der Engine 6 liegen vier Messpunkte aus zwei Flügen über der Referenzdistanz. In dieser kleinen Teilmenge hat R einen höheren Flow-MAE als B (0,04972 gegenüber 0,03196). Bei Engine 5 liegen 192 Flow-Werte unter dem Trainingszielbereich. R reduziert dort den MAE gegenüber B auf 0,01649 und unterschätzt die Degradation weiterhin.
- Die Abstandsschwelle und die Einzelspannen prüfen unterschiedliche Aspekte der Abdeckung. Die Schwellenprüfung ist relativ zu den frühen Trainingszuständen. Eine gute numerische Abdeckung belegt nicht, dass der Residualwert bei einem späten Betriebszustand die Degradation isoliert.

### Interpretation und offene Fragen

- Der Pilot prüft im gezielten Vergleich, ob sich eine einfache, betriebspunktabhängige Referenz für gegebene Sensoren und Forest-Parameter lohnt. Die Evidenz stammt aus denselben sechs Development-Triebwerken.
- Offen bleiben die Empfindlichkeit gegenüber dem frühen Referenzfenster, triebwerksspezifische Sensor-Offsets und die Abdeckung gemeinsam variierender Betriebsbedingungen. Die offizielle DS05-Testauswertung steht aus.
- Die Forschungsfrage bleibt vorläufig: Wie zuverlässig lässt sich HPC-Degradation bei variierenden Flugbedingungen aus verfügbaren Sensoren schätzen, wenn Wirkungsgrad- und Durchflussdegradation unterschiedlich stark ausgeprägt sind? Der potenzielle methodische Beitrag ist die gezielte Untersuchung der Betriebspunktbereinigung und ihrer Grenzen. Die Neuheit erfordert weiterhin einen Literaturabgleich.

Ergebnisse: `predictions_oof.csv`, `sensor_residuals_oof.csv`, `reference_early_by_sensor.csv`, `metrics_by_engine.csv`, `metrics_macro.csv`, `metrics_by_subset.csv`, `healthy_operating_coverage.csv`, `coverage_rows.csv`, `fold_target_ranges.csv`, Konfiguration und zwei Diagramme.

## 11. Robustheitsprüfung der Healthy Reference

- Alle neun Kombinationen aus den ersten 5, 10 oder 15 Flugzyklen und k = 5, 15 oder 30 wurden in denselben sechs Development-LOEO-Folds getestet. Forest, Zielwert-Scaler und Seed 42 entsprechen dem Pilot. Bei 10 Zyklen und k = 15 wurden die bisherigen Vorhersagen reproduziert. Die offiziellen Testdaten bleiben reserviert.
- Der Makro-MAE sinkt gegenüber A in allen neun Einstellungen um 48,82–55,39 % für Efficiency und 48,32–59,31 % für Flow. Der Flow-MAE und der Flow-RMSE sinken in allen 54 Kombinationen aus Engine und Einstellung. Für Efficiency steigt der RMSE von Engine 5 bei allen neun Einstellungen um 5,54–35,41 %. Mit einem Referenzfenster von 15 Zyklen steigt dort auch der MAE. Im Pilot sinkt der MAE auf Flugmitteln um 66,19 % für Efficiency und 59,68 % für Flow.
- Fest 65 Flüge à 64 Zeilen reproduziert die historischen 24.960 Zeilen bei engineweiser Stichprobenbildung und festem Budget. Bei fest 50 × 64 sinkt der MAE um 51,46 % bzw. 51,92 %. Unter Auswertung auf den ursprünglichen Zeilen sind es 51,56 % bzw. 52,99 %. Das kleinere Budget ändert die Trainings- und Referenzstichprobe.
- Je Fold wurden alle fünf zulässigen Gruppen aus vier Trainingstriebwerken als Referenz für die Validierungsengine geprüft. Der Forest und die Trainingsresiduen blieben gleich. Über alle 30 Fälle beträgt der Makro-MAE-Gewinn 53,54 % für Efficiency und 53,08 % für Flow. Damit erklärt die größere Referenz im Hauptvergleich nur einen kleinen Teil des Vorteils.
- Bei starkem Flow (Istwerte ≤ −0,04) verbessert R den MAE in jedem Rasterlauf um 61,07–80,49 % für Engine 5 und 61,19–74,00 % für Engine 6. Der mittlere Vorhersagefehler bleibt dort positiv. Für vier starke, referenzferne Punkte aus zwei Flügen von Engine 6 liegt der Pilot-MAE bei 0,04972 gegenüber 0,05178 in A. Geringe Betriebspunktabdeckung markiert mögliche Fehlerfälle. Ein ursächlicher Effekt lässt sich aus diesen kleinen Teilgruppen nicht ableiten.
- Offene Fragen betreffen die Generalisierung auf weitere Engines und Seeds, den tatsächlichen Gesundheitszustand in den frühen Fenstern und die Zuverlässigkeit bei schwach abgedeckten Betriebspunkten. Die Referenzgröße und Stichprobengröße wurden gezielt variiert. Die Ergebnisse beziehen sich auf dieselbe Development-Population.

Ergebnisse im Codex-Projektordner `work/b2_healthy_robustness`. Der Ergebnisbericht, die KNN-Grafik, Engine-, Flug- und Makrotabellen sowie Prüfprotokolle und Fold-Vorhersagen liegen dort. Die beiden reproduzierbaren Skripte heißen `robust_healthy_b2_ds05.py` und `report_robust_healthy_b2_ds05.py`.

## 12. Empirische Trennbarkeit und Cross-Target-Fehler

- Auf den ursprünglichen sechs Development-LOEO-Folds und 24.960 HDF5-Zeilen wurden die archivierten A- und R-OOF-Prognosen abgeglichen. Die Targets sind innerhalb aller 390 Stichprobenflüge konstant. Ziel-Pearson beträgt gepoolt 0,520 und je Engine 0,963–0,998. Gepooltes Spearman-ρ ist 0,930. Die starke Zielkopplung innerhalb von Engines fällt mit dem Lebenszyklus zusammen.
- Der Zielraum enthält 398 Efficiency- und 879 Flow-Kontraste zwischen verschiedenen Engines. Bei W-Abgleich mit je Fold trainierter Skalierung, Distanz ≤ 0,35 und mindestens acht eindeutigen Messpunktpaaren in beiden Richtungen bleiben 355 Efficiency- und 689 Flow-Kontraste. Bei zusätzlich ähnlicher relativer Zyklusposition bleiben 24 und 327. Innerhalb von Engines 5–6 fehlt W-gestützter Efficiency-Kontrast bei ähnlichem Flow. R ordnet 659 von 689 Flow-Kontrasten richtig, aber 0 von 26 innerhalb Engines 1–4. Die Trennbarkeit ist empirisch bedingt und stark vom Ziel- und Betriebsbereich abhängig.
- Die Pearson-Korrelation der signierten R-Flugfehler reicht je Engine von −0,833 bis +0,689. In der starken Flow-Teilgruppe bleibt der Flow-Bias positiv. Der Efficiency-Bias hat dort entgegengesetzte Vorzeichen in Engine 5 (−0,00409) und Engine 6 (+0,00419). Nur sieben von 24 Zielraumzellen erfüllen die Abdeckungsgrenze. Aus der Kopplung der Fehler folgt keine kausale Zuordnung zum Modell oder zum Simulator.
- Je Merkmalsvariante A und R wurden zwölf getrennte Random Forests mit historischen Parametern und Seed 42 trainiert. Für R sinken Makro-MAE/RMSE um 5,15/6,92 % für Efficiency und um 5,86/5,27 % für Flow. Efficiency verbessert beide Maße in fünf Folds, der Flugmittel-MAE steigt um 1,79 %. Flow verbessert beide Maße in vier Folds. Engine 5 und 6 tragen den Gesamtgewinn. Bei Engine 2 steigt der Flow-RMSE um 58,82 %. Auch getrennt bleibt die Fehlerkopplung je Engine sichtbar. Trainingsziel-Skalierung und Healthy-Referenzen bleiben foldlokal.
- Forschungsstand: Die empirische Schätzung beider Zielgrößen ist für abgedeckte Betriebs- und Zielbereiche möglich. Beobachtungsdaten entlang der sechs Trajektorien lassen die strukturelle Identifizierbarkeit offen. Ein kontrollierter Simulator- oder Kennfeldversuch müsste getrennte Anregungen und Sensorantworten prüfen. Die offiziellen Testtriebwerke bleiben reserviert.

Bericht, Konfiguration, Ziel- und Fehlertabellen, Fold-Vorhersagen, vier Diagramme und Ausführungshinweise liegen in `work/b2_identifiability`. Alle 1.277 Zielkontraste, 36.355 Messpunktpaare im W-Abgleich und Engine-Metriken wurden überprüft.

## 13. pyCycle-Machbarkeitstest für unabhängige HPC-Kennfeldvariation

- pyCycle 4.4.0 mit OpenMDAO 3.45.2, Python 3.12.14 und NumPy 2.3.5 in einer separaten Codex-Linux-Umgebung eingerichtet. Offizielle Beispiele `simple_turbojet.py` und `mixedflow_turbofan.py` liefen unverändert. Mixed-Flow betreibt einen Nachbrenner. Für den eigentlichen Versuch wurde der nachbrennerfreie High-Bypass-Referenzfall gewählt.
- Die Parameter `s_eff` und `s_Wc` wurden am selben Full-Power-Off-Design-Punkt getrennt variiert. Höhe 35.000 ft, Mach 0,8 und feste T4 von 2.857 °R. Alle neun Rasterfälle und vier symmetrischen Zusatzläufe konvergierten und bestanden die festgelegten Bilanz- und Kennfeldprüfungen. Der Eingriff wirkt an zwei Verbindungen. Das offizielle Modell und der Design-Punkt liefern unveränderte Nominalwerte.
- Für T24, T30, T48, P24, Ps30, Nc und Wf hat der relativ zum Nominalwert normierte Jacobian Rang 2, Kosinusähnlichkeit 0,736 und Konditionszahl 6,36. Bei −1 % der jeweiligen Skalierung weicht die lineare Prognose um 31,65 % bzw. 25,37 % von der simulierten Sensoränderung ab. Das belegt unterschiedliche Antwortprofile für den generischen Punkt, bei zugleich deutlicher lokaler Nichtlinearität. Eine Übertragung auf die DS05-Health-Skalen oder reale Sensorunsicherheiten steht aus.
- P24 und T24 beziehen sich nach Tabelle 5 der N-CMAPSS-Publikation auf den LPC-Austritt. Das Referenzmodell protokolliert die HPC-Eintrittswerte nach dem Übergangskanal separat. Ps30 ist der statische HPC-Austrittsdruck. Gesamtdruck, korrigierter HPC-Massenstrom und Nettoschub dienen als zusätzliche Modellgrößen. Für den Machbarkeitstest wurden ausschließlich pyCycle-Ausgaben verwendet. Die offizielle DS05-Teststichprobe bleibt reserviert.

Bericht, Sensitivitätstabellen, Grafik, Code und fixierte Paketversionen liegen in `work/b2_physics_feasibility`. NASA AGTF30/T-MATS wurde anhand der Dokumentation und der HPC-Blockparameter geprüft. Die Ausführung setzt MATLAB/Simulink und eine kompatible T-MATS-Version voraus.

## 14. Betriebspunktabhängige Trennbarkeit der HPC-Kennfeldfaktoren

### Bestätigte Ergebnisse

- Der nominale pyCycle-HBTF-Punkt bei 35.000 ft, Mach 0,8 und T4 = 2.857 °R sowie der bisherige ±0,5-%-Jacobian wurden reproduziert. Die zentralen Sekanten bei ±0,1 % und ±0,25 % weichen relativ zur Norm der kleinen Sensitivitätsvektoren um höchstens 0,041 % voneinander ab. Engere Solver-Toleranz und entgegengesetzte Startzustände verändern die kleine zentrale Sekante um höchstens 0,000062 %.
- Die einseitigen Steigungen am Referenzpunkt unterscheiden sich bei 0,1 % um 65,15 % für Efficiency und 59,19 % für Flow, bezogen auf die Norm der jeweiligen zentralen Sekante. Beide Variationsrichtungen überschreiten Kennfeldknoten. Das stückweise lineare Kennfeldmodell ist eine plausible Erklärung, ein einzelnes ursächliches Kennfeld ist nicht isoliert. Die zentralen ±0,1-%-Sekanten dienen als fest definierte lokale Vergleichsgrößen.
- Neun Nominalpunkte von bodennah bis Reiseflug und alle zugehörigen ±0,1-%-Sekanten bestanden die festgelegten Bilanz- und Kennfeldprüfungen. Von 54 vorgesehenen Vergleichen mit einzelnen oder kombinierten Absenkungen um 1 % und 3 % waren 53 auswertbar. Der ausgeschlossene −3-%-Efficiency-Fall im tiefen Steigflug überschritt die Toleranz der Hochdruckwellen-Leistungsbilanz.
- Der relativ normierte Sieben-Sensor-Jacobian hat an allen neun Punkten numerischen Rang 2. Die Konditionszahl liegt zwischen 5,62 und 15,28, die Kosinusähnlichkeit zwischen 0,620 und 0,921 und der kleinste Singulärwert zwischen 0,214 und 0,234. In drei Vergleichen mit identischer Höhe und Machzahl verschlechtert sich die Konditionszahl bei niedrigerer T4. Die Skalierung beschreibt relative Sensoränderungen und besitzt keine kalibrierte Messunsicherheitsgewichtung.
- Bei −1 % sinkt Nc für Efficiency in allen neun Fällen um 0,358–0,464 % und steigt für Flow um 0,148–0,185 %. Weglassen von Nc lässt an einzelnen Punkten nur 5,5–14,6 % des jeweiligen kleinsten Singulärwerts übrig. Ps30 und Wf sind häufig sensitiv, reagieren aber bei Einzelabsenkungen oft in dieselbe Richtung. T24 und P24 sind die LPC-Austrittsgrößen. Die Messstelle am HPC-Eintritt nach dem Übergangskanal wird separat protokolliert.
- Bei Stapelung aller neun Punkte für ein gemeinsames Faktorenpaar steigt der pro Wurzel der Punktzahl normierte kleinste Singulärwert auf 0,255, gegenüber höchstens 0,234 an einem Einzelpunkt. Die Konditionszahl beträgt dabei 9,28, gegenüber 5,62 am besten konditionierten Einzelpunkt. Bei kombinierten Absenkungen um 1 % und 3 % beträgt der mediane relative Fehler der zentral linearisierten Sensorantwort rund 7,85 % bzw. 12,48 %.

### Einschränkungen und offene Fragen

- Die Versuche beziehen sich auf das generische High-Bypass-Modell bei vorgegebener T4 und unveränderter Design-Kalibrierung. Die übrigen Betriebspunkte wurden mit dem festen 0,1-%-Schritt auf Richtungsabhängigkeit geprüft. Der vollständige Schrittweitenvergleich betrifft den Referenzpunkt.
- Ein Rang von 2 beschreibt die lokale Modellantwort. Die robuste inverse Schätzung unter Mess- und Randbedingungsunsicherheit, die Übertragbarkeit der Nc-Reaktion und eine Beziehung zwischen den pyCycle-Kennfeldfaktoren und den N-CMAPSS-Health-Modifikatoren bleiben offen. Interne Modellgrößen dienen der physikalischen Interpretation. Für Phase 1 wurden ausschließlich pyCycle-Ausgaben verwendet und keine KI-Modelle trainiert. Die offiziellen DS05-Testtriebwerke bleiben reserviert.

Bericht, Lauf- und Auswertungstabellen, fünf Grafiken, Python-Code und die Anleitung liegen in `work/b2_operating_identifiability`. Der Bericht heißt `OPERATING_IDENTIFIABILITY_REPORT.md`.

## 15. Noise-Aware Identifiability und inverse HPC-Schätzung

### Bestätigte Befunde

- Phase 2 verwendet die neun archivierten Nominal-Jacobians und 53 gültige Degradationsfälle aus der pyCycle-Betriebspunktstudie. Bei hypothetischem, unabhängigem Sensorrauschen von 0,1 % beträgt die theoretische Standardabweichung am Referenzpunkt 0,100 pp für Efficiency und 0,428 pp für Flow. Über die neun Punkte liegt sie bei 0,043–0,101 pp bzw. 0,421–0,465 pp. Bodennah ist Efficiency am präzisesten. Für Flow liefert `REISE_M07_TEIL` den kleinsten Einzelpunktwert. Die einseitigen Marginalwerte am Referenzpunkt sind ähnlich, die gemeinsame Fehlerkorrelation ändert sich jedoch.
- Ohne `Nc` steigt die Flow-Standardabweichung am Referenzpunkt von 0,428 auf 4,010 pp. Bei gleich skaliertem und beim angenommenen heterogenen, korrelierten Rauschen verursacht die `Nc`-Ablation an allen neun Punkten den größten Verlust nach der 95-%-Ellipsenfläche. Bei 1 % hypothetischer `Nc`-Unsicherheit und unverändert 0,1 % für alle übrigen Sensoren trifft dies noch in sechs von neun Fällen zu.
- Bei identischer Messzahl sind Wiederholungen und verschiedene Betriebspunkte getrennt ausgewertet. Unter 0,1 % unabhängigem Sensorrauschen und ohne `Nc` liegt die theoretische Flow-SD bei 0,267 pp mit neun unterschiedlichen Punkten und bei 1,337 pp für neun REF-Wiederholungen. Bei vollständiger Sensorik und zusätzlichem persistentem 0,1-%-Offset steigen die SDs dieser beiden Designs von 0,129/0,143 auf 0,241/0,451 pp. Ein fester, unbeachteter Nc/Ps30-Offset ergibt bei neun REF-Wiederholungen den gleichen theoretischen Flow-Bias von −0,483 pp wie bei einer REF-Messung.
- Die Monte-Carlo-Auswertung umfasst 494 Szenarien mit je 1.000 gepaarten Ziehungen. Bei 0,1 % unabhängigem Sensorrauschen sinkt der mittlere Flow-RMSE mit einseitiger Linearisierung bei gleichen Abnahmegrenzen von 0,409 auf 0,388 pp. Einzelne Fälle verschlechtern sich. Bei 0,01 % Sensorrauschen liegen die empirischen Abdeckungen der nominellen 95-%-Intervalle für die freie zentrale Schätzung bei 42,3 % für Efficiency und 54,3 % für Flow. Ohne Rauschen bleibt ein Approximationsfehler messbar. Verbesserungen durch eine vorab auf Abnahme begrenzte Schätzung stellen kein zusätzliches Sensorsignal dar.
- Der direkte nichtlineare pyCycle-Pilot konvergierte bei drei Wahrheitsfällen an zwei Betriebspunkten, jeweils rauschfrei und mit einer Ziehung bei 0,1 % Rauschen. Alle sechs Fits und 91 direkten Vorwärtsläufe bestanden die vorgesehenen Prüfungen. Der größte rauschfreie Schätzfehler lag unter 0,0005 pp. Bei Rauschen bessert sich der gemeinsame starke Degradationsfall am Referenzpunkt, während die beiden Pilot-Einzelvariationen beim Flow schlechter als mit der einseitigen Schätzung abschneiden.

### Grenzen und offene Fragen

- Die Kovarianzen und Offsets sind hypothetisch, die Betriebsrandbedingungen sind bekannt und die pyCycle-Faktoren in Mehrpunkt-Schätzungen konstant. Die beobachteten Grenzen der linearen Näherung sprechen für eine gezielte Vertiefung der nichtlinearen Schätzung. Der kleine direkte Pilot erlaubt noch keine belastbare Schätzung der Fehlerverteilung oder Optimierungsrobustheit. Bei späterer Interpolation sind zusätzliche unabhängige pyCycle-Läufe erforderlich.
- Eine Kalibrierung auf reale Sensorunsicherheit und eine Zuordnung zu den DS05-Health-Modifikatoren fehlen. Phase 2 verwendet ausschließlich pyCycle-Ausgaben. Die offiziellen DS05-Testtriebwerke bleiben reserviert.

Bericht, Laufkonfiguration, CSV-Tabellen, Monte-Carlo-Rohschätzungen, fünf Grafiken, Vergleichsskripte und Ausführungsanleitung liegen in `work/b2_noise_identifiability`. Der Bericht heißt `NOISE_IDENTIFIABILITY_REPORT.md`.

## 16. Nichtlineare inverse HPC-Schätzung und Mehrpunktprüfung

### Bestätigte Befunde

- Alle sechs direkten Phase-2-Fits wurden mit identischen Beobachtungen, Kovarianzen und Boxgrenzen reproduziert. Die maximale Faktorabweichung beträgt 0,000034 pp. Zwei von drei alternativen Starts konvergierten. Ein Start erreichte trotz kleinen Residuumwerts das Evaluationslimit.
- An REF, BODEN und REISE_M07 bestanden alle 75 Rasterknoten und 24 separat simulierten Prüfpunkte die Physikprüfung. Bei hypothetischem 0,1-%- und 0,5-%-Sensorrauschen sind die gewählten Einzelpunkt-Interpolatoren an allen drei Punkten geeignet. Bei 0,01 % gilt das nur für BODEN. Ungeeignete Vergleiche sind als explorativ markiert.
- In den 175 Szenarien mit je 1.000 gepaarten Ziehungen und 49 rauschfreien Fällen unterscheiden die Tabellen Messrauschen, Approximation und Boxvorannahme. Bei 0,1 % Sensorrauschen sinkt der mittlere Einzelpunkt-MAE von der einseitigen Schätzung zu D von 0,098 auf 0,047 pp für Efficiency und von 0,370 auf 0,246 pp für Flow. Einzelne Fälle verschlechtern sich. Rauschfrei sinkt der mittlere Flow-MAE von 0,234 auf 0,015 pp.
- Bei gleicher Messzahl und gleichem Interpolator sinkt der nichtlineare Flow-MAE ohne Nc bei unabhängigem 0,1-%-Rauschen von 0,808 pp bei drei Referenzwiederholungen auf 0,313 pp bei drei unterschiedlichen Betriebspunkten. Mit persistentem Offset sinkt er von 1,008 auf 0,334 pp. Mit vollständiger Sensorik und unabhängigem Rauschen steigt er beim gleichen Interpolator leicht von 0,138 auf 0,150 pp. Der Mehrpunktvorteil hängt von Sensorverfügbarkeit und Fehlerstruktur ab.
- 12 von 12 zusätzlichen direkten Fits konvergierten. Die direkten Schätzungen sind eine kleine gepaarte Pilotstudie. Die vorab festgelegten Physikprüfungen wurden auch bei numerischen Schwierigkeiten beibehalten. Die Rohprotokolle enthalten alle 136 direkten Vorwärtsaufrufe und 4 verworfene Aufrufe in diesem Pilot.

### Folgerung für B2

- Die Verbindung von pyCycle und DS05 ist eine wissenschaftlich sinnvolle Arbeitshypothese. Betriebspunktauswahl und Mehrpunktdiagnostik sind in der Gas-Path-Analysis etabliert. Der mögliche eigenständige Beitrag liegt im überprüfbaren Transfer in die DS05-Healthy-Reference-Pipeline bei gleicher Messzahl, Bewertung beider Zielgrößen und triebwerksweiser Validierung. Die Relevanz bei fehlendem oder gestörtem Nc und bei persistenten Offsets ist dabei gezielt zu prüfen.
- Reale Sensorunsicherheiten, unsichere Betriebsgrößen und eine kalibrierte Zuordnung zwischen pyCycle-Kennfeldfaktoren und DS05-Health-Modifikatoren bleiben offen. In Phase 3 wurden keine DS05-Daten verwendet. Die offiziellen DS05-Testtriebwerke bleiben reserviert.

Bericht, Lauf- und Validierungstabellen, gepaarte Schätzungen, Grafikdateien, Code und Ausführungsanleitung liegen in `work/b2_nonlinear_inverse`. Der Bericht heißt `NONLINEAR_INVERSE_REPORT.md`.

## 17. Transfer der pyCycle-Hypothesen auf DS05

- Das historische R-Modell wurde in sechs Development-LOEO-Folds neu trainiert. Alle 24.960 Vorhersagen stimmen mit dem Archiv bis auf höchstens 2,78 × 10⁻¹⁷ in Modifikatoreinheiten überein. Die beiden HPC-Zielwerte sind in allen 3.676.706 Originalzeilen der 390 ausgewählten Flüge jeweils innerhalb eines Flugs exakt konstant.
- Auf Flugmitteln aller 64 Punkte betragen die Makro-MAE 0,053 pp für Efficiency und 0,157 pp für Flow. Das neu trainierte Modell ohne Nc erreicht 0,083 bzw. 0,382 pp. Der starke Flow-Effekt und die stärkere Flow-Anfälligkeit sind qualitativ mit pyCycle vereinbar. Ps30- und Wf-Einzelablationen verändern die DS05-Fehler in der vollständigen Sensorgruppe kaum.
- Die foldlokale empirische Informationsdiagnostik verwendet 512 W-Nachbarn, lokale Engine- und W-Effekte, Ridge-Kontrollen und Neuberechnung der Trainingsresiduen für jede Engine-Auslasskontrolle. Mit vollständiger Sensorik erfüllen 66,7 % der einzelnen Messpunkte die vorab gesetzten Kriterien, ohne Nc 43,0 %. Für Budget acht gelingt die Auswahl in 390 bzw. 384 Flügen ohne Proxy-Fallback. Merkmalsabdeckung und unabhängige Zielvariation sind verschiedene Bedingungen.
- Bei Budget acht und vollständiger Sensorik erreicht S5 einen Flow-MAE von 0,132 pp, S3 0,169 pp und S4 0,135 pp. Der Zusatzgewinn gegenüber guter Healthy-Reference-Abdeckung ist klein. Ohne Nc liegen S5 und S3 bei 0,370 bzw. 0,382 pp. Bei 0,5 % persistentem hypothetischem Nc-Offset ist S5 gegenüber S3 schwächer. Reine Betriebsdiversität und eine verstärkte Kompensation fehlender Sensoren werden in DS05 nicht allgemein bestätigt.
- Starker Flow ≤ −0,04 umfasst zehn Flüge. Mit vollständigen Sensoren und Budget acht senkt S5 den Flow-MAE von 1,182 pp in S0 auf 0,686 pp, erhöht aber den zugehörigen Efficiency-MAE von 0,408 auf 0,514 pp. Der exakte historische Kontrasttest ergibt wieder 659/689 richtige Flow-Richtungen insgesamt und 0/26 in Engines 1–4. S5 erreicht auf den gleichen 26 Flugpaaren mit selektierten Flugmitteln nur 1/26.
- Nächste Forschungsentscheidung ist ein begrenzter Test der informationsbasierten Auswahl gegen gleich große Zufalls-, Zeit- und Abdeckungsbaselines. Die Evidenz für eine komplexe neue Multi-Point-Architektur oder strukturelle Identifizierbarkeit reicht noch nicht. Die DS05-Health-Skalen wurden nicht mit pyCycle-Faktoren gleichgesetzt. TRA wurde nicht als T4 behandelt. Die offiziellen DS05-Testdaten bleiben reserviert.

Bericht, Ergebnisse, Selektionslisten, Diagnostik, Grafiken und Code liegen in `work/b2_ds05_multipoint_transfer`. Der Bericht heißt `DS05_MULTIPOINT_TRANSFER_REPORT.md`.

## 18. DS05-Fehlermechanismen und Machbarkeit eines gemeinsamen Vorwärtsmodells

### Bestätigte Befunde

- Bei voller Sensorik und Budget acht beträgt der gepaarte Flow-Makro-Unterschied S5 minus S4 −0,00302 pp. Engine 5 trägt −0,00532 pp zum Makro-Wert bei. Ohne sie läge der rein diagnostisch neu aggregierte Unterschied bei +0,00276 pp. Bei den zehn stark degradierten Flügen sinkt der mittlere Flow-Fehler um 0,216 pp. Bei den übrigen 380 Flügen steigt er um 0,00260 pp, ebenso in der Gruppe mit mehrheitlich lokal abgedecktem W und Zielpaar.
- Die 26 historischen Flow-Kontraste und alle 816 ursprünglichen Matching-Verknüpfungen bleiben unverändert. Getrennte R-Folds liefern 0/26 korrekte Richtungen, das reduzierte Modell ohne Nc 14/26. In 22/26 Paaren zeigt das Nc-Residual bereits die aus pyCycle erwartete Richtung. Ein gemeinsamer Forest pro Paarung, trainiert auf den vier anderen Engines, erreicht mit gemeinsamer Referenz 21/26 und bei Verwendung der ursprünglichen getrennten Referenzen 20/26. Das spricht für Unterschiede im Mapping bzw. der Fold-Kalibrierung, isoliert diese wegen der geänderten Trainingspopulation jedoch nicht. Zusätzlich fehlt besonders bei den gematchten Engine-1-Endpunkten gemeinsame lokale Zielabdeckung trotz guter Healthy-W-Abdeckung.
- Frühe Nc-Residuen hängen von Engine, Betriebsbereich, Referenzpartner und Referenzfenster ab. Bei zehn Referenzzyklen reichen die frühen Engine-Mittel von −12,84 bis +5,00 rpm. Der Zusammenhang mit späterem Flow-Bias ist bei sechs Engines positiv und auslasssensitiv. Kein früher eigener Offset wurde für Zero-Shot-Vorhersagen geschätzt.
- Das feste globale Ridge-Vorwärtsmodell mit W×Health-Interaktionen liegt mit beiden Zielen bei äußerer LOEO im Sensor-RMSE 0,774 gegenüber 0,816 mit W allein. In 30 strikt verschachtelten Engine-Auslasskontrollen ist der mittlere gemeinsame Vorwärtsfehler 0,777 gegenüber 0,755 mit Efficiency allein. Einzelne Kanäle, besonders Nc, profitieren von beiden Zielen. Die lokalen W-/Zielpaarbereiche decken 76,7 % der Stichprobe ab. Die globalen Antwortspalten sind in 90,0 % der Punkte stabil nach Engine-Auslassung, ohne Nc in 60,6 %. Bei Engine 6 sind es 52,4 % und 14,3 %. Rang zwei allein ist kein Nachweis der praktischen Trennbarkeit.

### Entscheidung

- Ein kleiner, supportbegrenzter Joint-Inverse-Pilot ist sinnvoll. Er sollte gegen feste R-Flugmittel und eine einfache Fold-Kalibrierungskontrolle vergleichen, Fehlschläge und ungestützte Fälle über alle sechs Engines offenlegen und die Schätzung ohne Nc getrennt ausweisen. Die äußeren wahren Health-Werte dienten in Phase 4.1 nur zur Vorwärts- und Abdeckungsdiagnose. Es wurde noch keine inverse Anwendung durchgeführt.
- Offen bleiben gemeinsame Kalibrierung über unbekannte Engines, frühe Degradation versus Referenzoffset, Transportfähigkeit der zweiten Sensitivitätsrichtung und die wissenschaftliche Neuheit des methodischen Transfers. Die offiziellen DS05-Testdaten bleiben reserviert.

Bericht, Paar- und Engine-Analysen, Referenzdiagnostik, Vorwärtsbewertung, Grafiken und Ausführungsanleitung liegen in `work/b2_failure_mechanisms`. Der Bericht heißt `FAILURE_MECHANISMS_REPORT.md`.


## 19. DS05-Pilot zur gemeinsamen inversen HPC-Schätzung

### Bestätigte Befunde

- Phase 4.2 verwendet dieselben 390 archivierten Development-Flüge und sechs äußeren LOEO-Folds. Acht Messpunkte entsprechen archiviertem S4, 64 dem vollständigen Kandidatensatz. Die Phase-4.1-Ridge-Antwort mit W×Health-Interaktionen wurde affin in beiden Health-Größen invertiert. Die Schrumpfung der Sensorkovarianz beträgt 15 % in Richtung Diagonale. Fehlerkovarianzen und die affine R-Kalibrierung J4 stammen strikt aus inneren Engine-Auslassungen. Bekannte äußere Zielwerte werden nach der Prognose für die Evaluation verknüpft.
- Bei voller ungestörter Sensorik fallen die Makro-MAE bei acht Punkten von 0,0473/0,1354 pp (Efficiency/Flow, J1) auf 0,0284/0,0625 pp (J2 mit Kovarianz, −40,0 %/−53,8 %). Bei 64 Punkten fallen sie von 0,0528/0,1567 pp auf 0,0283/0,0610 pp. Mit acht Punkten gewinnt Efficiency in fünf und Flow in vier Engines. Flow verschlechtert sich in Engines 2 und 3 bei beiden Budgets. Die rein diagnostische Aggregation von Engines 1–4 zeigt weiterhin einen MAE-Gewinn in beiden Zielen. Die diagonale Inversion ist schlechter als R. J4 senkt nur den Flow-MAE bei 64 Punkten und erhöht dort den Flow-RMSE.
- Unter den zehn stark flow-degradierten Flügen sinkt der gepoolte Flow-MAE bei acht Punkten von 0,893 auf 0,447 pp. Die drei stark negativen Engine-5-Flüge außerhalb der marginalen Trainingsgrenze erfahren Sättigung. Bei Engine 5 Zyklus 100 beträgt der mathematische Mindestfehler durch die Box 1,748 pp. J3 mit lokalem Zielhüllenschnitt und Dichteprüfung verschlechtert bei acht Punkten den Flow-MAE auf 0,1904 pp und akzeptiert 375/390 Flüge. Auf denselben akzeptierten Flügen liegt der Flow-MAE für J3 bei 0,174 pp, für das direkte R bei 0,117 pp und für J2 bei 0,057 pp. J3 akzeptiert auch einzelne stark verzerrte Schätzungen, insbesondere am Ende von Engine 6.
- Die 26 schwierigen historischen Paare behalten ihre 816 Zeilenverknüpfungen. Mit voller Sensorik ordnet J2 die Flow-Richtung in 26/26 richtig. R erreicht 0/26 mit getrennten und 21/26 mit gemeinsamem Leave-Two-Engines-Out-Forest. Auch unter identischer gemeinsamer Trainingspopulation sinkt der Flow-Kontrastfehler von 0,663 auf 0,077 pp. Unter den 689 archivierten Flow-Paaren mit S4-Flugmitteln sinkt der Ankerfehler der Efficiency von 0,190 auf 0,052 pp. Die Paare sind abhängig und vorselektiert. Bei den 26 schwierigen historischen Paaren ohne Nc ordnet J2 nur 10/26 gegenüber 14/26 mit dem reduzierten R.
- Bei acht Punkten steigt der Flow-MAE ohne Nc von 0,373 pp mit R auf 0,505 pp mit J2. Bei hypothetischem flugpersistentem Nc-Offset von 0,1 % relativer SD steigt er von 0,181 auf 0,278 pp, bei 0,5 % von 0,418 auf 1,084 pp. J2 verliert bei beiden Budgets und beiden Offsetstärken in allen sechs archivierten Ziehungen bei beiden Zielgrößen. Sensorrekonstruktionsfehler sind nur mäßig mit den Parameterfehlern assoziiert. Ein kleiner gewichteter Sensorfehler genügt nicht zur Freigabe einer Einzelschätzung.

### Entscheidung und offene Fragen

- J2 mit geschrumpfter Sensorkovarianz ist eine einfache Referenz für vollständige und hinreichend kalibrierte Sensorik. Die getestete lokale Supportregel und eine komplexe hybride Architektur werden auf dieser Grundlage vorerst zurückgestellt. Offen sind eine verlässliche Offsetbehandlung, eine Qualitätsentscheidung auf neuen Triebwerken sowie die Unabhängigkeit von dieser einzelnen simulierten Development-Population. Eine Eingrenzung oder Auswahl für unabhängige Validierung müsste vor Öffnung der offiziellen DS05-Testdaten festgelegt werden.
- Ergebnisbericht, Vorhersagen, Fehler-, Support- und Kontrasttabellen, fünf Grafiken, Code und Ausführungsanleitung liegen in `work/b2_joint_inverse_pilot`. Der Bericht heißt `JOINT_INVERSE_PILOT_REPORT.md`. Geprüft wurden 10.920 archivierte direkte Flugprognosen, 2.493 exakte Rückfälle, 46 innere Aufteilungen, sämtliche 816 Matching-Verknüpfungen und 54 beschränkte Fits mit einem unabhängigen numerischen Solver. Die offiziellen DS05-Testdaten blieben reserviert.


## 20. Mathematische Trennbarkeit und unbekannter Nc-Offset

Forschungsrichtung B ist für die weitere Arbeit gewählt. Die geplanten Meilensteine sind die Proposal-Verteidigung Anfang März 2027 und die Einreichung Ende Mai 2027.

### Bestätigte Befunde

- Ein konstanter relativer Nc-Offset wirkt auf die absolute Drehzahl: Die zusätzliche Residualkomponente ist $b e_c e_c^T[s^{\mathrm{ref}}+f(W,\theta)]$. Die exakte Form wurde vor der Linearisierung abgeleitet. Bei der affinen Ridge-Antwort enthält sie einen bilinearen Offset×Health-Term. Die freie lokale Projektion, die Schur-Komplement-Information und die Minimum-Varianz-Indikatoren wurden algebraisch und numerisch abgeglichen. In 15.154 DS05-Fällen mit inaktiver Health-Box stimmten Indikator und linear profilierter Schätzer bis auf Rundung überein.
- In pyCycle ist ein freier Offset bei nur einem Betriebspunkt lokal äquivalent zum Informationsstand ohne Nc. Bei 0,1 % angenommener unabhängiger Sensor-SD beträgt die lokale Flow-SD mit Offsetfreiheitsgrad 4,010 pp am REF-Punkt, 1,337 pp für neun REF-Wiederholungen und 0,265 pp für neun unterschiedliche Betriebspunkte. Die Kontrollrechnungen mit 53 älteren und 24 separat simulierten nichtlinearen Fällen zeigen deutliche Verstärkung von Modellabweichungen. Der rauschfreie zentrale Offsetprojektor erreicht für 1-%- und 3-%-Faktoränderungen Flow-MAE von 2,579 und 17,229 pp. Die pyCycle- und DS05-Skalen bleiben getrennt.
- Bei DS05 bleibt das erweiterte Design für volle Sensorik über alle bewerteten Flüge numerisch von Rang drei. Mit acht S4-Punkten und korrelierter Arbeitskovarianz verbleiben im Median nur 1,7 % der schwächsten Health-Information. Die mediane Konditionszahl steigt von 1,38 auf 10,99. Lokale Flow-SD 0,222 → 1,713 pp. Die Soll-Entkopplung auf dem eigenen Design schützt nicht vor Kreuzsensitivität bei anderer Engine-Zusammensetzung. Bei den 26 schwierigen historischen W-Zeilenpaaren erreicht J2 26 richtige Flow-Richtungen und die freie inverse Schätzung 10.
- Dieselben 390 Development-Flüge und sechs äußeren LOEO-Folds wurden bei identischen S4-/64-Messpunkten verglichen. Das historische R und J2 wurden bis auf Rundung reproduziert. Bei acht Punkten ohne Offset erreicht J2 0,028/0,062 pp Makro-MAE für Efficiency/Flow, die freie Inversion 0,098/0,497 pp. Bei 0,5 % relativer Nc-Offset-SD erreicht die freie Inversion 0,497 pp Flow gegenüber 1,084 pp (J2), 0,418 pp (R) und 0,373 pp (R ohne Nc). Die geschrumpfte Offsetvariante erreicht 0,981 pp. Die zusätzliche Offset-SD wurde in fünf vorgegebenen Stärken mit denselben sechs Ziehungen verglichen. Die wahre Störung floss nur in die Auswertung ein. Die 531.960 Flugprognosen waren endlich. Die freie Variante liegt bei acht sauberen Punkten in 62,1 % der Fälle an einer Health-Grenze.
- Die Herleitungen liefern lokale Aussagen und modellbasierte Standardabweichungen. Sie belegen weder globale Identifizierbarkeit noch real kalibrierte Konfidenzintervalle. Die DS05-Antwort ist empirisch und die beschränkte Suche stellt kein mathematisches globales Optimumszertifikat dar. Die offiziellen DS05-Testdaten bleiben reserviert.

### Entscheidung für Phase 5.2

- Ein kleiner strukturierter Vorwärtsmodell-Pilot mit zwei W-abhängigen Köpfen für Baseline und Health-Sensitivitäten ist prüfbar. Die exakte relative Offsetgleichung bleibt analytisch außerhalb des Netzes. Priorität haben unabhängige Kalibrierung, stabile Ableitungen und eine vorab definierte Rückfallregel auf die robusten R-Baselines. Erzwungene Orthogonalität oder starke Unabhängigkeitsstrafen ersetzen keine Messinformation. Die Methode muss an denselben Messpunkten in sauberen und gestörten Szenarien einen zusätzlichen Nutzen zeigen. Wissenschaftliche Neuheit erfordert eine vertiefte Literaturprüfung und unabhängige Validierung.
- Mathematische Herleitung, Berichte, vollständige Tabellen, Abbildungen und Code liegen in `work/b2_mathematical_framework`. Die Herleitung ist in `MATHEMATICAL_DERIVATIONS.tex` und `MATHEMATICAL_FRAMEWORK.md` auf Englisch dokumentiert.

## 21. Strukturierter neuronaler Vorwärtsmodell-Pilot

### Bestätigte Befunde

- Ein Netzwerk mit zwei 16er-Tanh-Schichten, 14 Baseline-Ausgängen und einer 14×2-Health-Antwort wurde auf denselben 390 DS05-Development-Flügen mit sechs äußeren LOEO-Folds und identischen S4-/64-Messpunkten geprüft. Die exakte Nc-Verstärkung bleibt außerhalb des Netzes. Die 30 inneren Prüfungen nutzten je vier Trainings-Engines für Modell, Skalierung und diagnostische Kovarianz. Alle zwölf vorab festgelegten Gates bestanden. Der kleinste Anteil stabiler Richtungen vor Offsetprojektion betrug 80,6 %. Bei acht Punkten fiel der gepoolte innere Anteil nach Offsetprojektion von 93,5 % auf 81,4 %, gegenüber 97,8 % und 91,9 % für Ridge.
- Der saubere achtpunktige Makro-Sensor-RMSE sank von 0,460 auf 0,451. Mit derselben Kovarianzgewichtung wie in der Inversion stieg er von 0,257 auf 0,286. Der saubere achtpunktige inverse Makro-MAE stieg gegenüber J2 von 0,028/0,062 auf 0,034/0,077 pp (Efficiency/Flow). Die Flow-MAE stiegen in allen sechs Engines. Auf zehn stark flow-degradierten Flügen verbesserte sich der gepoolte Vorwärts-RMSE von 1,222 auf 0,892, während der Flow-MAE von 0,447 auf 0,591 pp stieg.
- Bei 0,5 % persistenter relativer Nc-Offset-SD und acht Punkten lag der Flow-MAE der freien neuronalen Inversion bei 0,499 pp gegenüber 0,497 pp für freie Ridge-Inversion. Die neuronale Offset-Schätzung erreichte eine Korrelation von 0,931 mit dem injizierten Gain und 0,107 pp Gain-MAE. R ohne Nc lieferte den kleineren Flow-MAE von 0,373 pp. Auf 689 sauberen Flow-Kontrasten gewann J2 689 richtige Richtungen, das neuronale Modell mit Null-Offset 686 und mit freiem Offset 407. Die 26 schwierigen Flugpaare behielten 26 richtige Richtungen für beide Null-Offset-Modelle.
- Die feste Rückfallregel nutzte ausschließlich den geschätzten freien Ridge-Gain mit einer Schwelle von 0,2 %. Sie schaltete bei acht Punkten auf 15,4 % der sauberen und 69,7 % der am stärksten gestörten Fälle um. Der neuronale Flow-MAE fiel bei 0,5 % von 1,068 auf 0,426 pp, stieg aber ohne Störung von 0,077 auf 0,254 pp. Alle zehn sauberen stark degradierten Fälle wurden umgeschaltet.
- Die Prüfung bestätigte 780 Messpunktauswahlen, 30 innere Splits, 2.400 historische Kennzahlen und 39.000 Rückfallentscheidungen. Die Prüfung per alternativem numerischen Solver umfasste 48 Profilierungen auf ausgewählten Flügen. Alle 195.000 Vorhersagen waren endlich. Die offiziellen DS05-Testdaten blieben reserviert.

### Entscheidung

**No-go für die Ablösung der etablierten Schätzer durch dieses Netz.** Die Verbesserung des durchschnittlichen Sensorfits führte unter gleichen Punktbudgets zu keinem konsistenten Health-Vorteil. J2 bleibt die Referenz bei ausreichend kalibrierter Sensorik, die beiden Forests die Robustheitsvergleiche. Eine unabhängige Nc-Kalibrierung oder Messinformation für die schwache Richtung hat Vorrang. Die lokalen Diagnosen belegen keine strukturelle Identifizierbarkeit. DS05-Simulatormodifikatoren und pyCycle-Kennfeldfaktoren behalten getrennte Skalen.

Bericht, Konfiguration, Code, Kennzahlen und Abbildungen liegen in work/b2_structured_forward_pilot. Der Bericht heißt STRUCTURED_FORWARD_PILOT_REPORT.md.

## 22. Phase 5.2a – Thermodynamische Zustände und physikalische Sensitivitäten

### Bestätigte Befunde

- Alle 24.960 Originalzeilen und die 3.120 historischen S4-Punkte wurden innerhalb der festen 390 DS05-Development-Flüge und sechs äußeren LOEO-Folds geprüft. Die Datei enthält Namen und Reihenfolge, die Datensatzpublikation liefert Einheiten und Stationen. P30 und W25 existieren als virtuelle Größen. Ps30 misst den statischen Druck. T24/P24 stammen vom LPC-Austritt und dienen als Näherung für Station 25. Die sieben Zustandsproxies sind mit SI-Einheiten, Energie- und Wellenbilanzen, Isentropen, Kennfeldkorrekturen und dokumentierter Sensitivität gegenüber Stations-, Stoffwert- und Zapfluftannahmen beschrieben. Der W-bereinigte Effizienzproxy korreliert innerhalb der sechs Engine-Trajektorien im Median mit beiden Zielgrößen (Spearman 0,972 bzw. 0,953). Das ist keine kausale Trennung. Das RWTH-Skript und der Gleichungskatalog waren im Arbeitskontext nicht verfügbar.
- Vier neue gültige pyCycle-Kontrollen am T4-geführten REF-Punkt supplementieren die neun archivierten Betriebspunkte. Isoliert −1 % Effizienzfaktor ergibt −0,402 % Nc, −1 % Kapazitätsfaktor +0,157 % Nc, beide zusammen −0,240 %. HPT- und HPC-Leistung sinken in beiden Einzelfällen, bei Gegenzeichen in den Drehzahländerungen aufgrund unterschiedlicher Anpassung von Drehmoment, Druckverhältnis und Kartenkoordinaten. Die Kettenregel reproduziert Definitionsableitungen des Auslassgesamtdrucks und des korrigierten Massenstroms bis auf Rundung; der mediane relative Ableitungsfehler der HPC-Leistung liegt bei 0,63 %, der von T30 bei 11,82 %. DS05-Modifikatoren und pyCycle-Kennfeldfaktoren behalten getrennte Definitionen.
- Auf DS05 ist die rein über virtuelle Zustände vermittelte Vorwärtsantwort schlechter als der direkte Fit (0,520 gegenüber 0,452 mittlerer standardisierter Sensor-RMSE für S4). Eine gemeinsame Antwort mit explizitem Health-Anteil erreicht 0,443. Die empirischen Teilpfade sind durch korrelierte Simulatorzustände und Trajektorien begrenzt. Aus den Messsignalen rekonstruierte Zustände können eine Repräsentation unterstützen und bringen keine neue unabhängige Messinformation.
- Bei acht Punkten hebt die volle Oracle-Erweiterung den medianen schwächsten Eigenwert bei freiem Nc-Offset um 24,3 %. Der Anteil an der jeweiligen Information mit bekanntem Offset bleibt bei 1,70–1,88 %. Bei 0,5 % persistenter Gain-SD sinkt Flow-MAE von 0,497 auf 0,471 pp (−5,1 %). Ohne Nc sinkt er von 0,505 auf 0,479 pp. Der historische Forest ohne Nc erreicht 0,373 pp. Bei sauberer Nc-Messung mit festem Offset steigt der Flow-MAE von 0,0625 auf 0,0661 pp. Auf stark degradierten Flügen hilft die volle Erweiterung Engine 5 und verschlechtert Engine 6. Die offizielle DS05-Teststichprobe blieb unangetastet.
- A reproduziert je 10.140 archivierte Schätzungen von J2, J2 ohne Nc und exakter freier Inversion. Alle 152.100 Health-Vorhersagen sind endlich. 1.080 Engine-Kennzahlzeilen, 3.900 invariante Ohne-Nc-Fälle und 60 unabhängig gelöste Profilfälle wurden geprüft.

### Entscheidung und offene Fragen

- Ein kleiner Phase-5.2b-Pilot kann P30 und W25 überwacht aus real verfügbaren Signalen rekonstruieren und mit foldlokaler, mehrpunktiger Inversion prüfen. Rekonstruierte Zustände werden unter Berücksichtigung ihrer Abhängigkeit von den Ausgangsmessungen bewertet und echte virtuelle Signale dürfen in der äußeren Inferenz ausschließlich im gekennzeichneten Oracle erscheinen. Etablierte Schätzer bleiben Referenzen. Die geringe Oracle-Verbesserung und die systematischen Schwächen für stark degradiertes Flow begrenzen die Erwartung. Ein Neuheitsanspruch und unabhängige Validierung bleiben offen.
- Rahmen, LaTeX/PDF, Sensor-/Stationskarte, Oracle-Bericht, Sensitivitätsbericht, Entscheidung für 5.2b, Konfiguration, Ausführungsanleitung, reproduzierbarer Code, Tabellen und Abbildungen liegen in [work/b2_thermodynamic_framework](work/b2_thermodynamic_framework/AUSFUEHRUNG.md).

## 23. Phase 5.2b – Rekonstruktion physikalischer HPC-Zustände ohne Nc

- Ridge und ein fest konfiguriertes Netz mit zwei 16er-Tanh-Schichten (Seed 42) rekonstruieren P30 und W25 aus vier Betriebsgrößen und 13 gemessenen Healthy-Reference-Residuals. Schätzung und Kalibrierung folgen denselben sechs LOEO-Folds und 390 historischen Flügen mit identischen S4-/64-Punktbudgets. Die virtuellen Werte der äußeren Engine sind in diesen Varianten während Fit und Inferenz ausgeblendet. Die gewichtete Inversion berücksichtigt den lokalen Eingangsjacobian und die verbleibende Kovarianz mit gemessenen OOF-Fehlern. Erzeugte Zustände gehen als Regularisierung in die Inversion ein.
- Ridge rekonstruiert P30 und W25 genauer als das MLP, unterschreitet aber in allen sechs Folds die Mindestschwelle für eine stabile bedingte Kovarianz. Es liefert daher keine Health-Schätzungen. Das MLP verbessert den Flow-MAE gegenüber J2 ohne Nc bei acht Punkten von 0,505 auf 0,471 pp und bei 64 von 0,477 auf 0,369 pp. Der Forest ohne Nc erreicht 0,373 bzw. 0,382 pp. Bei 64 gewinnt das MLP gegen den Forest nur in Engine 1 und 5. Bei acht Punkten gewinnt es nur in Engine 1. Bei 64 sinkt der Flow-RMSE gegenüber dem Forest von 0,848 auf 0,714 pp, während der Flow-Bias von +0,044 auf +0,213 pp steigt.
- Auf 26 schwierigen historischen Flow-Flugpaaren mit acht Punkten trifft das MLP 16 Richtungen gegenüber 15 beim Forest. Der Fehler der Flow-Differenz ist mit 0,811 gegenüber 0,710 pp höher. Bei starker Flow-Degradation und 64 Punkten verbessert sich Engine 5 gegenüber dem Forest, Engine 6 bleibt knapp schlechter. Je 780 J2- und Oracle-Vorhersagen wurden reproduziert. Das Audit überprüfte 120 Kovarianzaufteilungen sowie 72 Inversionen mit einem unabhängigen Solver. Die offiziellen DS05-Testdaten bleiben reserviert.
- **No-go für die Ablösung des Forest ohne Nc.** Die Verbesserung des bisherigen inversen Schätzers reicht nicht für einen robusten Vorteil über beide Messpunktbudgets und die sechs Engines. Der Pilot liefert keine zusätzliche unabhängige Messinformation. Die Bewertung unter einem eigenständigen Nc-freien Selektor und auf einer unabhängigen Triebwerkspopulation bleibt offen. Bericht, Konfiguration, Ausführungsanleitung, Grafik und Tabellen liegen in [work/b2_state_reconstruction_pilot](work/b2_state_reconstruction_pilot/PHASE52B_REPORT.md).

## 24. Phase 5.3a – Physikalisch hergeleitete HPC-Sensitivität und gekoppeltes Gleichgewicht

- Die totale Leistungsableitung trennt direkte Effizienz-/Kapazitätsskalierung bei festem Kennfeldzustand von Änderungen von korrigierter Drehzahl, Rline, Eintrittsdruck und Eintrittstemperatur. In einer zweiten Koordinatenwahl wurden neun explizite HBTF-Matching-Residuen instrumentiert. Dazu gehören T4, beide Düsenflächen, beide Wellen und die Drehzahl- und Durchsatzabgleiche beider Turbinen. Die Trennung in direkte und vermittelte Terme hängt von diesen festgehaltenen Koordinaten ab. Die vollständige interne CEA-Zustandsliste wurde nicht rekonstruiert. Die vom Auftrag genannten RWTH-GTM-Bezüge konnten mangels Originaldatei nicht direkt geprüft werden.
- Alle 44 neuen geschlossenen pyCycle-Perturbationen waren gültig. An acht der neun nominalen Punkte stimmt die Summe aus direkter und indirekter Sensorantwort mit der geschlossenen automatischen Ableitung bis zu einem relativen Normabstand von 1,27×10⁻⁹ überein. REISE_M07 konnte nominal und bei Faktoren 0,985 nur geschlossen analytisch und per Finite-Differenzen geprüft werden. Die offene Faktorisierung blieb dort singulär. Am BODEN-Punkt wurden 494 offene numerische Einzelvergleiche ausgewertet. Am REF-Kennfeldknoten unterscheiden sich die automatische und die zentrale Antwort für kleine Schritte um rund 32,7 % bzw. 28,9 % (Effizienz/Kapazität).
- Die Nc-Gegenzeichen treten bei allen neun nominalen HBTF-Punkten und auf beiden Perturbationsseiten auf. Am REF-Punkt ergibt das HP-Schur-Komplement +5.792 rpm pro Einheit des Effizienzfaktors und −2.326 rpm pro Einheit des Kapazitätsfaktors. Die isolierten −1-%-Versuche ergeben −0,402 % und +0,157 % Nc. Ein großer direkter Kapazitätsbeitrag zur Wellenbilanz wird durch die übrigen Abgleiche weitgehend kompensiert. Das beschreibt das stationäre HBTF-Gleichgewicht, keine dynamische Stabilität oder kausale Zerlegung von DS05-Verläufen.
- Bei 0,1 % unabhängiger angenommener Sensor-SD steigt die lokale Flow-SD am einzelnen REF-Punkt bei unbekanntem Nc-Gain von 0,428 auf 4,010 Faktor-Prozentpunkte. Neun unterschiedliche Betriebspunkte erreichen mit freiem Gain 0,265 pp, neun REF-Wiederholungen 1,337 pp. Das sind formale pyCycle-Informationswerte unter Arbeitsannahmen. Die DS05-Health-Skalen bleiben davon getrennt. Es wurden weder DS05-Testdaten geöffnet noch neuronale Modelle trainiert.
- **Bedingtes Go für 5.3b.** Die Herleitung motiviert eine bias- und modellstabile Messpunktauswahl mit einer foldlokal geschätzten DS05-Antwort. Die vorgeschlagenen Kontrollen verwenden identische Budgets und Inversion. Ein rein theoretischer Informationsgewinn genügt nicht. Bericht, mathematische Herleitung, verifizierte Matrizen, Abbildungen und Protokoll liegen in [work/b2_physical_sensitivity_model](work/b2_physical_sensitivity_model/SENSITIVITY_VERIFICATION_REPORT.md).

## 25. Phase 5.3b – Bias-robuste DS05-Messpunktauswahl

### Bestätigte Befunde

- 390 Development-Flüge, sechs äußere Engine-Folds, dieselben 64 Kandidaten und dasselbe primäre Budget von acht Messungen wie in Phase 5.1. Die KNN-Referenz nutzt die ersten zehn Zyklen mit 15 Nachbarn. Die robuste Auswahl D maximiert den schwächsten Eigenwert der Gain-bereinigten Health-Information im ungünstigsten der fünf inneren Antwortmodelle. A, B, C, D und die archivierte Phase-4-Auswahl S5 werden mit demselben Ridge-Vorwärtsfit und derselben exakten Inversion verglichen. S5 addiert lokale Informationsmatrizen nach einer punktweisen Supportprüfung. D eliminiert den gemeinsamen Gain über den gesamten Messpunktsatz. Die offiziellen DS05-Testdaten wurden nicht geöffnet. Es wurde kein neuronales Modell trainiert.
- Bei unbekanntem Nc-Gain mit 0,5 % SD steigt die formale Information auf das 2,81-Fache von S4 im Flugmedian und in allen 390 Flügen. Der empirische Flow-MAE steigt von 0,497 auf 0,511 pp. Der Fehler sinkt in 133/390 Flügen. Die Rangkorrelation zwischen Informationsgewinn und Fehlerreduktion beträgt −0,106. D gewinnt formal in vier Engines und bleibt bei sauberer Messung innerhalb der Efficiency-Toleranz. D verfehlt die beiden primären Flow-Vergleiche mit S4 und dem Forest ohne Nc (0,373 pp). S5 erreicht mit derselben freien Inversion 0,453 pp. Bei fehlendem Nc liegen S4, D und S5 mit der Inversion bei 0,505, 0,524 und 0,445 pp.
- Die Auswahl D senkt den Flow-RMSE gegenüber S4 bei freiem Gain von 0,894 auf 0,863 pp und den Bias von +0,064 auf +0,008 pp. Auf den zehn starken Flow-Fällen sinkt der MAE auf Engine 5 von 2,418 auf 1,760 pp und auf Engine 6 von 4,468 auf 4,202 pp. Bei sauberer Nc-Messung liefert die historische Gain-Strafe auf den festen S4-Zeilen den größten Fehlergewinn (0,497 → 0,081 pp). Bei 0,5 % Gain-SD steigt der MAE mit derselben Strafe (0,497 → 0,981 pp). Der isolierte Auswahleffekt D−A bleibt unter beiden Varianten positiv.
- Bei künstlich erzeugter fluginterner Korrelation von 0,5 und dazu passender GLS-Gewichtung liegt D im Gain-Szenario vor S4 (0,493 gegenüber 0,578 pp). Ohne Nc liegt S5 in derselben Kontrolle vor D (0,490 gegenüber 0,508 pp). Über die fünf inneren Health-Steilheiten ändert sich der mittlere schlechteste Flow-Fehler im primären Gain-Fall nur von 1,004 auf 1,000 pp. Im selben Gain-Fall beträgt der Flow-MAE von D 0,710 pp auf 133 Flügen mit mindestens einem unzureichend abgedeckten Punkt und 0,408 pp auf den übrigen Flügen. Die reale Fehlerkovarianz, die Ursache der Abdeckungsdifferenz und die Übertragbarkeit auf eine unabhängige Triebwerkspopulation bleiben offen.

### Entscheidung

- **No-go für weitere Optimierung der robusten Messpunktauswahl als Hauptbeitrag.** Ein begrenzter Folgeversuch sollte die betriebspunktabhängigen Fehler der Healthy-Reference- und Health-Antwortmodelle explizit und physikalisch motiviert modellieren. Die Kalibrierung bleibt auf innere OOF-Flüge beschränkt. Der Forest ohne Nc und dieselbe Inversion ohne physikalische Fehlerstruktur bleiben Kontrollen. Entscheidend sind gepaarte Health-Fehler und Stabilität über Engines, insbesondere bei starker Flow-Degradation. Ein größerer modellbasierter Informationswert allein reicht für eine Freigabe nicht aus.
- Bericht, Vorhersagen, Konfiguration, Audit, Grafiken und Ausführungsanleitung liegen in [work/b2_bias_robust_selection](work/b2_bias_robust_selection/PHASE53B_REPORT.md). Der Audit umfasst 322.920 endliche Flugprognosen, 4.680 Messpunktpläne, 30 innere Splits und 60.060 historische Vergleichsschätzungen.

## 26. Phase 5.4a – Physikalisch strukturierte Modellabweichung und Diagnoseunsicherheit

### Bestätigte Befunde

- Für festes Health-Paar und festen Betriebspunkt ergibt eine additive Störung der Gleichgewichtsbedingungen lokal $\Delta z=-R_z^{-1}d_R$ und die Sensorabweichung $\Delta y=-h_zR_z^{-1}d_R+d_h$ in erster Ordnung. Die durch das Gleichgewicht vermittelte Abweichung und die direkte Messabbildung können in DS05 gemeinsam auftreten. Aus der beobachteten Sensorkovarianz können ihre Ursachen nicht einzeln bestimmt werden. Die GTM-Fundstellen aus Abschnitt 4 stützen die physikalischen Bilanzen. Es wurden keine pyCycle-Ableitungen numerisch übertragen.
- Auf denselben 390 DS05-Development-Flügen, sechs LOEO-Folds und S4-/64-Punktbudgets senkt die ungruppierte bedingte Kovarianz B bei acht Punkten den Flow-MAE mit freiem Gain bei 0,5 % SD von 0,497 auf 0,484 pp und bei fehlendem Nc von 0,505 auf 0,492 pp. Der Gewinn gegenüber der gleichen Inversion tritt in allen sechs Engines auf. Der Forest ohne Nc bleibt mit 0,373 pp vorn. Die physikalisch gruppierte Kovarianz C erreicht in beiden Fällen 0,537 pp. Auch bei sauberer Sensorik und in den zehn starken Flow-Fällen liegt C hinter A. Die W-lineare, in den Health- und Gain-Richtungen begrenzte Korrektur D besteht die innere Prüfung in keinem Fold.
- Bei der historischen freien Inversion mit acht S4-Punkten liegen median 91,8 % der Fehlerenergie orthogonal zu den Diagnose- und Gain-Richtungen und 3,65 % in der schwächsten Health-Richtung. Im primären Gain-Fall korreliert ihr Betrag mit dem absoluten Flow-Fehler (Spearman 0,440), während der gesamte Sensorfehlerbetrag schwächer korreliert (0,212). Die beschränkte Tangentenrechnung am Istwert reduziert die Abweichung zur nichtlinearen Flow-Inversion von 0,787 auf 0,00023 pp. Diese rückblickende Erklärung verwendet die abgeschätzten Health-Grenzen und begründet keine vorhersagbaren Fehlerbalken.
- Die mediane Sensorfehlerkorrelation liegt bei 0,939 innerhalb und 0,872 zwischen den vorgeschlagenen Gruppen. In einer zusätzlichen Korrelationskontrolle verbessert die ausschließlich aus inneren OOF-Fehlern geschätzte fluginterne Gewichtung A bei 64 Punkten und freiem Gain von 0,469 auf 0,402 pp Flow-MAE. Bei sauberer Nc-Messung mit festem Gain steigt er hingegen von 0,061 auf 0,107 pp. Das C-Design bleibt lokal von Rang zwei. Die schwächste Arbeitsinformation fällt im Median bei acht Punkten auf 82,8 % von A bei freiem Gain und 84,3 % bei fehlendem Nc.
- Der Audit umfasst 294.840 endliche Flugprognosen, 30 nested Kalibrierungssplits, 124.800 historische innere Zeilenfehler und 48 unabhängig geprüfte Profile. Offizielle DS05-Testdaten wurden nicht geöffnet. Es wurde kein neuronales Modell trainiert.

### Entscheidung

- **No-go für ein AI-basiertes bedingtes Fehlermodell als nächsten Entwicklungsschritt.** Die Ergebnisse stützen einen begrenzten Test mit zusätzlicher, unabhängiger Mess- oder Kalibrierinformation für die schwache Flow-Richtung, etwa unabhängig bestimmtem Nc-Gain mit vorab festgelegter Unsicherheit. Als Vergleichsgrößen bleiben J2, die freie Inversion und der Forest ohne Nc erhalten. Der Befund gilt für die untersuchte Development-Population und die festgelegten Fehler- und Inversionsmodelle.
- Rahmen, kompilierte Herleitung, Diagnostik- und Kovarianzberichte, reproduzierbarer Code, Tabellen und Grafiken liegen in [work/b2_model_discrepancy](work/b2_model_discrepancy/AUSFUEHRUNG.md). [Entscheidung für 5.4b](work/b2_model_discrepancy/PHASE54B_DECISION.md)

## 27. Phase 5.5a – Kalibrierung, Identifizierbarkeit und diagnostische Genauigkeit

### Bestätigte Befunde

- Ein pro Flug beobachteter relativer Nc-Gain ergänzt die Inversion um $(b-b_{\rm cal})^2/\sigma_{\rm cal}^2$. Bei historischer Gain-Skala $0{,}001$ und Präzision $p=(0{,}001/\sigma_{\rm cal})^2$ ist die effektive Information monoton in $p$. Die Kalibrierung gibt einen Anteil $p/(s+p)$ der vom freien Gain entfernten Rang-eins-Komponente zurück. Der lokale Fehleroperator hat einen Sensor- und einen separaten Kalibrieranteil. Die formal modellierte Kovarianz gilt in erster Ordnung unter der verwendeten Arbeitskovarianz und bei inaktiven Grenzen.
- Auf 390 historischen Development-Flügen in sechs LOEO-Folds ist 0,01 % die größte geprüfte Kalibrier-SD, die bei acht und 64 Punkten alle empirischen Gates erfüllt. Bei 0,5 % Gain-SD liegt der Flow-MAE bei 0,074/0,076 pp. Der Forest ohne Nc erreicht 0,373/0,382 pp und der mit derselben unabhängigen Beobachtung korrigierte Forest 0,135/0,157 pp. Mit 0,025 % SD bleibt der Flow-Vorteil der Inversion unter starker Gain-Störung erhalten, die sauberen Health-Toleranzen werden jedoch verfehlt. Bei 0,05 % ist der kalibrierte Forest im primären Regime genauer. Die bedingte Kovarianz B ergibt bei 0,01 % mit 0,069/0,073 pp nur begrenzten Zusatzgewinn, die Entscheidung bleibt auf A gestützt.
- Für die formale Rückgewinnung von 80 % des Rang-eins-Verlusts in 80 % der Flüge ergeben sich bis zu 0,02026 % bzw. 0,00731 % Kalibrier-SD für acht bzw. 64 Punkte. Die entsprechende Rastersuche gibt 0,01 % und 0,005 %. Bei 64 Punkten erfüllt 0,01 % die empirischen Bedingungen, obwohl nur 16,7 % der Flüge die formale Rückgewinnungsschwelle erreichen. Die Schwellen beantworten unterschiedliche Fragen.
- Unter 0,01 % Kalibrier-SD und 0,5 % Gain-SD trifft die Inversion die 26 schwierigen historischen Flow-Richtungen bei beiden Punktbudgets in allen Ziehungen. Mit acht Punkten sinkt der Flow-MAE der starken Fälle gegenüber freiem Gain auf Engine 5 von 2,418 auf 0,449 pp und auf Engine 6 von 4,468 auf 0,448 pp. Der stärkste Engine-5-Fall (Zyklus 100) bleibt mit 1,748 pp Mindestfehler durch die Trainings-Box begrenzt. Ein Kalibrierbias von ±0,05 Gain-Prozentpunkten erhöht bei sonst gleicher 0,01-%-Variante den 8-Punkte-Flow-MAE auf 0,165 bzw. 0,216 pp.
- 847.860 Flugvorhersagen, 120.900 historische Vergleichsvorhersagen und 48 unabhängig gelöste Gain-Profile wurden geprüft. Die offiziellen DS05-Testdaten blieben reserviert. Es wurde kein neuronales Modell trainiert.

### Entscheidung

- **Bedingtes Go für einen gezielten diagnostisch gewichteten KI-Piloten auf Development.** Vorgesehen ist ein fester, foldlokal geschätzter und gedämpfter Health-Fehleroperator mit kontrollierter Loss-Gewichtung. Vergleichsmaßstab sind die kalibrierte klassische Inversion und der Forest mit derselben Zusatzbeobachtung. Der Pilot soll einen zusätzlichen Health-Vorteil liefern. Die Präzisionswerte sind hypothetische DS05-Entwicklungswerte und keine technischen Kalibrierspezifikationen.
- Berichte, kompilierte Herleitung, Protokoll, Code, Tabellen und Grafiken liegen in [work/b2_calibration_aware_diagnosis](work/b2_calibration_aware_diagnosis/AUSFUEHRUNG.md). [Entscheidung zu 5.5b](work/b2_calibration_aware_diagnosis/PHASE55B_DECISION.md)

## 28. Phase 5.5b – Kalibrierungsbewusster diagnostischer Loss

- Das Phase-5.2-Netz mit zwei 16er-Tanh-Schichten wurde unter sechs äußeren LOEO-Folds auf denselben 390 DS05-Development-Flügen verglichen. Beide Varianten haben dieselbe Initialisierung, denselben Adam-Trainingsplan mit 60 Epochen, dieselbe gleich gewichtete Auswertung der festen 8- und 64-Punkte-Budgets im Training und dieselbe beschränkte Inversion. Die Loss-Konfigurationen sind $\lambda=0$ und $0{,}1$. Der feste, gedämpfte Health-Operator wird aus Ridge-Antwort und OOF-Kovarianz ohne die äußere und die jeweilige innere Engine geschätzt. Die Kalibrierbeobachtung und Gain-Störung stimmen mit Phase 5.5a überein.
- Die quadratische Gewichtungsmatrix $Q=I/m+(\lambda/2)K^TK$ ist für $\lambda\ge0$ positiv definit. Die beiden Health-Projektionen erhöhen das Gewicht in bis zu zwei Richtungen des Sensorraums. Das Training bestätigt die analytischen Gradienten und den spektralen Dämpfungsbound. Vor dem Training ist der Zusatzterm im Median 17,8 % des Sensor-Losses und sein Gradient 26,7 % der Grundgradientennorm. Der Operator und der Gain bleiben außerhalb der trainierbaren Netzparameter.
- Bei 0,5 % Gain-SD und 0,01 % Kalibrier-SD verschlechtert die Gewichtung den Flow-MAE von 0,06890 auf 0,07425 pp bei acht und von 0,07420 auf 0,07640 pp bei 64 Punkten. Die kalibrierte J2-Referenz erreicht 0,07354 bzw. 0,07608 pp. Der Efficiency-MAE des Diagnose-Losses liegt bei 0,03234 bzw. 0,03406 pp. Das sind 10,2 % bzw. 14,3 % über J2. Bei Flow gewinnt der Diagnose-Loss gegen J2 in 3/6 bzw. 4/6 Engines. Für die zehn starken Fälle erreicht er 0,511 bzw. 0,368 pp, gegenüber 0,470 bzw. 0,320 pp mit Sensor-Loss. Die 26 schwierigen Flow-Richtungen werden mit beiden Netzen und J2 bei beiden Budgets in allen Ziehungen getroffen. J2 liefert den kleineren Flow-Differenzfehler.
- Bei acht Punkten sinkt der mittlere aufgehellte Forward-RMSE geringfügig (0,20470 → 0,20460), der am festen äußeren Ridge-Operator projizierte mittlere absolute Flow-Sensorfehler steigt (0,05486 → 0,06251 in standardisierten Health-Einheiten). Der Bias-Test mit ±0,05 Gain-Prozentpunkten ergibt keinen Vorteil über beide Vorzeichen. Alle 65.520 Prognosen sind endlich, 16.380 J2-Vergleichsprognosen wurden reproduziert und 72 Profile unabhängig geprüft. Die offiziellen DS05-Testdaten blieben reserviert.
- **No-go für diese diagnostische Loss-Variante.** Die früheren Phase-5.5a-Kalibrier-Gates bleiben als getrennte Entscheidung dokumentiert. Es wurde keine Architektur- oder Hyperparametersuche durchgeführt. Der [zentrale Formelkatalog](MATHEMATICAL_FORMULA_CATALOG.md) unterscheidet Quellen, projektspezifische Modellwahl und empirische Ergebnisse. [Bericht und Entscheidung](work/b2_diagnostic_weighted_learning/PHASE55B_REPORT.md)
