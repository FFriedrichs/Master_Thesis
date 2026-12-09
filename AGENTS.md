# Arbeitsanweisungen für Codex – Masterarbeit Aviation AI

## Projekt und Ziel
Dieses Repository unterstützt eine Masterarbeit im Wirtschaftsingenieurwesen/Energietechnik zur KI-basierten Schätzung der Degradation eines Flugtriebwerks. Aktueller Schwerpunkt ist Forschungsrichtung B2: *Physics-Guided Estimation of High-Pressure Compressor (HPC) Efficiency and Flow-Capacity Degradation under Varying Flight Conditions*.

## Vor jedem Auftrag
1. Lies zuerst `PROJECT_CONTEXT.md` und prüfe relevante bestehende Skripte und Resultate.
2. Prüfe, welche Dateien und Datensätze in deiner aktuellen Ausführungsumgebung tatsächlich vorhanden sind. Gehe nicht davon aus, dass Google-Colab- oder Google-Drive-Verzeichnisse lokal oder in Codex Cloud verfügbar sind.
3. Erläutere kurz: Ziel des Experiments, konkrete Daten, Methodik, erwartete Artefakte und Risiken (insbesondere Leakage).
4. Nutze bestehende Projektergebnisse; erfinde keine Metriken, Beobachtungen, Quellen oder Datensatzinhalte.

## Daten- und Modellierungsregeln
- N-CMAPSS DS05: `W_dev` (4 Flug-/Betriebsgrößen), `X_s_dev` (14 verfügbare Sensoren) als zulässige Baseline-Inputs; Zielgrößen sind `T_dev[:,4]` (`HPC_eff_mod`) und `T_dev[:,5]` (`HPC_flow_mod`).
- `A_dev` dient zur Identifikation und Aufteilung nach Triebwerk (`unit`) und Flug (`cycle`); `unit`, `cycle`, `hs`, RUL, `T_*` und `X_v_*` nicht ungeprüft als Modellfeatures nutzen. Das genaue Vorgehen für zeitliche oder zustandsbezogene Features muss separat wissenschaftlich begründet werden.
- Sämtliche Transformationen, Normalisierungen und Modellanpassungen nur auf dem jeweiligen Trainingsfold fitten. Keine zeilenweise Zufallsaufteilung; für die Baseline Leave-One-Engine-Out auf den sechs Development-Triebwerken.
- Offizielle Testdaten zunächst nicht zur Modellentwicklung oder Hyperparameterabstimmung verwenden.
- Nur physikalisch tatsächlich verfügbare Messgrößen als Input nutzen. `Ps30` ist statischer Austrittsdruck; `P24` ist Eintrittsgesamtdruck. `Ps30/P24` ist kein HPC-Gesamtdruckverhältnis.
- N-CMAPSS-Health-Modifikatoren sind Simulator-Kennfeldmodifikatoren, keine direkt gemessenen absoluten Komponentenwirkungsgrade.
- Bei einer Stichprobe die Ziehungsstrategie, Seed, Größe, Engine-/Cycle-Verteilung und mögliche Verzerrungen dokumentieren.
- Metriken getrennt nach Zielgröße und zurückgehaltener Engine (MAE, RMSE); zusätzlich aggregiert und inklusive Einheiten/Skalierung.

## Dokumentation und Übergabe
- Schreibe gut lesbaren Python-Code mit reproduzierbaren Einstellungen und kurzen Ausführungsanweisungen.
- Speichere Diagramme, Tabellen, Modellkonfiguration und Messwerte in `results/`, wenn die Ordner verfügbar sind.
- Unterscheide in Berichten zwischen *bestätigter Beobachtung*, *Interpretation/Hypothese* und *offener Frage*.
- Aktualisiere `PROJECT_CONTEXT.md` **nur** um tatsächlich abgeschlossene, verifizierte Arbeitsschritte und Ergebnisse. Überschreibe keine unbekannten oder unbestätigten Informationen.
- Nach einem Experiment dokumentiere, was getan wurde, warum, welche Resultate vorliegen, welche Einschränkungen gelten und welche Entscheidung als Nächstes ansteht.

## Zusammenarbeit
ChatGPT im Masterarbeit-Projekt übernimmt in erster Linie Forschungsfrage, thermodynamische Interpretation und Literaturabgleich. Codex übernimmt die technische Implementierung und Validierung. Dieser Dateikontext ist die verlässliche Übergabe zwischen den getrennten Unterhaltungen; er synchronisiert sich **nicht** automatisch mit ChatGPT-Chats.
