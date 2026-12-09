# Phase 4.2 ausführen

## Archivstruktur

Ein bestehendes Projekt benötigt die Ordner `b2_ds05_multipoint_transfer`, `b2_failure_mechanisms`, `b2_identifiability` und `b2_joint_inverse_pilot` auf gleicher Ebene wie die Module `healthy_b2_ds05.py`, `fit_physics_b2.py` und `train_b2_ds05.py`. In der Codex-Auswertung ist diese Ebene `/workspace/work`. Die portable Fassung stellt dieselbe relative Struktur her. Alle Phase-4.2-ZIP-Dateien und die zwei unveränderten Phase-4.1-Fold-Referenzarchive in dieselbe leere Projektwurzel entpacken. Die ursprüngliche HDF5-Datei ist für die Ausführung entbehrlich. Der kompakte Eingabestand enthält ausschließlich Development-Daten der 390 festgelegten Flüge, passende direkte R-Vorhersagen und die unveränderten historischen Paarverknüpfungen.

## Befehle

Die Auswertung lief mit Python 3.12.14. Auf Linux und macOS in der Projektwurzel ausführen.

```bash
python3.12 -m venv .venv-ds05-phase42
.venv-ds05-phase42/bin/python -m pip install -r b2_joint_inverse_pilot/requirements.txt
mkdir -p run_phase42/.mpl
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$(pwd)/run_phase42/.mpl"
.venv-ds05-phase42/bin/python b2_joint_inverse_pilot/nested_inputs.py --out run_phase42/inner
.venv-ds05-phase42/bin/python b2_joint_inverse_pilot/run_pilot.py --inner run_phase42/inner --out run_phase42
.venv-ds05-phase42/bin/python b2_joint_inverse_pilot/evaluate_pilot.py --out run_phase42
.venv-ds05-phase42/bin/python b2_joint_inverse_pilot/verify_solver.py --out run_phase42
.venv-ds05-phase42/bin/python b2_joint_inverse_pilot/plot_pilot.py --out run_phase42
```

Der Windows-Interpreter liegt unter `.venv-ds05-phase42\Scripts\python.exe`. Setze die Umgebungsvariablen in PowerShell über `$env:OPENBLAS_NUM_THREADS = "1"` und entsprechend für die anderen Variablen. Rechenzeiten hängen vom Rechner ab. Die kumulierte Zeit für das Training der 30 inneren Random Forests lag in Codex bei knapp fünf Minuten. Die gespeicherten Tabellen zählen Flüge bzw. Paarungen. Die Rechenzeit pro Lösung umfasst ausschließlich die zweidimensionale Minimierung und ihre unmittelbare Supportprüfung. Für die vollständigen Fold-Zeiten siehe `run_times.csv`.

## Ergebnisdateien

| Datei | Inhalt |
|---|---|
| `JOINT_INVERSE_PILOT_REPORT.md` | Fragestellung, Design, Resultate und Entscheidung |
| `predictions_by_flight.csv` | 390 Flüge je Konfiguration, abgegebene Vorhersagen und nachträglich zugeordnete Zielwerte |
| `metrics_by_engine.csv` | MAE, RMSE, Bias, Abdeckung und Grenzen je Triebwerk sowie gepoolt und als Engine-Makro |
| `paired_method_comparison.csv`, `paired_summary.csv` | Gepaarte Änderungen der absoluten und quadratischen Fehler und Vergleich auf identischen akzeptierten Flügen |
| `support_and_failure_diagnostics.csv` | Sensitivitäten, Rekonstruktionsfehler, versuchtes und zurückgegebenes Zielpaar, Abstands- und Hüllenprüfungen, Rückfallgrund |
| `calibration_comparison.csv`, `calibration_inner_oof.csv` | R gegen J4 und die inneren R-Prognosen, aus denen J4 gelernt wurde |
| `cross_target_comparison.csv`, `cross_target_summary.csv` | Richtungs-, Kontrast- und Ankerfehler mit expliziter Trennung von W-gematchten Zeilen und Flugmitteln |
| `matched_and_common_predictions.csv` | Endpunktvorhersagen mit tatsächlichen Zeilen und ursprünglicher Matching-Richtung |
| `observable_risk_associations.csv`, `observable_risk_strata.csv`, `within_flight_variance.csv` | Deskriptive Qualitätsmarker und Abhängigkeit innerhalb des Flugs |
| `evaluation_rows.csv`, `nested_split_audit.csv`, `pilot_config.json` | Messpunktlisten, Trainings-/Validierungstrennung, Kovarianzen und Kalibrationsparameter |
| `objective_landscape_plots/`, weitere PNG-Dateien | Zielfunktionskarten und Ergebnisdiagramme |
| `verification.log`, `solver_verification.log` | Replay der direkten Prognosen, Rückfälle und Matching-Verknüpfungen sowie unabhängiger numerischer Solververgleich |

Eine leere Kennzahl in einer Tabelle bezeichnet eine Auswertungsgruppe ohne Flüge bzw. eine undefinierte Korrelation. `budget=-1` bezeichnet historische Matching-Zeilen mit variabler Zeilenzahl. Die exportierten Modifikatoren sind dimensionslos. Zur Darstellung in Prozentpunkten multipliziert der Bericht mit 100. `predictions_by_flight.csv` enthält die ausgegebenen Werte einschließlich der Rückfallvorhersagen. `prediction_stage.csv` ist ein lokales Zwischenprodukt ohne äußere Zielwerte. Die Skripte rechnen es bei einem Replay erneut. Zur Integritätsprüfung listen `input_artifacts_sha256.json` die Hashes der ursprünglichen Quellartefakte und `portable_manifest_sha256.json` die Hashes der portablen Eingaben auf.
