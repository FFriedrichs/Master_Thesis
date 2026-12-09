# Phase 5.1 ausführen und prüfen

## Eingaben und Arbeitsverzeichnis

In einem Git-Checkout liegt die Experimentwurzel in `work/`. Die Phase-5.1-Pakete stellen dieselbe relative Struktur her. Lege die von Phase 4.2 bereitgestellten Archive mit Rohkandidaten, Referenzen, historischer R-Prognose, Auswertungszeilen und Phase-4.2-Ergebnissen in derselben Experimentwurzel ab und entpacke sie dort. Die alten Ordner bleiben dabei als Eingabeordner erhalten. Die vollständige DS05-HDF5-Datei ist für Phase 5.1 entbehrlich. Die vorgeschaltete Stichprobenbildung und ihre Validierung sind in Phase 4 dokumentiert.

Benötigt werden insbesondere:

- `b2_ds05_multipoint_transfer/` mit Kandidatenarrays und Zeilen-IDs, sechs Fold-Referenzen, archivierten Vorhersagen, Szenarioindex und S4-Auswahl.
- `b2_failure_mechanisms/` mit `common.py` und `forward_feasibility.py`.
- `b2_identifiability/` mit den archivierten W-Matching-Zeilen und Kontrast-IDs.
- `b2_joint_inverse_pilot/` mit Code, `pilot_config.json`, `within_flight_variance.csv`, `evaluation_rows.csv` und `predictions_by_flight.csv` aus Phase 4.2.
- `b2_operating_identifiability/` mit dem archivierten Jacobian und `linearization_errors.csv`.
- `b2_noise_identifiability/noise_scenarios.csv` und `b2_nonlinear_inverse/surrogate_validation_runs.csv`.

Die kleinen pyCycle-Tabellen sind auch in Git verfügbar. Das Phase-5.1-Hauptarchiv enthält die in dieser Phase verwendeten Kopien. Die vollständigen Phase-4.2-Archive wurden über die frühere Projektübergabe bereitgestellt.

## Befehle

Python 3.12.14 mit den Versionen in `requirements.txt`. Die folgenden Befehle gelten aus der Experimentwurzel. Erzeuge Ergebnisse im neuen Ordner `run_phase51`.

```bash
python3.12 -m venv .venv-phase51
.venv-phase51/bin/python -m pip install -r b2_mathematical_framework/requirements.txt

mkdir -p run_phase51/.mpl
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$(pwd)/run_phase51/.mpl"

# Falls die 15 archivierten Phase-4.2-Auslasspaare fehlen
.venv-phase51/bin/python b2_joint_inverse_pilot/nested_inputs.py --out run_phase51/inner

.venv-phase51/bin/python b2_mathematical_framework/phase51_inputs.py --out run_phase51/prepared
.venv-phase51/bin/python b2_mathematical_framework/run_pycycle.py --out run_phase51
.venv-phase51/bin/python b2_mathematical_framework/run_ds05.py --out run_phase51 --prepared run_phase51/prepared --inner run_phase51/inner
.venv-phase51/bin/python b2_mathematical_framework/evaluate.py --out run_phase51
.venv-phase51/bin/python b2_mathematical_framework/verify_math.py --out run_phase51 --prepared run_phase51/prepared
.venv-phase51/bin/python b2_mathematical_framework/summarize_information.py --out run_phase51
.venv-phase51/bin/python b2_mathematical_framework/plot_results.py --out run_phase51

pdflatex -halt-on-error -interaction=nonstopmode -output-directory=run_phase51 b2_mathematical_framework/MATHEMATICAL_DERIVATIONS.tex
```

Der Windows-Interpreter liegt unter `.venv-phase51\Scripts\python.exe`. Sind die 15 Paardateien in `b2_joint_inverse_pilot/inner` vorhanden, kann `--inner` direkt auf diesen Ordner zeigen. Das erneut erzeugte `prepared` enthält die gestörten Beobachtungen und die hinzugefügte Offset-Wahrheit getrennt für die Auswertung. Für die Vollauswertung benötigt die Umgebung wegen der vielen gepaarten Störrechnungen mehrere hundert MB Plattenplatz und Arbeitsspeicher. In Codex dauerte die Reproduktion der sechs direkten Referenzmodelle rund 1,7 Minuten. Die sechs inversevaluierenden Folds benötigten insgesamt etwa zwei Minuten. Das Erzeugen fehlender innerer Forests kommt hinzu.

## Verzeichnis der Ergebnisse

| Datei | Inhalt |
|---|---|
| `MATHEMATICAL_FRAMEWORK.md`, `MATHEMATICAL_DERIVATIONS.tex` und PDF | Englische Herleitung, Variablen, Annahmen und Vorschlag für Phase 5.2 |
| `SENSOR_DECOUPLING_REPORT.md`, `OFFSET_AWARE_INVERSE_REPORT.md` | Vollständige wissenschaftliche Befunde und Entscheidung |
| `sensitivity_analysis.csv`, `effective_information.csv`, `noise_amplification.csv` | Rang, Singulärwerte, Kondition, Winkel, Schur-Komplement und modellbasierte Standardabweichung |
| `diagnostic_indicator_weights.csv`, `diagnostic_indicator_weights_by_measurement.csv` | Summen sowie L1/L2-Normen der Koeffizienten pro Kanal und native Einzelkoeffizienten für feste Prüfbeispiele |
| `cross_sensitivity_analysis.csv`, `information_summary.csv` | Sollantwort, Kreuzantwort bei innerer Engine-Auslassung und kleine Mediantabelle |
| `metrics_by_engine.csv`, `metrics_by_seed.csv`, `paired_J2_comparison.csv`, `offset_diagnostics.csv` | MAE, RMSE, Bias, Support, Vergleich auf denselben Flügen und Offset-Erholung |
| `cross_target_comparison.csv`, `cross_target_summary.csv` | Archivierte Richtungs-, Kontrast- und Ankerfehler |
| `pycycle_nonlinear_indicator_replay.csv` | Vergleich mit den archivierten nichtlinearen pyCycle-Ausgaben |
| `predictions_by_flight.csv.gz` | Alle Flugschätzungen. Der Download ist nach Budget und Störgruppen aufgeteilt. |
| `figures/` | Vier Abbildungen jeweils als Vektor-PDF und PNG |
| `ds05_model_setup.json`, `ds05_fold_audit.csv`, `ds05_exact_solver_verification.csv`, `*verification.log` | Fixierte Schätzkonfiguration, Fold-Provenienz und numerische Prüfungen |

Die großen Tabellen werden im vorgesehenen Projektordner vollständig geschrieben. Die Git-Fassung enthält ausgewählte komprimierbare Ergebnistabellen und die Rechenprogramme. Die Downloadarchive enthalten die vollständigen Phase-5.1-Tabellen. CSV-Parameter und Offset sind dimensionslos. In den Berichten und Grafiken entsprechen 0,01 Einheiten einem Prozentpunkt (pp). Fehlende Werte einer Standardabweichung oder eines Offsets bedeuten, dass der dazugehörige Parameter aus dem gewählten Sensorsatz nicht schätzbar war oder dass dieses Verfahren keine Offset-Schätzung ausgibt. Die Offsetspalte von R und J2 mit voller Sensorik kodiert die jeweilige Nullannahme. Die Summengewichte der großen Tabelle beziehen sich auf die standardisierte Health-Koordinate, jene der Messzeilentabelle auf native Health je nativer Sensoreinheit.

Die konservative Supportmarkierung verlangt globale Zielhüllenmitgliedschaft und mindestens 75 % der verwendeten Punkte mit lokaler W-/Zielhüllenabdeckung und Abstand ≤ 0,5 zu einem beobachteten Zielpaar in Trainings-SD-Einheiten. Sie steuert im Pilot keine Methode. Der rückblickende S4-Support der *wahren* Health-Werte dient ausschließlich der stratifizierten Evaluation.
