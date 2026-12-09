# Phase 4.1 reproduzieren

Die Skripte wurden mit Python 3.12.14, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, scikit-learn 1.8.0, h5py 3.16.0 und Matplotlib 3.10.8 ausgeführt. Die Versionsliste steht in `requirements.txt`. Die Vorwärtsstudie verwendet den in Phase 4 festgelegten DS05-Development-Pool. Sie benötigt keinen Zugriff auf die gesamte HDF5-Datei.

## Projektstruktur und Eingaben

Die Ergebnisse und neuen Skripte liegen in `b2_failure_mechanisms`. Die Module `healthy_b2_ds05.py`, `fit_physics_b2.py` und `train_b2_ds05.py` liegen wie im Originalprojekt auf der gleichen Ebene wie der Ordner. Dort befinden sich auch die drei archivierten Quellordner `b2_ds05_multipoint_transfer`, `b2_identifiability` und `b2_healthy_robustness`.

Für eine portable Reproduktion alle fünf ZIP-Dateien in dieselbe Projektwurzel entpacken. Das separate Archiv für die gepaarten Flugfehler ergänzt die Detailtabelle im Ergebnisordner. Die ursprünglichen Pfade werden dabei wiederhergestellt. Das kompakte Eingabearchiv enthält nur die für Phase 4.1 benötigten Spalten und Szenarien aus den früheren Phasen sowie den vollständigen fixierten Development-Kandidatenpool. Die beiden Referenzarchive enthalten die unveränderten sechs Fold-Dateien. `input_artifacts_sha256.json` dokumentiert die Herkunft der ursprünglichen Eingaben. Die üblichen Phase-4-Archive sind ebenfalls als Quellen nutzbar, wenn die Fold-Referenzen und Prognosen aus Phase 4 bereits wiederhergestellt wurden.

```bash
python3.12 -m venv .venv-ds05-phase41
.venv-ds05-phase41/bin/python -m pip install -r b2_failure_mechanisms/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
mkdir -p run_phase41/.mpl
export MPLCONFIGDIR="$(pwd)/run_phase41/.mpl"
.venv-ds05-phase41/bin/python b2_failure_mechanisms/shared_fold_control.py --out run_phase41
.venv-ds05-phase41/bin/python b2_failure_mechanisms/forward_feasibility.py --out run_phase41
.venv-ds05-phase41/bin/python b2_failure_mechanisms/diagnose.py --out run_phase41
.venv-ds05-phase41/bin/python b2_failure_mechanisms/verify_and_plot.py --out run_phase41
```

Die ersten beiden Skripte sind unabhängig. Für eine schnelle Reproduktion deskriptiver Tabellen können `local_target_support.csv` und `shared_fold_control_matched_rows.csv` aus dem Ergebnisarchiv übernommen werden. `diagnose.py` und `verify_and_plot.py` benutzen diese Eingaben lesend. Das Skript `shared_fold_control.py` benötigt die festgelegten historischen RF-Parameter und erzeugt acht kleine Diagnose-Fits für vier Paarungen. Die geschätzten Werte können auf anderen Rechnern im Bereich numerischer Rundung variieren.

## Dateien

- `s4_s5_paired_analysis.csv` enthält alle gepaarten Flugfehler mit den ursprünglichen Störseeds. `s4_s5_stratified_summary.csv` enthält pro Engine deskriptive Quantile je Betriebs-, Ziel- und Abdeckungsgruppe. `engine_influence_analysis.csv` dokumentiert das primäre Makroergebnis und den diagnostischen Effekt einer weggelassenen Engine.
- `difficult_flow_contrasts.csv` unterscheidet historische W-gematchte Zeilen, selektierte Flugmittel und den gemeinsamen Kontroll-Forest. `sensor_residual_contrast_analysis.csv` enthält die Rohsignal-, Referenz- und Residualdifferenzen. `archived_26_exact_matched_links.csv` erhält die originalen Zeilenverknüpfungen.
- `healthy_reference_offset_analysis.csv` enthält Fenster-, Partner- und W-Strata. `early_Nc_and_late_flow_bias.csv` und `early_late_offset_correlations.csv` dokumentieren diagnostische Zusammenhänge je Engine und Referenzfenster.
- `forward_model_feasibility.csv` enthält äußere und streng verschachtelte Vorwärtsprüfungen. `local_target_support.csv` dokumentiert die Zielhülle und die lokale W-Abdeckung. `forward_sensitivity_diagnostics.csv`, `forward_Nc_sensitivity.csv` und `nested_forward_folds.csv` dokumentieren die geometrische und numerische Stabilitätsprüfung. Zielwerte ausgelassener Engines werden ausschließlich zur Vorwärts- und Supportdiagnose gelesen.

Auf Windows liegt der Python-Interpreter im Unterordner `Scripts` der virtuellen Umgebung.
