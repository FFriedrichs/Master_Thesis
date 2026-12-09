# Phase 4 reproduzieren

Die Auswertung benötigt die öffentlich bezogene HDF5-Datei `N-CMAPSS_DS05.h5` mit der archivierten DS05-Version und die früheren Vergleichsdateien. Das Ergebnisarchiv enthält die erforderlichen historischen Python-Hilfen, die Healthy-Reference-Konfiguration, die zuletzt archivierten R-Vorhersagen und die unveränderten historischen Kontrastlisten. Die 2,5-GiB-Datendatei selbst liegt im bestehenden Projekt. Die Originaldaten werden ausschließlich lesend geöffnet.

## Umgebung und Reihenfolge

In Codex liefen Python 3.12.14, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, scikit-learn 1.8.0, h5py 3.16.0 und Matplotlib 3.10.8. `requirements.txt` fixiert diese Versionen. Das übergeordnete Verzeichnis muss die Ordner `b2_ds05_multipoint_transfer`, `b2_healthy` und `b2_identifiability` sowie die früheren Python-Module enthalten.

```bash
python3.12 -m venv .venv-ds05-transfer
.venv-ds05-transfer/bin/python -m pip install -r b2_ds05_multipoint_transfer/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
mkdir -p run_phase4/.mpl
export MPLCONFIGDIR="$(pwd)/run_phase4/.mpl"
.venv-ds05-transfer/bin/python b2_ds05_multipoint_transfer/train_transfer.py --h5 N-CMAPSS_DS05.h5 --out run_phase4
.venv-ds05-transfer/bin/python b2_ds05_multipoint_transfer/empirical_information.py --out run_phase4
.venv-ds05-transfer/bin/python b2_ds05_multipoint_transfer/evaluate_transfer.py --out run_phase4
.venv-ds05-transfer/bin/python b2_ds05_multipoint_transfer/summarize_transfer.py --out run_phase4
```

Die HDF5-Positionen und Zielgrößen müssen exakt zum historischen Kandidatenpool passen. Der erste Schritt prüft außerdem die beiden Ziele auf allen Zeilen der 390 eingeschlossenen Flüge. Danach reproduziert er die sechs historischen R-Fits und trainiert die reduzierten Sensorvarianten. Abweichungen zur archivierten R-Ausgabe von mehr als 10⁻¹² stoppen die Ausführung. Alle nachfolgenden Schritte lesen die neuen Fold-Dateien. Die festen Regeln und Seeds stehen in `protocol.json`.

## Ergebnisdateien

- `candidate_rows.csv`, `flight_constancy.csv` und `baseline_reproduction.csv` dokumentieren den Kandidatenpool und die Reproduktion.
- `flight_point_selections.csv` enthält pro Sensorvariante, Flug und Auswahl die eindeutigen HDF5-Zeilen als durch Leerzeichen getrennte Liste. `mode` unterscheidet den direkten Informationseinsatz vom vollständigen Flug-Fallback. Dieselben Selektionszeilen gelten für alle an `full14` angewandten Störungen.
- `empirical_information_diagnostics.csv` enthält die Diagnostik je Messpunkt und Sensorvariante. Nullmatrizen in den `fold_*_information.npz` bedeuten ausgeschlossene lokale Informationen. `empirical_target_support.csv` enthält die gemeinsame Geometrie und Zielvariation je Messpunkt. `flight_coverage_summary.csv` fasst die Einsatzabdeckung je Fold zusammen.
- `metrics_by_flight.csv` enthält je Flug beide Vorhersagen und signierten Fehler in ursprünglichen Modifikatoreinheiten. `metrics_by_engine.csv`, `measurement_budget_comparison.csv`, `sensor_ablation.csv`, `paired_selection_effects.csv` und `robustness_comparison.csv` dokumentieren die Aggregationen.
- `cross_target_comparison.csv` unterscheidet die exakt wiederholten historischen W-gematchten Zeilenvergleiche (`historical_W_row_replay`) vom Vergleich der neuen Flugmittel über dieselben historischen Paar-IDs (`fixed_pair_flight_means`). Deren Messpunkte können sich nach Auswahlmethode unterscheiden.
- `nc_association_by_flight.csv` und `nc_within_flight_operating_association.csv` enthalten deskriptive Zusammenhänge. Sie werden bei keiner Auswahl oder Modellanpassung verwendet.

ZIP-Archive mit umfangreichen CSV-Tabellen enthalten bei Bedarf Teile mit demselben Header. Zum Zusammenführen die Teil-CSV-Dateien in der angegebenen Reihenfolge in pandas einlesen und mit `pd.concat(frames, ignore_index=True)` speichern. Das HDF5-Format selbst wird für diesen Schritt nicht benötigt.

Auf Windows liegt der Python-Interpreter im Unterordner `Scripts` der virtuellen Umgebung. Die Umgebungsvariablen lassen sich in der PyCharm-Run-Konfiguration setzen.
