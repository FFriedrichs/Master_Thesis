# Phase 3 reproduzieren

Die Studie verwendet zwei Python-3.12.14-Umgebungen. Für Tabellen, Interpolation, gepaarte Simulation und Grafiken gelten die Pakete in `requirements_analysis.txt`. Die direkten Vorwärtslösungen verwenden das bisherige pyCycle 4.4.0 mit OpenMDAO 3.45.2 und SciPy 1.18.1 aus `requirements_pycycle.txt`. Das offizielle HBTF-Beispiel stammt aus Commit `867f1d6acb340d5a9840ce5a53345aa8893ce133`. Der bestehende Runner prüft den Commit und die Originaldateien.

## Dateien und Umgebung

Das Hauptarchiv enthält die drei archivierten Eingangsdateien aus den früheren Phasen sowie deren benötigte Python-Hilfen in benachbarten Ordnern. Führe die Befehle aus dem übergeordneten Studienordner aus. `run_phase3` ist ein neuer Ergebnisordner. Die ursprünglichen Phasen-1- und Phasen-2-Archive bleiben dabei erhalten.

```bash
python3.12 -m venv .venv-comparison
.venv-comparison/bin/python -m pip install -r b2_nonlinear_inverse/requirements_analysis.txt
mkdir -p b2_pycycle
python3.12 -m venv b2_pycycle/.venv
b2_pycycle/.venv/bin/python -m pip install -r b2_nonlinear_inverse/requirements_pycycle.txt
git clone --branch 4.4.0 --depth 1 https://github.com/OpenMDAO/pyCycle.git b2_pycycle/upstream-pycycle
export OPENMDAO_REPORTS=0 MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p run_phase3/.mpl
export MPLCONFIGDIR="$(pwd)/run_phase3/.mpl"
```

## Simulations- und Analyseschritte

Die drei Vorwärtsbatches können unabhängig voneinander ausgeführt werden. Physikalisch ungültige Zeilen und Wiederholungsversuche erscheinen in den Laufprotokollen. Für bereits ausgeführte Batches können die mitgelieferten CSV-Dateien zur schnellen Reproduktion der Auswertung verwendet werden.

```bash
for point in REF BODEN REISE_M07; do
  b2_pycycle/.venv/bin/python b2_nonlinear_inverse/forward_trials.py --point "$point" --out run_phase3
done
.venv-comparison/bin/python b2_nonlinear_inverse/run_comparison.py --out run_phase3
for point in REF REISE_M07; do
  b2_pycycle/.venv/bin/python b2_nonlinear_inverse/direct_inverse.py --point "$point" --phase reproduction --out run_phase3
done
for point in REF BODEN REISE_M07; do
  b2_pycycle/.venv/bin/python b2_nonlinear_inverse/direct_inverse.py --point "$point" --phase new --out run_phase3
done
.venv-comparison/bin/python b2_nonlinear_inverse/finalize_results.py --out run_phase3
.venv-comparison/bin/python b2_nonlinear_inverse/verify_phase3.py --out run_phase3
```

Die direkten Fits brauchen deutlich länger als die Interpolation. Für die neuen REISE_M07-Fits verwendet der Code das qualifizierte Ableitungsverfahren aus `direct_derivative_check.json`. `benchmark_totals.py` reproduziert die separate Prüfung gegen finite Differenzen. Die Option `--prepare-direct REF` in `run_comparison.py` erstellt eine Eingabedatei für einen einzelnen Betriebspunkt, sobald seine Holdouts vorliegen. Die Schätzung verwendet weder die Parameterwahrheit als Startwert noch die gespeicherten Zustände ihrer Holdout-Läufe als Anfangszustand. `protocol.json` dokumentiert Faktor- und Rauschbereiche, Seed, Akzeptanzkriterien und die vorab gewählten direkten Fälle.

## Dateiformate

- `surrogate_training_runs.csv` enthält alle versuchten Rasterknoten. `surrogate_validation_runs.csv` enthält nur die zusätzlichen pyCycle-Prüfpunkte. `surrogate_acceptance.csv` bzw. `surrogate_accuracy.csv` dokumentieren die Akzeptanz je Aufbau und Fehler je Prüffall. Die nativen Sensorfehler liegen in `surrogate_sensor_errors.csv`.
- `paired_inverse_metrics.csv` und `paired_error_differences.csv` enthalten die A/B/D-Einzelpunkt- und Mehrpunkt-Auswertungen samt getrennten Grenzkontrollen. Die kleine direkte Stichprobe C steht zusätzlich in `paired_direct_pilot.csv`, `paired_direct_differences.csv` und `direct_pilot_metrics.csv`. `optimization_diagnostics.csv` verbindet Batch- und direkte Lösungsdiagnostik. `multipoint_comparison.csv` bildet die Differenz zwischen drei verschiedenen Punkten und drei Referenzwiederholungen. `multipoint_same_interpolator.csv` kontrolliert diese Differenz mit identischer Interpolationsfamilie.
- Die Rohdateien `monte_carlo_fits_1.npz` und `monte_carlo_fits_1000.npz` enthalten rauschfreie bzw. verrauschte Schätzungen. Aus dem Rohdatenarchiv in den Ergebnisordner entpacken. Mit `np.load(dateiname, allow_pickle=False)` öffnen. Das Array `factors` hat die Achsen Szenario, Methode, Ziehung und Parameter. Seine Werte sind absolute Faktoren, eine Abweichung von 0,01 entspricht einem Prozentpunkt. `chi2` enthält die Ziele der gewichteten Ausgleichsprobleme. Die CSV `monte_carlo_scenarios.csv` verbindet die Szenario-ID mit Wahrheitsfall und Seed. Die Rauschvektoren lassen sich mit `scenarios.py` neu erzeugen.

Auf Windows liegt der Python-Interpreter im Unterordner `Scripts` der jeweiligen virtuellen Umgebung. Die Umgebungsvariablen lassen sich in der PyCharm-Run-Konfiguration setzen.
