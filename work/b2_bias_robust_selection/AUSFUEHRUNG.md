# Phase 5.3b reproduzieren

Der Pilot benutzt Python 3.12.14 und dieselben NumPy-, SciPy-, scikit-learn-, h5py- und Matplotlib-Versionen wie das DS05-Experiment 5.2a. Es werden nur `A_dev`, `W_dev`, `X_s_dev`, `T_dev` und die zugehörigen Namenslisten gelesen. Die HDF5-Datei von N-CMAPSS DS05 separat beziehen. [NASA-Datenarchiv](https://phm-datasets.s3.amazonaws.com/NASA/17.+Turbofan+Engine+Degradation+Simulation+Data+Set+2.zip)

Vom Wurzelverzeichnis des Repositorys aus:

```bash
python3.12 -m venv .venv-ds05
.venv-ds05/bin/python -m pip install -r work/b2_thermodynamic_framework/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
phase=work/b2_bias_robust_selection
ds05=/absoluter/pfad/N-CMAPSS_DS05.h5
.venv-ds05/bin/python "$phase/run_phase53b.py" --h5 "$ds05"
.venv-ds05/bin/python "$phase/evaluate.py"
.venv-ds05/bin/python "$phase/plot_results.py"
```

Der Windows-Interpreter liegt entsprechend unter `.venv-ds05\Scripts\python.exe`. Die neuen Artefakte landen standardmäßig im Phasenordner. Die Programme akzeptieren einen anderen Ausgabeordner mit `--out`. Für den vollständigen Abgleich mit den historischen inversen Flugprognosen kann `evaluate.py --phase51-archive PFAD/predictions_by_flight.csv.gz` verwendet werden. Die archivierte 5.2a-Teiltabelle in Git ermöglicht den Replay auch ohne das große vollständige Archiv.

Die historische S4- und 64er-Zeilenauswahl stammt aus `work/b2_thermodynamic_framework/LOCKED_FLIGHT_DESIGN.csv.gz`. Der mitgelieferte S5-Auszug wurde aus dem unveränderten Phase-4-Archiv übernommen. Er enthält alle 780 Kombinationen aus Flug und Sensorumfang für Budget 8 und Auswahlseed 0, inklusive der Kennzeichnung des historisch verwendeten Proxy-Fallbacks. Die beiden Health-Werte eines Fluges sind für die spätere Auswertung konstant innerhalb des Kandidatenpools. Die primäre Selektion benötigt sie für den ausgelassenen Flug nicht.

| Datei | Inhalt |
| --- | --- |
| [PHASE53B_REPORT.md](PHASE53B_REPORT.md) | Methodik, Bewertung und wissenschaftliche Entscheidung |
| [Protokoll](protocol.json) und [historisches Protokoll](../b2_physical_sensitivity_model/PHASE53B_PROTOCOL.md) | Feste Annahmen, Störungen und primäre Kriterien |
| [Geprüfte Flugvorhersagen](predictions.csv.gz) und [Messpunkte](selection.csv) | Flugschätzungen je Seed und HDF5-Zeilen jeder Auswahl |
| [Kennzahlen](health_summary.csv) und [je Engine](health_by_engine.csv) | MAE, RMSE, Bias, Abdeckung und Sättigung |
| [Information](information_by_flight.csv), [Zusammenhang mit Fehler](information_error_link.csv) | Modellbasierte Eigenwerte und gepaarte Fehlereffekte |
| [Supportdiagnostik](support_diagnostics.csv) | Fehler nach Informationsquartil, Betriebsabdeckung und Stabilität der inneren Steigungen |
| [Korrelierte Fehler](temporal_stress.csv) und [Matrixunsicherheit](response_uncertainty.csv) | Sensitivität gegenüber künstlichen abhängigen Fehlern und variierenden Health-Steilheiten |
| [Regularisierungsvergleich](regularization_factorial.csv) und [Gain-Fehler](gain_accuracy.csv) | Festgehaltene Estimator- und Selektoreffekte |
| [Kontraste](flow_contrasts_by_seed.csv) und [Audit](verification.json) | Historische W-unterstützte Flugkontraste und numerische Kontrollen |
