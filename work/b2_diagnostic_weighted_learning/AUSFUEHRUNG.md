# Phase 5.5b reproduzieren

Das Netz verwendet den NumPy-Code und die Architektur aus Phase 5.2 sowie Python 3.12.14 und die Paketversionen aus Phase 5.2a. Der HDF5-Zugriff beschränkt sich auf die historische Development-Auswahl aus `A_dev`, `W_dev`, `X_s_dev`, `T_dev` und die Namenslisten. Die 390 Flüge und S4-Punktpositionen sind im historischen Design gespeichert. [NASA-Datenarchiv](https://phm-datasets.s3.amazonaws.com/NASA/17.+Turbofan+Engine+Degradation+Simulation+Data+Set+2.zip)

Vom Wurzelverzeichnis des Repositorys aus:

```bash
python3.12 -m venv .venv-ds05
.venv-ds05/bin/python -m pip install -r work/b2_thermodynamic_framework/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
phase=work/b2_diagnostic_weighted_learning
ds05=/absoluter/pfad/N-CMAPSS_DS05.h5
.venv-ds05/bin/python "$phase/run_phase55b.py" --h5 "$ds05"
.venv-ds05/bin/python "$phase/evaluate.py"
.venv-ds05/bin/python "$phase/plot_results.py"
```

Der Windows-Interpreter liegt in `.venv-ds05\Scripts\python.exe`. Die Vorhersagen des korrigierten Forests und die Referenzwerte für J2 stammen aus der versionierten Phase-5.5a-Tabelle. Die historische Gain-Ziehung und der unabhängige Kalibrierterm werden rekonstruiert und zeilenweise gegen beide Vergleichsschätzer geprüft. Mit `--inner-archive` können ältere innere OOF-Residuen optional eingebunden werden. Ohne dieses Archiv werden sie aus Development rekonstruiert. `--out` und `--raw` wählen andere Arbeitsordner. Die Protokolldatei ist vor dem Training per SHA-256 abgesichert. Die Herleitung kann mit `pdflatex DIAGNOSTIC_LOSS_DERIVATION.tex` erneut kompiliert werden.

| Artefakt | Inhalt |
| --- | --- |
| [Ergebnisbericht](PHASE55B_REPORT.md), [Protokoll](protocol.json) und [Herleitung](DIAGNOSTIC_LOSS_DERIVATION.pdf) | Fixes Design, mathematische Ableitung und wissenschaftliche Entscheidung |
| [Zentraler Formelkatalog](../../MATHEMATICAL_FORMULA_CATALOG.md) | Quellen, Modellformeln und experimenteller Status |
| [Metriken](results/health_metrics.csv), [gepaarte Engine-Änderungen](results/paired_engine_changes.csv), [Vorhersagen](results/predictions.csv.gz) | MAE, RMSE, Bias, aktive Bounds, Szenarien und Istwerte |
| [Flow-Kontraste](results/historical_contrasts.csv), [Gain-Metriken](results/gain_metrics.csv) | Richtung und Differenzfehler je Seed sowie Abweichung des Gain-Schätzwerts |
| [Innere Operatoren](results/operator_audit.csv), [Preflight](results/preflight.csv), [Trainingsverlauf](results/training_trace.csv) | Ränge, Spektralgrenzen, Gradienten und Loss-Skalierung |
| [Vorwärts- und Geometriediagnostik](results/forward_summary.csv), [Numerischer Audit](results/verification.json) | Gewichteter Sensorfehler, diagnostische Projektion, J2-Replay und unabhängige Inversion |
| [Historische 5.5a-Kalibrier-Gates](results/phase55a_calibration_gates.csv), [Neue KI-Gates](results/ai_success_gates.csv) | Zwei getrennte Entscheidungsebenen |

Die sechs JSON-Checkpoints enthalten pro äußerer Engine die beiden Zustände nach exakt 60 Epochen einschließlich der zugehörigen Skalierungen. Die Dateinamen beginnen mit `checkpoint_engine_`. Beide Varianten verwenden dieselbe Initialisierung und Datenreihenfolge.
