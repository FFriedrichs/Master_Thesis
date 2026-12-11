# Phase 5.2b reproduzieren

Der Pilot benutzt Python 3.12.14 und dieselben Bibliotheksversionen wie Phase 5.2a. Die HDF5-Datei von N-CMAPSS DS05 separat aus dem NASA-Archiv beziehen und mit einem lokalen Pfad angeben. Der festgelegte S4-/64-Messplan, die archivierten Forest-Vorhersagen und die Phase-5.2a-Kontrollen liegen bereits im Repository. [NASA-Datenarchiv](https://phm-datasets.s3.amazonaws.com/NASA/17.+Turbofan+Engine+Degradation+Simulation+Data+Set+2.zip)

Vom Wurzelverzeichnis des Repositorys aus:

```bash
python3.12 -m venv .venv-thermo
.venv-thermo/bin/python -m pip install -r work/b2_thermodynamic_framework/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
phase=work/b2_state_reconstruction_pilot
ds05=/absoluter/pfad/N-CMAPSS_DS05.h5
.venv-thermo/bin/python "$phase/run_phase52b.py" --h5 "$ds05"
.venv-thermo/bin/python "$phase/evaluate_phase52b.py"
.venv-thermo/bin/python "$phase/plot_phase52b.py"
```

Der Windows-Interpreter der venv liegt unter `.venv-thermo\Scripts\python.exe`. Der Zufallsseed und die übrigen unveränderten Konfigurationen stehen in der Protokolldatei. Gleitkommaabweichungen sind bei anderen Versionen oder BLAS-Bibliotheken möglich. Das Skript verwendet ausschließlich Development-Arrays.

| Datei | Inhalt |
| --- | --- |
| [PHASE52B_REPORT.md](PHASE52B_REPORT.md) | Methodik, Ergebnisse und Entscheidung |
| [protocol.json](protocol.json) | Feste Modellkonfiguration und Entscheidungskriterien |
| `state_predictions.csv.gz` (wird lokal erzeugt) | Äußere Zustandsrekonstruktionen und Diagnosewerte pro historischer HDF5-Zeile |
| [health_predictions_with_forest.csv.gz](health_predictions_with_forest.csv.gz) | Alle Flugschätzungen, archivierter Forest und Ausschlussmarkierungen |
| [health_metrics.csv](health_metrics.csv), [health_by_engine.csv](health_by_engine.csv) | MAE, RMSE, Bias, Abdeckung und Health-Grenzfälle |
| [state_metrics.csv](state_metrics.csv), [contrasts.csv](contrasts.csv) | Zustandsrekonstruktion und historische W-unterstützte Flugkontraste |
| [covariance_splits.csv](covariance_splits.csv), [reconstruction_splits.csv](reconstruction_splits.csv), [verification.json](verification.json) | Split-Audit und numerische Prüfungen |
| [covariance_checks.csv](covariance_checks.csv), [gate_decision.json](gate_decision.json) | Kovarianzprüfung und Entscheidungskriterien |
