# Phase 5.5a reproduzieren

Der Pilot benutzt Python 3.12.14 und die Versionen aus Phase 5.2a. Er liest dieselben 24.960 historischen Development-Zeilen aus `A_dev`, `W_dev`, `X_s_dev`, `T_dev` und den Namenslisten. Die 390 Flugzyklen und die S4-Zeilen bleiben fix. [NASA-Datenarchiv](https://phm-datasets.s3.amazonaws.com/NASA/17.+Turbofan+Engine+Degradation+Simulation+Data+Set+2.zip)

Vom Wurzelverzeichnis des Repositorys aus:

```bash
python3.12 -m venv .venv-ds05
.venv-ds05/bin/python -m pip install -r work/b2_thermodynamic_framework/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
phase=work/b2_calibration_aware_diagnosis
ds05=/absoluter/pfad/N-CMAPSS_DS05.h5
.venv-ds05/bin/python "$phase/run_phase55a.py" --h5 "$ds05"
.venv-ds05/bin/python "$phase/evaluate.py"
.venv-ds05/bin/python "$phase/plot_results.py"
```

Der Windows-Interpreter liegt entsprechend in `.venv-ds05\Scripts\python.exe`. Die Zwischenartefakte liegen standardmäßig in `run_data/`. Die Auswertung schreibt Tabellen in `results/`, die Abbildungen in `figures/`. Die historischen inneren Residuen, Forest-Vorhersagen und die Phase-5.1-Archivdatei können über `--inner-archive`, `--forest-archive` und `--phase51` eingebunden werden. Sonst rekonstruiert der Lauf die Referenzfits und prüft die verfügbaren historischen Teilvorhersagen. Die eingefrorene Konfiguration ist durch einen SHA-256-Check am Start abgesichert. Gain-Ziehungen nutzen die Phase-5.1-Seeds. Die zusätzliche Standardnormalziehung nutzt `SeedSequence([5512026, engine, cycle, gain_seed])`. Dieselbe Ziehung skaliert alle Kalibrier-SD und Bias-Szenarien desselben Fluges und Seeds. Der beobachtete Gain wird an beide kalibrierten Methoden übergeben. Die wahren Werte werden separat als Scoring- und Oracle-Größen gespeichert. Die Herleitung lässt sich mit `pdflatex CALIBRATION_DERIVATIONS.tex` erneut kompilieren.

| Artefakt | Inhalt |
| --- | --- |
| [Versuchsrahmen](CALIBRATION_INFORMATION_FRAMEWORK.md), [Herleitung](CALIBRATION_DERIVATIONS.pdf), [Protokoll](protocol.json) | Physikalisches Messmodell, Information und eingefrorene Kriterien |
| [Ergebnisbericht](CALIBRATION_ACCURACY_REPORT.md), [Entscheidung](PHASE55B_DECISION.md), [AI-Loss-Entwurf](DIAGNOSTIC_AI_LOSS_PROPOSAL.md) | Diagnose, Grenzen und nächster Forschungsentscheid |
| [Health-Metriken](results/calibration_health_metrics.csv), [Gain-Metriken](results/gain_metrics.csv) | Flight-MAE, RMSE, Bias, Beschränkungen, starke Fälle und Supportstrata |
| [Informationskurven](results/calibration_information_curves.csv), [formale Genauigkeit](results/formal_precision_threshold.csv), [empirische Gates](results/empirical_precision_gates.csv) | Getrennte Theorie- und Fehlerschwellen |
| [Target Support](results/retrospective_target_support.csv), [Cross-Target](results/cross_target_contrasts.csv), [Fortpflanzung](results/diagnostic_propagation.csv) | Retrospektive Fehlerdiagnostik, Paarvergleiche und Bias |
| [Vorhersagen](results/predictions.csv.gz), [eingespritzte Werte](results/gain_truth.csv.gz), [Audit](results/audit.json) | Reproduzierbarer Vergleich je Flug und Seed. `cal_sd_pct = -1` in den Ergebnistabellen kennzeichnet Verfahren ohne Kalibrierbeobachtung. |
