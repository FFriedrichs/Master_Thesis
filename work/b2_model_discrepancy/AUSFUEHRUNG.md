# Phase 5.4a reproduzieren

Der Pilot benutzt Python 3.12.14 und die Versionen aus Phase 5.2a. Er liest ausschließlich die historischen Development-Stichproben aus `A_dev`, `W_dev`, `X_s_dev`, `T_dev` sowie deren Namenslisten. Die Auswahl der 390 Flüge und der S4-Zeilen stammt aus der eingefrorenen Phase-5.1-Datei `LOCKED_FLIGHT_DESIGN.csv.gz`. Die offiziellen Testarrays bleiben geschlossen. [NASA-Datenarchiv](https://phm-datasets.s3.amazonaws.com/NASA/17.+Turbofan+Engine+Degradation+Simulation+Data+Set+2.zip)

Vom Wurzelverzeichnis des Repositorys aus:

```bash
python3.12 -m venv .venv-ds05
.venv-ds05/bin/python -m pip install -r work/b2_thermodynamic_framework/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
phase=work/b2_model_discrepancy
ds05=/absoluter/pfad/N-CMAPSS_DS05.h5
.venv-ds05/bin/python "$phase/run_phase54a.py" --h5 "$ds05"
.venv-ds05/bin/python "$phase/evaluate.py"
.venv-ds05/bin/python "$phase/plot_results.py"
```

Der Windows-Interpreter liegt in `.venv-ds05\Scripts\python.exe`. Die Zwischenausgaben landen in `run_data/`. `--out` bzw. `--raw` erlauben getrennte Ausgabepfade. Das Runner-Skript prüft den SHA-256-Hash der eingefrorenen Konfiguration vor der Schätzung. Die archivierten inneren Vorwärtsfehler (`--inner-archive`) und zeilenweisen Forest-Prognosen (`--forest-archive`) können optional angegeben werden. Sind die Archive nicht vorhanden, werden die historischen Fits mit demselben Code und denselben Einstellungen rekonstruiert. Für den vollständigen Abgleich der Vergleichsprognosen kann `evaluate.py --phase51 PFAD/predictions_by_flight.csv.gz` verwendet werden. Die archivierte 5.2a-Teiltabelle in Git ermöglicht einen kleineren Abgleich ohne das vollständige Phase-5.1-Archiv.

Die Herleitung ist auch als kompilierte PDF enthalten. Für eine erneute Kompilierung im Phasenordner `pdflatex -interaction=nonstopmode -halt-on-error MODEL_ERROR_DERIVATIONS.tex` ausführen.

| Artefakt | Inhalt |
| --- | --- |
| [Versuchsrahmen](MODEL_DISCREPANCY_FRAMEWORK.md) und [Herleitung](MODEL_ERROR_DERIVATIONS.pdf) | Gleichgewicht, Gain und Fehlerprojektion |
| [Diagnostikbericht](DIAGNOSTIC_ERROR_PROJECTION_REPORT.md), [Kovarianzbericht](CONDITIONAL_UNCERTAINTY_REPORT.md) und [Entscheidung](PHASE54B_DECISION.md) | Auswertung und Entscheidung für Phase 5.4b |
| [Eingefrorene Konfiguration](protocol.json) und [Gates](results/phase54b_gate.json) | Erfolgskriterien und tatsächlich geprüfte Entscheidung |
| [Vorhersagen](results/predictions.csv.gz), [Engine-Metriken](results/health_by_engine.csv), [Makro-Metriken](results/health_macro.csv), [gepaarte Fehler](results/paired_by_engine.csv), [Gain-Metriken](results/gain_metrics.csv) | Prognosen und MAE, RMSE, Bias, Grenzen |
| [Innere Projektionen](results/inner_projections.csv.gz), [äußere Projektionen](results/outer_projections.csv.gz) und [Übersicht](results/outer_projection_summary.csv) | Zerlegung und Vergleich der Tangentenrechnung |
| [Informationsbezug](results/information_error_link.csv), [Betriebsabdeckung](results/coverage_performance.csv) und [Health-Antwort](results/sensitivity_stability.csv) | Formale Information, Support und Variation der Richtungen |
| [Quellenabweichungen](results/error_sources.csv), [Referenz-/Modellwechsel](results/reference_response_ablation.csv.gz) und [Fehlerkorrelation](results/group_stability.csv) | Retrospektive Kontrollen der Referenz, des Vorwärtsmodells und korrelierter Fehler |
| [Innere Kovarianzprüfung](results/inner_covariance_scores.csv), [Mittelwert-Gate](results/mean_gate.csv), [Flugkorrelation](results/temporal_parameters.csv) und [Paarvergleiche](results/cross_target_contrasts.csv) | Bewertung zusätzlicher Modellannahmen und Target-Trennung |
| [Rechenprüfungen](results/audit.json), [Splits](results/response_split_audit.csv) und [Solver-Checks](results/solver_audit.csv) | Abgleich mit Archiv und unabhängige numerische Kontrollen |
