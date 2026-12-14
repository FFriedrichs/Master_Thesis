# Phase 5.6a ausführen und überprüfen

Die Arbeitsdateien dieser Phase liegen im separaten Worktree. Die numerischen Ergebnisse sind unter [results](results) versioniert. Gesundheitsfehler und Intervallbreiten in den CSV-Dateien stehen in Modifikator-Prozentpunkten, Gain- und Kalibrier-SD in Prozent des Nc-Signals. Die Spalten `cal_observation` und `gain_hat` in den archivierten Punktvorhersagen sind dimensionslose relative Faktoren. Gain-Stress bezeichnet ausschließlich eine synthetische Messstörung auf den Development-Flügen.

## Aus gesicherten Prognosen auswerten

Getestet mit Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, h5py 3.16.0, scikit-learn 1.8.0 und Matplotlib 3.10.8. Die Berechnung verwendet die CPU. Die Auswahl der Bibliotheken ist für den vollständigen Nachlauf und für die Skripte unten gleich.

```bash
python -m venv .venv-phase56a
source .venv-phase56a/bin/activate
python -m pip install numpy==2.3.5 scipy==1.17.0 pandas==2.2.3 h5py==3.16.0 scikit-learn==1.8.0 matplotlib==3.10.8
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
phase=work/b2_ai_diagnostic_reliability
python "$phase/verify_results.py" --results "$phase/results"
python "$phase/plot_results.py" --results "$phase/results" --out "$phase/figures"
```

Der erste Python-Aufruf überprüft die veröffentlichten Metriken und Modellbreiten direkt aus den gespeicherten Zeilen, ohne die HDF5-Datei zu laden. Der vollständige Nachlauf wurde außerdem ohne optionales Zwischenarchiv geprüft. Punkt- und Intervallprognosen stimmten innerhalb der absoluten Toleranz von 10⁻¹⁰ überein. [Prüfprotokoll](results/independent_replay.json) Der zweite Python-Aufruf erzeugt die Abbildungen. Wenn Matplotlib kein beschreibbares Nutzerverzeichnis vorfindet, kann `MPLCONFIGDIR` auf ein temporäres Verzeichnis gesetzt werden.

## Vollständiger Nachlauf mit Development-Daten

Die unveränderten Prognosearchive aus Phasen 5.4a, 5.5a und 5.5b sowie die Checkpoints des Sensor-Loss-Netzes sind im Basis-Repository versioniert. Benötigt wird zusätzlich die offizielle DS05-HDF5 mit Development-Inhalt. Der Loader adressiert ausschließlich Development-Datasets. Eine optionale historische `inner/`-Kopie dient dem Vergleich rekonstruierter Zwischenwerte. Wer sie besitzt, übergibt das Verzeichnis mit `--inner-archive`. Ein Pfad ohne Archiv lässt die Vergleichsschritte für diese Dateien entfallen und erzeugt die benötigten Fits aus HDF5 und versionierter Flugauswahl.

```bash
python "$phase/run_phase56a.py" --h5 /path/to/N-CMAPSS_DS05.h5 --out "$phase/run_data"
python "$phase/evaluate.py" --raw "$phase/run_data" --out "$phase/results"
python "$phase/verify_results.py" --results "$phase/results"
python "$phase/plot_results.py" --results "$phase/results" --out "$phase/figures"
```

Die PDF kann aus `DIAGNOSTIC_RELIABILITY_DERIVATIONS.tex` mit pdfLaTeX und Latin Modern gebaut werden. Die Ausführungsumgebung hat eine PDF mit zwei Seiten erzeugt.

## Ergebnisdateien

| Datei | Inhalt |
| --- | --- |
| `decision_gates.csv`, `decision.json` | Vorab definierte Entscheidung je Ziel und Budget |
| `interval_metrics.csv`, `retrospective_matched_widths.csv` | Abdeckung, mittlere und mediane Breite, echte und retrospektiv angeglichene Abdeckung |
| `point_metrics.csv` | MAE, RMSE und Bias für Punktschätzer je Engine und als Engine-Makro |
| `diagnostic_associations.csv`, `risk_coverage.csv`, `model_feature_importance.csv` | Deskriptive Merkmals- und Risikoanalyse |
| `six_engine_bootstrap.csv` | Gepaarte Cluster-Stichproben auf Engine-Ebene |
| `split_topology.csv`, `calibration_audit.csv`, `historical_fit_replay.csv`, `point_replay.csv` | Nachvollziehbare Split-, Kalibrier- und Rekonstruktionsnachweise |
| `run_audit.json`, `verification.json`, `independent_replay.json` | Konfiguration und Prüfprotokolle |
| `interval_predictions.csv.gz`, `point_predictions.csv.gz`, `diagnostic_rows.csv.gz` | OOF-Prognosen, Intervalle und auswertbare Merkmalszeilen |

## GitHub und Isolation

Basis `84cd5a9ce54698a9eacc8f40095e75d9427a8e1f`, Branch `research/ai-diagnostics-5.6a`, Worktree `../Master_Thesis_ai`. Ausschließlich das Phasenverzeichnis gehört zum Branch. `main` und die gemeinsame Physikspur werden über den lokalen Worktree dieser Phase nicht aktualisiert.

Die GitHub-API meldete zum Prüfzeitpunkt `main` als ungeschützt, keine aktiven Regeln für den Branch und keinen in der Abfrage sichtbaren Ruleset. Die Kontorechte umfassten Admin und Push. Die Abfrage der klassischen Branch-Protection-Details lieferte HTTP 403, daher bleibt deren Berechtigungsumfang über diese API offen. GitHub unterstützt grundsätzlich einen Branch Ruleset mit Pull-Request-Pflicht und null verlangten fremden Freigaben, sofern der ausführende Zugriff über `Administration: write` verfügt. Die tatsächliche Schreibbefugnis der Verbindung wurde nicht durch einen Konfigurationswechsel geprüft. GitHub-Einstellungen blieben unverändert. [GitHub REST API für Rulesets](https://docs.github.com/en/rest/repos/rules#create-a-repository-ruleset)
