# Phase 5.2a reproduzieren

Die Skripte wurden mit Python 3.12.14 ausgeführt. Die DS05-Originaldatei stammt aus dem [NASA-Archiv](https://phm-datasets.s3.amazonaws.com/NASA/17.+Turbofan+Engine+Degradation+Simulation+Data+Set+2.zip). Sie bleibt außerhalb von Git. Die unten gezeigten Befehle laufen vom Repository-Hauptverzeichnis. Unter Windows können die beiden venv-Interpreter entsprechend unter `.venv-thermo\Scripts\python.exe` und `.venv-pycycle\Scripts\python.exe` aufgerufen werden.

## DS05 und archivierte Thermodynamik

```bash
python3.12 -m venv .venv-thermo
.venv-thermo/bin/python -m pip install -r work/b2_thermodynamic_framework/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
phase=work/b2_thermodynamic_framework
ds05=/absoluter/pfad/N-CMAPSS_DS05.h5
.venv-thermo/bin/python "$phase/development.py" --h5 "$ds05"
.venv-thermo/bin/python "$phase/structured_sensitivity.py" --h5 "$ds05"
.venv-thermo/bin/python "$phase/oracle_pilot.py" --h5 "$ds05"
.venv-thermo/bin/python "$phase/evaluate.py"
.venv-thermo/bin/python "$phase/verify.py" --h5 "$ds05"
.venv-thermo/bin/python "$phase/plot_results.py"
```

Die Reproduktion verwendet `LOCKED_FLIGHT_DESIGN.csv.gz` für die Reihenfolge der 24.960 Originalzeilen und der 3.120 historischen S4-Punkte. Wenn die unkomprimierten historischen Zeilen und Arrays vorhanden sind, werden sie zusätzlich exakt gegen die DS05-Originaldatei geprüft. `ARCHIVED_A_REPLAY.csv.gz` enthält nur den für diese Phase relevanten Auszug historischer J2-, J2-ohne-Nc-, exakter und Forest-Flugvorhersagen. Die beiden benötigten pyCycle-Eingabetabellen der Phasen 1 und 3 sind bereits in Git. `targeted_pycycle_runs.csv` liegt als wiederverwendbarer REF-Archivstand vor. Die neue Ausführung liest keine `*_test`-Arrays.

Der Standardausgabeort ist der Phasenordner. Die Auswertungsprogramme akzeptieren einen mit `--out` angegebenen, bereits vorhandenen Ausgabeordner. Für eine separate Ausgabe enthält dieser Ordner vor dem Aufruf von `structured_sensitivity.py` eine Kopie von `targeted_pycycle_runs.csv`. Die Eingabetabellen `LOCKED_FLIGHT_DESIGN.csv.gz` und `ARCHIVED_A_REPLAY.csv.gz` bleiben neben den Skripten.

## Vier neue pyCycle-Kontrollen erneut simulieren

```bash
python3.12 -m venv .venv-pycycle
.venv-pycycle/bin/python -m pip install om-pycycle==4.4.0 openmdao==3.45.2 numpy==2.3.5 scipy==1.17.0
git clone https://github.com/OpenMDAO/pyCycle.git /tmp/b2-upstream-pycycle
git -C /tmp/b2-upstream-pycycle checkout 867f1d6acb340d5a9840ce5a53345aa8893ce133
OPENMDAO_REPORTS=0 .venv-pycycle/bin/python work/b2_thermodynamic_framework/targeted_pycycle.py --repo /tmp/b2-upstream-pycycle
```

Das Skript benutzt das offizielle HBTF-Beispiel und die vorhandene Phase-1-Hülle. Es prüft den nominellen Fingerabdruck des REF-Punkts, fixiert den vorhandenen Designabgleich und rechnet nominell, Effizienzfaktor 0,99, Durchflussfaktor 0,99 und beide Faktoren 0,99. Weitere Informationen zu den historischen Solvervarianten stehen in der [Phase-1-Anleitung](../b2_operating_identifiability/AUSFUEHRUNG.md).

## Dokumente und Tabellen

- [Thermodynamischer Rahmen und Literatur](THERMODYNAMIC_FRAMEWORK.md), [LaTeX-Quelle](THERMODYNAMIC_DERIVATIONS.tex), [PDF](THERMODYNAMIC_DERIVATIONS.pdf) und [Stationskarte](SENSOR_STATE_MAPPING.csv)
- [Zwischenzustände](PHYSICAL_INTERMEDIATE_STATE_REPORT.md), [Sensitivitätsanalyse](PHYSICALLY_STRUCTURED_SENSITIVITY_REPORT.md) und [Oracle-Auswertung](VIRTUAL_SENSOR_INFORMATION_REPORT.md)
- [Vorschlag für Phase 5.2b](AI_ARCHITECTURE_DECISION.md), [festes Protokoll](protocol.json) und [numerische Verifikation](verification.json)
- [Aggregierte Kennzahlen](inverse_summary.csv) und [je Engine](inverse_by_engine.csv), [Flugvorhersagen](oracle_predictions.csv.gz), [Informationsgeometrie pro Flug](oracle_geometry.csv.gz), [innere Geometrie pro Flug](oracle_inner_geometry.csv.gz), [historische Flugkontraste](matched_flight_contrasts.csv) und [paarweise Details](matched_flight_contrast_details.csv.gz)
- [Abbildungen als PDF und PNG](figures)

Das PDF kann mit `pdflatex -interaction=nonstopmode -halt-on-error -output-directory <bestehender-ausgabeordner> work/b2_thermodynamic_framework/THERMODYNAMIC_DERIVATIONS.tex` erneut gesetzt werden.
