# B2 Betriebspunktstudie ausführen

Dieses Experiment verwendet pyCycle 4.4.0 aus dem offiziellen OpenMDAO-Repository und die isolierte Umgebung des Machbarkeitstests mit Python 3.12.14, OpenMDAO 3.45.2, NumPy 2.3.5 und SciPy 1.18.1. Die vollständige Paketliste steht in `requirements.txt`. Der Runner prüft Tag-Commit `867f1d6acb340d5a9840ce5a53345aa8893ce133` und die Beispieldateien.

Die Projekthierarchie benötigt `b2_operating_identifiability` und den benachbarten Ordner `b2_physics_feasibility` mit dem ursprünglichen Runner und `sensitivity_runs.csv`. Verwende für einen Wiederholungslauf einen neuen Ausgabeordner.

```bash
python3.12 -m venv .venv-pycycle
.venv-pycycle/bin/python -m pip install -r b2_operating_identifiability/requirements.txt
git clone --branch 4.4.0 --depth 1 https://github.com/OpenMDAO/pyCycle.git upstream-pycycle
export OPENMDAO_REPORTS=0 MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
.venv-pycycle/bin/python b2_operating_identifiability/run_operating_identifiability.py --repo upstream-pycycle --out run_phase1 --phase reference
.venv-pycycle/bin/python b2_operating_identifiability/run_operating_identifiability.py --repo upstream-pycycle --out run_phase1 --phase A
.venv-pycycle/bin/python b2_operating_identifiability/run_operating_identifiability.py --repo upstream-pycycle --out run_phase1 --phase B
.venv-pycycle/bin/python b2_operating_identifiability/analyze_operating_identifiability.py --out run_phase1
```

Der Referenzlauf schreibt `stability_gate.json`. Batch A und B verwenden denselben gewählten Differenzschritt und können nach erfolgreichem Referenzlauf unabhängig voneinander ausgeführt werden. Die Grenzen für Solver, Kennfeldkoordinaten, Massen- und Enthalpiebilanz und Wellenleistung folgen dem geprüften Machbarkeitstest. Physikalisch ungültige Zeilen werden in `simulation_runs.csv` protokolliert. Der Ergebnisbericht beschreibt die Abdeckung der verwendbaren Läufe.

Auf Windows ist der Interpreter nach Erstellung der Umgebung `.venv-pycycle\Scripts\python.exe`. Die Umgebungsvariablen lassen sich in der PyCharm-Run-Konfiguration setzen. Der dokumentierte Lauf fand in Codex Cloud unter Linux statt.
