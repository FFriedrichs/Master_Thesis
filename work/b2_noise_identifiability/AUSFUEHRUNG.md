# Phase 2 reproduzieren

Die Analyse lief in Codex Cloud (Linux) mit Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3 und Matplotlib 3.10.8. Für C wurde die bestehende isolierte pyCycle-Umgebung verwendet. Dort sind SciPy 1.18.1, pyCycle 4.4.0 und OpenMDAO 3.45.2 installiert. Die Paketlisten dokumentieren beide Umgebungen. Die offiziellen pyCycle-Quelldateien stammen aus Tag 4.4.0 und Commit `867f1d6acb340d5a9840ce5a53345aa8893ce133`.

## Theorie und Monte Carlo

Aus dem Verzeichnis mit den drei benachbarten Projektordnern ausführen. Im Archiv liegen die verwendeten Phase-1-Eingaben und die für C benötigten Phase-1/Feasibility-Skripte. `study_config.json` enthält die SHA-256-Prüfsummen für die beiden Eingangstabellen. Für eine separate Ergebniskopie einen neuen Ordner mit `--out` angeben.

```bash
python3.12 -m venv .venv-noise
.venv-noise/bin/python -m pip install -r b2_noise_identifiability/requirements_analysis.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
.venv-noise/bin/python b2_noise_identifiability/study_noise.py --out run_phase2
.venv-noise/bin/python b2_noise_identifiability/verify_results.py --out run_phase2
.venv-noise/bin/python b2_noise_identifiability/summarize_noise.py --out run_phase2
```

Der Masterseed ist 420205. Jeder Szenarioseed wird deterministisch aus Gruppenname, Wahrheitsfall und Masterseed abgeleitet und steht in `monte_carlo_scenarios.csv`. Die Simulation zieht 1.000 Standardnormalvektoren pro Szenario. Fehlende Sensoren werden nach der gemeinsamen Ziehung aus dem Beobachtungsvektor entfernt. Die CSV-Auswertungen nutzen doppelte Genauigkeit. Die kompakten NPZ-Rohdateien speichern die einzelnen Schätzungen als Float32. Im theoretischen Teil protokolliert `noise_scenarios.csv` die Komponenten jeder Kovarianz sowie die hypothetischen festen Offsets.

Die drei Rohdateien `monte_carlo_estimates_1.npz` bis `monte_carlo_estimates_3.npz` bilden disjunkte Szenariopartitionen. Laden mit `np.load(path, allow_pickle=False)`. Die Arrays `scenario_ids`, `methods` und `targets` beschreiben die Achsen von `estimates` (Szenario, Methode, Ziehung, Ziel). `noise_free_estimates` hat dieselben Achsen mit nur einer Ziehung. Die Einträge sind Änderungen der Faktoren. Multiplizieren mit 100 ergibt Prozentpunkte. Addieren von 1 ergibt die absoluten Faktoren. Die Szenario-CSV verbindet die Achsen mit Betriebspunkten, Kovarianz, Seed und wahren Faktoren. Das Downloadarchiv mit Rohschätzungen neben dem Hauptarchiv entpacken und die NPZ-Dateien bei Bedarf in dessen Ordner `b2_noise_identifiability` legen.

## Direkter pyCycle-Pilot

In der vorhandenen Codex-Struktur kann die bestehende `b2_pycycle/.venv` verwendet werden. Für eine neue Installation gelten die folgenden Befehle. Die Modelleingaben und Solver-Prüfungen werden aus Phase 1 übernommen. Der Laufzeittest `benchmark_pycycle.py` verwendet den Standardpfad `b2_pycycle/upstream-pycycle`. Der eigentliche Pilot akzeptiert zusätzlich `--repo`. C benötigt die bereits erzeugte Szenario-CSV und die drei NPZ-Dateien aus der A/B-Analyse.

```bash
mkdir -p b2_pycycle
python3.12 -m venv b2_pycycle/.venv
b2_pycycle/.venv/bin/python -m pip install -r b2_noise_identifiability/requirements_pycycle.txt
git clone --branch 4.4.0 --depth 1 https://github.com/OpenMDAO/pyCycle.git b2_pycycle/upstream-pycycle
export OPENMDAO_REPORTS=0
b2_pycycle/.venv/bin/python b2_noise_identifiability/benchmark_pycycle.py
b2_pycycle/.venv/bin/python b2_noise_identifiability/pilot_pycycle.py --point REF --results run_phase2
b2_pycycle/.venv/bin/python b2_noise_identifiability/pilot_pycycle.py --point REISE_M07 --results run_phase2
.venv-noise/bin/python b2_noise_identifiability/summarize_noise.py --out run_phase2
```

Beide Pilotprozesse können nach der A/B-Analyse parallel laufen. Pro Aufruf werden nur die Pilotdateien des angegebenen Punkts geschrieben. Auf Windows liegen die Interpreter relativ zur jeweiligen virtuellen Umgebung im Ordner `Scripts` als `python.exe`. Die Umgebungsvariablen können in der PyCharm-Run-Konfiguration gesetzt werden.
