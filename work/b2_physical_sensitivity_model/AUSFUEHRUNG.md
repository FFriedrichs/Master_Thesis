# Phase 5.3a reproduzieren

Die Berechnung verwendet das offizielle HBTF-Beispiel aus pyCycle 4.4.0, Git-Commit 867f1d6acb340d5a9840ce5a53345aa8893ce133, und OpenMDAO 3.45.2 mit Python 3.12.14. Die angepinnte Originalquelle bleibt unverändert. Die Instrumentierung baut ein zweites Modell mit vorgeschriebenen Zustandskoordinaten auf. Archive aus Phase 1, 5.2a und Noise-Phase 2 stammen aus dem Projekt. Keine DS05-Datei ist für diese Phase nötig.

## Aus Archiv und numerischen Ergebnissen nachrechnen

Aus dem Git-Hauptverzeichnis ausführen. Für eine neue Umgebung gelten:

```bash
python3.12 -m venv .venv-physical
.venv-physical/bin/python -m pip install -r work/b2_physical_sensitivity_model/requirements.txt
export OPENMDAO_REPORTS=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
phase=work/b2_physical_sensitivity_model
.venv-physical/bin/python "$phase/verify_results.py"
.venv-physical/bin/python "$phase/plot_results.py"
```

Der Windows-Interpreter liegt entsprechend unter `.venv-physical\\Scripts\\python.exe`. Die Verifikation liest die gespeicherten Tabellen; sie verändert keine früheren Experimente.

## Simulationen erneut starten

```bash
git clone https://github.com/OpenMDAO/pyCycle.git /tmp/b2-upstream-pycycle
git -C /tmp/b2-upstream-pycycle checkout 867f1d6acb340d5a9840ce5a53345aa8893ce133
.venv-physical/bin/python "$phase/run_controls.py" --repo /tmp/b2-upstream-pycycle --group A
.venv-physical/bin/python "$phase/run_controls.py" --repo /tmp/b2-upstream-pycycle --group B
.venv-physical/bin/python "$phase/summarize.py"
.venv-physical/bin/python "$phase/verify_results.py"
.venv-physical/bin/python "$phase/plot_results.py"
```

Die Gruppen sind unabhängig und können auf zwei CPU-Kernen parallel laufen. Die Standard-Zwischenablage liegt im Phasenordner unter `run_phase53/`. Bei abweichendem Ort wird `--out PFAD` an `run_controls.py` und `--raw PFAD` an `summarize.py` übergeben. Temporäre Solverlogs und diese Zwischenablage bleiben außerhalb des Git-Verlaufs. In Git liegen die verdichteten Matrizen aller gültigen Designs, die rohen geschlossenen Perturbationen und die offenen numerischen Ableitungsvergleiche. Eine physikalisch gültige geschlossene Lösung kann zugleich eine fehlende oder nicht eindeutig gewählte analytische Kartenableitung haben. Die Pipeline kennzeichnet die jeweilige Einschränkung explizit.

Die nominalen Referenzen stammen aus `work/b2_operating_identifiability/simulation_runs.csv`. Die eingesetzten Finite-Differenzen sind an allen neun Punkten archiviert $h=0{,}001$ und frisch $h=0{,}00025$. Für REF kommen ältere Schrittweiten 0,0025, 0,005 und 0,01 hinzu. Für den leicht degradierten Reisepunkt bei $f_\eta=f_W=0{,}985$ wird zusätzlich $h=0{,}0001$ geschlossen gerechnet. Die vorgesehenen offenen Differenzen verwenden relative Schritte 0,0001 für alle vorgeschriebenen Koordinaten und beide Faktoren, für die beiden Faktoren zusätzlich 0,00005. Bei der offenen Interpolation war BODEN qualifiziert. Die offene Faktorisierung am Reisepunkt blieb auch am degradierten Zentrum singulär. Die Prüfung umfasst vor allem die Übereinstimmung der Ableitungssysteme, Vorzeichen über beide Richtungen und die Trennung von erwarteten Kennfeldknicken und Rechenfehlern.

Die PDF-Herleitung wurde mit `pdflatex` erzeugt. Derselbe Befehl ist für die Ausgabe und Querverweise zweimal aufzurufen.

- [Verifikationsbericht](SENSITIVITY_VERIFICATION_REPORT.md) · [Herleitung](PHYSICAL_MODEL_DERIVATION.pdf) · [LaTeX-Quelle](PHYSICAL_MODEL_DERIVATION.tex)
- [Lokale Matrizen](closure_blocks.csv) · [Zustände und Einheiten](operating_states.csv) · [Finite-Differenzen](total_finite_differences.csv) · [Freigabe der Ableitungen](analytic_gate.csv)
- [Informationsmaße](weighted_information.csv) · [Reproduktionsprüfung](verification.json) · [Literatur und Reichweite](RESEARCH_NOVELTY_AND_LIMITATIONS.md) · [Protokoll 5.3b](PHASE53B_PROTOCOL.md)
