# Phase 6.1 ausführen und prüfen

Aus dem Stammverzeichnis des Forschungsbranches starten. Die Skripte lesen ausschließlich die hier versionierten Modell- und Referenzdateien und den unveränderten pyCycle-Checkout. Kein DS05, keine Drive-Mounts, kein Zufallssampling. Die Hauptläufe verwenden Python 3.12.14 unter Linux. Die sechs Bibliotheksversionen stammen aus [Phase 5.3a](../b2_physical_sensitivity_model/requirements.txt).

## Archiv und Auswertung

```bash
python3.12 -m venv .venv61
source .venv61/bin/activate
python -m pip install -r work/b2_physical_sensitivity_model/requirements.txt
export OPENMDAO_REPORTS=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1
phase="$PWD/work/b2_constant_thrust_physics"
scratch=$(mktemp -d)
cd "$scratch"
python "$phase/verify.py"
python "$phase/analyze.py" --out "$scratch/results"
python "$phase/verify.py" --results "$scratch/results"
python "$phase/figures.py" --results "$scratch/results" --out "$scratch/figures"
```

Der erste Prüfaufruf benötigt nur NumPy und pandas. Die Auswertung importiert die Modellmodule mit ihren Abhängigkeiten. Python ohne Optimierungsflag verwenden, damit Assertions aktiv sind. Alle folgenden Befehle setzen dieselbe Shell mit den oben gesetzten Pfaden voraus.

## Vollständiger Modelllauf

```bash
git clone https://github.com/OpenMDAO/pyCycle.git "$scratch/pyCycle"
git -C "$scratch/pyCycle" checkout --detach 867f1d6acb340d5a9840ce5a53345aa8893ce133
for group in A B
do
  python "$phase/run.py" --repo "$scratch/pyCycle" --group "$group" --out "$scratch/raw" || exit 1
done
python "$phase/analyze.py" --raw "$scratch/raw" --out "$scratch/fresh"
python "$phase/verify.py" --raw "$scratch/raw" --results "$scratch/fresh"
python "$phase/figures.py" --results "$scratch/fresh" --out "$scratch/plots"
```

A und B können in separaten Prozessen mit eigenen Arbeitsverzeichnissen und gemeinsamem absolutem Ausgabeordner laufen. A beginnt bei REF und umfasst die drei Reisefälle sowie STEIG_TEILLAST. B startet vom gesunden Referenzmodell und rechnet STEIG_MITTEL, STEIG_TIEF, START und BODEN. Das Modell prüft die pyCycle-Revision, den unveränderten Quellstand und die Paketversionen. Die ursprüngliche Ausführung nutzte zwei Prozesse. Für parallele Läufe jede Gruppe genau einmal starten.

Die OpenMDAO-Warnung zur Behandlung der Newton-Gruppen als atomare Systeme ist eine Information zur Ableitungsberechnung. Der in REISE_M07 tatsächlich beobachtete Faktorisierungsfehler ist separat in raw/condition_A.csv enthalten. Die verkürzte Fehlerformatierung aus 5.3a verhindert dort lediglich eine teure diagnostische SVD. Fehlende Werte werden nicht imputiert. Bei ungültigen Endpunkten stoppt die Gesamtauswertung nach dem Solverbericht. In diesem Fall Rohdaten und Solverprotokoll prüfen, keine Grenzen nachträglich verändern.

## Datenwörterbuch

| Datei | Inhalt |
|---|---|
| raw/states_A.csv, raw/states_B.csv | 26 Fälle je Punkt. Modus T4 enthält gesund, drei Hauptfälle, acht Faktor- und zwei T4-Störungen. Modus Fn enthält gesund, drei Hauptfälle und acht Faktorstörungen. Vorzeichen im Fallnamen gilt für die Änderung des Faktors, bei T4 für die relative Änderung der Vorgabe. |
| raw/seeds_*.csv | Nominale Startlösungen nach REF, einschließlich möglicher Zwischenschritte. Keine zusätzlichen Messpunkte. |
| raw/totals_*.csv | Native Totalableitungen je Faktoreinheit und im T4-Modus zusätzlich je °R. Modus augmented ist die separat berechnete erweiterte Lösung. |
| raw/blocks_*.csv, raw/condition_*.csv | Skalierte A- und B-Matrizen aus A X = −B. Zeilenschlüssel FAR bis lpt_PRmap folgen den neun Gleichgewichten aus 5.3a, Fn ist die Schubzeile. Spalten FAR bis T4 sind Zustandsvariablen, eff und flow die zwei Parameter. Die Spaltenmaßstäbe stehen in den gesunden Rohzuständen. |
| results/operating_points.csv, results/comparison.csv | 72 Zustände inklusive gesunder Wiederholungen und 54 endliche Eingriffe für 23 Antworten. Alle Änderungen beziehen sich auf die gesunde T4-Lösung. Fn_minus_T4_pp ist die Differenz der prozentualen Antworten. residual_pp ist Ist minus lokale Prognose, left_residual_pp verwendet die linke Sekante. |
| results/solver_audit.csv, results/archive_check.csv | Bilanzen, SMN und historischer Kontrollvergleich. delta_F_lbf ist im T4-Modus eine freie Schubänderung. |
| results/derivative_checks.csv | 828 Vergleiche. fixed_T4 und chain enthalten die skalierten Ableitungen vor und nach Kompensation. direct_Fn ist der separate Schubmodus, augmented die erweiterte Rechnung. fd und coarse bezeichnen h = 0,00025 bzw. 0,001. Im T4-Modus prüft agreement die T4-Ableitungen. |
| results/verification.csv, results/sensitivity_matrix.csv | Freigabe je Punkt. dY_d ist die native Ableitung nach dem positiven Faktor, scaled die normierte Ableitung. Bei gesperrten Punkten bleiben diese Felder leer. Die linken Sekanten bleiben markiert verfügbar. |
| results/signatures.csv | all9 und reduced7 ohne TSFC und HPT. Nur differential ist als Ableitung freigegeben. finite_loss enthält die Änderung in Prozent bei −1 % je Spalte. |

Einheiten stehen im Spaltennamen oder in der [Herleitung](CONSTANT_THRUST_DERIVATIONS.pdf). W ist in den Rohdaten der Luftstrom in lbm/s, in der Herleitung der Vektor der Randbedingungen. Nc und beide Nmech sind in rpm. FAR, BPR, Mach, tatsächliche Wirkungsgrade und Kennfeldfaktoren sind dimensionslos. SMN ist in Prozent. T24, T30, T4, T48 und T5 sind Totaltemperaturen an LPC, HPC, Brennkammer, HPT bzw. LPT jeweils am Austritt. P24 und Pt sind absolute Gesamtdrücke, Ps30 ist statisch. Die SI-Zusatzspalten verwenden die Umrechnung aus der Herleitung. overall_eta_43 enthält den dimensionslosen Gesamtwirkungsgrad bei angenommenen 43 MJ/kg.

## PDF erstellen

```bash
for pass in 1 2
do
  pdflatex -halt-on-error -output-directory="$scratch" "$phase/CONSTANT_THRUST_DERIVATIONS.tex"
done
```

Die archivierte PDF wurde auf vier Seiten gerendert und visuell geprüft. Die Auswertung aus beiden Rohgruppen und die sieben Abbildungen waren beim erneuten Erzeugen identisch. REF wurde mit der finalen Skriptfassung einschließlich beider Betriebsmodi separat wiederholt. Alle 26 Zustandszeilen, 69 Ableitungszeilen, zehn Matrixzeilen und die Konditionszeile stimmten numerisch exakt überein. Die übrigen acht Punkte stammen aus dem vollständigen Gruppenlauf.
