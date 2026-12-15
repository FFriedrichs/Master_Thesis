# Phase 6.2a reproduzieren

Linux, Python 3.12.14, pyCycle 4.4.0, OpenMDAO 3.45.2 und die [Paketversionen aus Phase 5.3a](../b2_physical_sensitivity_model/requirements.txt). Nur die Modellmodule und die archivierten HBTF-Fälle werden gelesen. Kein Zufall, keine DS05-Dateien. Die Assertions müssen aktiv sein. Die Befehle beginnen im Repository-Stamm. Die folgenden Blöcke verwenden dieselbe Shell.

## Archiv prüfen und neu auswerten

```bash
set -eu
phase="$PWD/work/b2_thermal_operating_envelope"
scratch=$(mktemp -d)
python3.12 -m venv "$scratch/env"
source "$scratch/env/bin/activate"
python -m pip install -r work/b2_physical_sensitivity_model/requirements.txt
export OPENMDAO_REPORTS=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
cd "$scratch"
python "$phase/../b2_constant_thrust_physics/verify.py"
python "$phase/verify.py"
evaluate_envelope() {
  python "$phase/margins.py" --raw "$1" --out "$2"
  python "$phase/derivatives.py" --raw "$1" --out "$2"
  python "$phase/verify.py" --raw "$1" --results "$2" --write
  python "$phase/plots.py" --raw "$1" --results "$2" --out "$3"
}
evaluate_envelope "$phase/raw" "$scratch/results" "$scratch/figures"
diff -r "$phase/results" "$scratch/results"
```

Der direkte Archivtest schreibt ohne --write keine Ergebnisdatei. Die Texttabellen werden mit bis zu 14 signifikanten Stellen gespeichert. Bei anderer BLAS- oder Betriebssystemversion können sich die letzten Stellen, einzelne Iterationszahlen und erforderliche Zwischenschritte ändern. Dann die numerischen Kriterien im [Protokoll](PHASE62A_PROTOCOL.md) prüfen. Die Auswertung erwartet alle Pflichtfälle und bricht bei unvollständiger Freigabe mit einem Fehler ab. Die Prüfung der vorliegenden Studie umfasst auch den Vergleich mit 6.1.

## Alle HBTF-Zustände neu rechnen

```bash
git clone https://github.com/OpenMDAO/pyCycle.git "$scratch/pyCycle"
git -C "$scratch/pyCycle" checkout --detach 867f1d6acb340d5a9840ce5a53345aa8893ce133
for stage in baseline envelope midpoints
do
  for group in A B
  do
    python "$phase/$stage.py" --repo "$scratch/pyCycle" \
      --cache "$scratch/cache" --out "$scratch/raw" --group "$group"
  done
done
evaluate_envelope "$scratch/raw" "$scratch/new_results" "$scratch/new_figures"
```

Jede Neurechnung verwendet einen leeren Ausgabeordner. Die Gruppen einer Stufe können in separaten Prozessen mit eigenen Arbeitsverzeichnissen und gemeinsamen absoluten Pfaden laufen. Vor der nächsten Stufe beide Gruppen abschließen. Die ursprüngliche Ausführung nutzte zwei Prozesse für die Hauptläufe. Die zur Initialisierung gespeicherten NumPy-Vektoren sind temporär und werden von baseline.py und envelope.py neu erzeugt. Die Prüfung der vorgegebenen pyCycle-Revision ist in der bestehenden Modellschnittstelle enthalten.

Die Modellrechnung verwendet die unveränderten Module aus 6.1 und deren Abhängigkeiten. In baseline.py entsprechen A und B der historischen Aufteilung. In envelope.py stehen REF, REISE_M07 und START für die drei Bedingungen der Gruppe A, STEIG_MITTEL, STEIG_TIEF und BODEN für B. Die Namen der zugeordneten Teillasten stehen in PATHS. Die Wiederholungen und die Grenzfälle benutzen verschiedene Balance-Ports, daher werden nur gemeinsame Modellausgaben zwischen den Modi übertragen. Die Formulierung der OpenMDAO-Fehlermeldung zu singulären Matrizen ist wie in 6.1 verkürzt. Die Newton- und Linearsolver sind unverändert. Die OpenMDAO-Warnung zu atomaren Solvergruppen betrifft die Ableitungsberechnung.

## Dateien lesen

| Pfad | Inhalt und Schlüssel |
|---|---|
| raw/baseline_*.csv | 72 Nachrechnungen. case bezeichnet healthy, eff, flow oder both. max_relative_gap vergleicht 35 Werte je Fall. |
| raw/required_*.csv | 81 unbeschränkte Lösungen bei festem gesundem Sollschub. 36 Zeilen aus dem neuen Basislauf wiederverwendet. T4_MAX hat in diesem Modus keine Funktion. |
| raw/loads_*.csv, raw/midpoints_*.csv | Lastfortsetzung je Flugbedingung. cmd_R ist die Zieltemperatur. previous_T und depth dokumentieren die Fortsetzung. midpoints enthält gesunde Kontrollrechnungen für zusätzliche T4-Stützstellen nach einer Schrittteilung. D..._e, D..._w und D..._u bezeichnen Totale nach Effizienzfaktor, Durchsatzfaktor und Lastvorgabe in nativen Einheiten. |
| raw/attempts_*.csv | Verworfene Versuche mit Grund und Residuen. Dateien entstehen nur bei Bedarf. |
| raw/endpoints_*.csv, raw/open_*.csv | Separate Differenzenendpunkte mit Achse 0 für Effizienz und 1 für Durchsatz, Schritt und Vorzeichen. i,j markieren hier das Zentrum, eff und flow die tatsächliche Störung. a0_0 bis a9_8 sind die skalierten Einträge der offenen Matrix. |
| results/envelope.csv | Haupttabelle mit 81 Fällen. point benennt die Sollanforderung, path die zugehörige Lastkurve. i,j sind Verluste in Prozent. required_ bezeichnet den unbeschränkten Bedarf, limit_ den erreichbaren Grenzzustand. demand_T4_constraint gilt für die Anforderung, max_constraint für die Grenze. |
| results/paths.csv, results/branch_steps.csv | Prüfung je Pfad und sortiertes Nachbarpaar. within_limit trennt die erlaubte Last von der unbeschränkten Fortsetzung. Gleiche T4 liefert keine Sekante. |
| results/solver_audit.csv, results/verification.json | Physikalische Prüfgrößen und zusammengefasste Kontrolle. Die Zeilen für wiederverwendete Hauptfälle werden nur einmal gezählt. |
| results/finite_changes.csv | Änderung gegen gesund, zusätzliche Schritte um einen Prozentpunkt und Interaktion. Die Einheit folgt der Ausgabe. Leere Werte bei fehlender Vergleichsecke. |
| results/jacobian_rank.csv | Matrixränge und Konditionen. anchor bezeichnet die gesunde 6.1-Referenz, T4 und Fn die vier zusätzlichen Abgleiche. |
| results/derivative_steps.csv, results/local_sensitivities.csv | Native Steigungen pro positiver Faktoreinheit, Quelle, einseitige und zentrale Sekanten sowie normierte Abweichungen. MT in K, MF in lbf, fuel in kg/s. automatic ist ein Prüfwert der gewählten Zelle. Nur derivative enthält freigegebene Werte. |
| results/gradients.csv, results/linear_vs_grid.csv | Zeilenvektoren, Steigungen der Niveaulinien, Winkel, Randidentität und endliche Änderungen gegen die gesunde Tangente. remainder ist direkt minus linear. |
| figures/*.png | Diskrete Raster ohne Interpolation, Interaktionsvergleich und Lastkurven. |

In den Rohdaten steht W für den Luftmassenstrom in lbm/s, in der Herleitung für die Flugbedingungen. FAR und BPR sind dimensionslos. Nc_rpm ist die mechanische Kerndrehzahl, lp_Nmech die mechanische Fan-Drehzahl in rpm. Die korrigierte Kennfelddrehzahl hat eine eigene Spalte. HPC_shaft_power_hp wird positiv als Leistungsbedarf geführt, HPT_power_hp als Abgabe. hpc_PR ist der Totaldruckquotient direkt über den HPC. Ps30 ist statisch. hpc_eff ist der tatsächliche Wirkungsgrad, SMN ein modellinterner Indikator in Prozent. T4, T48 und T5 stehen für die Totaltemperaturen nach Brennkammer, HPT und LPT. Die SI-Umrechnung steht in der [Herleitung](OPERATING_ENVELOPE_DERIVATIONS.pdf).

Im T4-Modus bezieht sich required_lbf auf den Namen der Lastkurve. Der Vergleich mit jeder einzelnen Teillast erfolgt erst in envelope.csv. Die Rohzustände enthalten den Brennstoffterm für die Bilanz auch bei unbeschränkt gerechneten Überschreitungen. Die operativen Verbrauchsfelder bleiben bei Defizit leer.

## Herleitung übersetzen

```bash
for pass in 1 2
do
  pdflatex -halt-on-error -output-directory="$scratch" "$phase/OPERATING_ENVELOPE_DERIVATIONS.tex"
done
```
