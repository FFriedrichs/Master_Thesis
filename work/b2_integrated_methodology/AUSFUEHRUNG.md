# Phase 6.3a reproduzieren

Die Skripte benötigen den vollständigen Checkout mit den Vorgängerphasen. Sie greifen lesend auf das Archiv 6.2b, die HBTF-Schnittstellen und den J2-Profillöser auf main zu. Die separat gelesene AI-Phase 5.6a ist keine Laufzeitabhängigkeit. DS05-Dateien sind nicht erforderlich. Alle Schritte beginnen im Repository-Stamm und verwenden dieselbe Bash-Shell. Mit aktivierten Assertions ausführen.

## 1 · Umgebung und archivierte Prüfung

Linux, Python 3.12.14, [festgelegte Paketversionen](../b2_physical_sensitivity_model/requirements.txt). Zum Nachrechnen ein frisches Ziel außerhalb des Repositorys verwenden.

```bash
set -eu
src="$PWD/work/b2_integrated_methodology"
env62a="$PWD/work/b2_thermal_operating_envelope"
env62b="$PWD/work/b2_operating_margin_uncertainty"
scratch=$(mktemp -d)
python3.12 -m venv "$scratch/env"
source "$scratch/env/bin/activate"
python -m pip install -r work/b2_physical_sensitivity_model/requirements.txt
export OPENMDAO_REPORTS=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
cd "$scratch"
python "$src/verify_pilot.py" --parent
```

Der letzte Befehl überprüft die Elternphase und die archivierten Messungen, Lösungen, Residuen, Fehlerdefinitionen, Rangkontrollen und Fallzahlen. SHA-256 bezieht sich auf die exakten Bytes von fits.csv mit LF-Zeilenenden.

## 2 · Nur Rohdaten übernehmen und alle Ergebnisse neu aufbauen

```bash
prepare_diagnosis() {
  python "$src/prepare.py" --root "$1"
  python "$src/geometry.py" --root "$1"
}
assess_diagnosis() {
  python "$src/assess.py" --root "$1"
  python "$src/verify_pilot.py" --root "$1"
  python "$src/figures.py" --root "$1"
}
mkdir -p "$scratch/replay/results"
cp -R "$src/raw" "$scratch/replay/raw"
prepare_diagnosis "$scratch/replay"
assess_diagnosis "$scratch/replay"
diff -r "$src/results" "$scratch/replay/results"
diff -r "$src/figures" "$scratch/replay/figures"
```

Damit werden auch die gepaarten Beobachtungen und die inverse Schätzung neu erzeugt. Eine abweichende numerische Plattform kann letzte Nachkommastellen verändern. Bei geänderten Fits müssen die Folgezustände neu gerechnet werden. Einen Prüfsummenfehler nie durch Übernahme der neuen Prüfsumme in alte Rohdaten beheben.

## 3 · Vollständige HBTF-Rechnung

Benötigt den pyCycle-Quellstand und den Cache der Zentren und Differenzen von 6.2b. Der Referenzlauf verwendete bereits vorhandene Startvektoren. Falls diese nicht mehr vorliegen, baut der folgende Block die nötigen Dateien in einem neuen Verzeichnis auf. Er führt keine frühere komplette Störungsreihe aus. Die aus Git gelesenen Wahrheiten und Endpunkte bleiben dieselben.

```bash
git clone https://github.com/OpenMDAO/pyCycle.git "$scratch/pyCycle"
git -C "$scratch/pyCycle" checkout --detach 867f1d6acb340d5a9840ce5a53345aa8893ce133
cache="$scratch/cache"
for group in A B
do
  python "$env62a/baseline.py" --group "$group" --repo "$scratch/pyCycle" \
      --cache "$cache" --out "$scratch/anchors"
done
for point in START STEIG_MITTEL STEIG_TEILLAST
do
  for stage in model retry
  do
    python "$env62b/$stage.py" --repo "$scratch/pyCycle" --cache "$cache" \
        --point "$point" --out "$scratch/centers"
  done
done
```

Bei bestehendem Cache und bereits ausgecheckter pyCycle-Revision können die absoluten Pfade in cache und repo direkt gesetzt werden. Die Funktionen aus Abschnitt 2 müssen definiert sein.

```bash
repo="$scratch/pyCycle"
dst="$scratch/fresh"
run_hbtf_stage() {
  for point in START STEIG_MITTEL STEIG_TEILLAST
  do
    python "$src/$1.py" --repo "$repo" --cache "$cache" --point "$point" --out "$dst"
  done
}
run_hbtf_stage sensors
prepare_diagnosis "$dst"
run_hbtf_stage downstream
assess_diagnosis "$dst"
diff -r "$src/raw" "$dst/raw"
diff -r "$src/results" "$dst/results"
diff -r "$src/figures" "$dst/figures"
```

Die Modellläufe verwenden pyCycle 4.4.0 mit OpenMDAO 3.45.2. Zuerst werden die vollständigen Ableitungen bei festem Schub erzeugt. Die spätere Modellbewertung bleibt von der Messwertsimulation und Inversion getrennt. Zeitangaben in der Konsole sind keine Datenfelder. Bei einer fehlenden Freigabe die Fehlermeldung und Rohzeile prüfen. Die archivierte Verifikation erwartet den vollständigen erfolgreichen Versuchsplan.

## 4 · Dateien, Vorzeichen und Einheiten

| Dateien | Inhalt |
|---|---|
| raw/center_*, raw/totals_* | Neue Referenzabgleiche und native totale Ableitungen je Faktoreinheit bei konstantem Fn. |
| raw/engine_* | Alle Lösungsversuche einschließlich ungültiger Erstversuche. Schlüssel case, mode, Reihenfolge. i und j stammen aus der Referenzinitialisierung. Die tatsächlich eingesetzten Multiplikatoren stehen in eff und flow. |
| results/derivatives.csv | Vergleich der OpenMDAO-Ableitungen mit archivierten Fn-Endpunkten. Schritte 0,001 und 0,00025. |
| results/observations.csv | Drei Wahrheiten mit je drei Messungen. Seeds 6301 und 6302. Die Spalten gain und source dienen ausschließlich der Erzeugung und Prüfung. |
| results/fits.csv | Fallkennung, Gain-Ablesung, J2-Schätzung, Profilvergleich und Geometrie am Fit. Leere Ablesung bedeutet freier Gain. Gain relativ, Faktoren dimensionslos. |
| results/information.csv, geometry.csv | Eigenpaare am Zentrum, formale Arbeits-SD, Einheitsgradienten und Projektionen. Ein Eintrag der skalierten Schätzung entspricht einem Faktor-Prozentpunkt. |
| results/operators.csv | Pro Zeile eine Spalte des Fehleroperators und der abgeleiteten Antwort. Sensoreingänge in aufgehellten Einheiten. scaled_cal bezeichnet den Fehler der Gain-Ablesung geteilt durch 0,001. |
| results/cases.csv | Vorzeichen Schätzung minus Wahrheit. weak_free ist die Projektion auf die freie schwache Richtung, weak_own nutzt die methodeneigene Richtung. D ist die direkte Folge, L die lokale Fehlerprognose und R deren Differenz. center_R bezieht sich auf die absolute Prognose vom Zentrum. A/B/C siehe Pilotbericht. |
| results/paired.csv | Änderung des absoluten Fehlers, zweite Methode minus erste Methode. Negative Werte bedeuten Verbesserung. cal_stress vergleicht ausschließlich Plus. |
| results/summary.csv | MAE und Maxima sowie bedingte Stichprobengrößen je Größe. Die Gruppe noise umfasst Plus und Minus. Für fehlende gemeinsame Zulässigkeit bleiben Verbrauchsfelder leer. |
| results/verification.json | Physikalische Extremwerte und Zählung. active bezieht sich auf die Schätzbox, cells auf geänderte Interpolationszellen. |

MT in K, MF in lbf, q in kg/s. Die Berichtsumrechnung in mg/s verwendet den Faktor 10⁶. Die internen Wf-Werte unbeschränkter Bedarfsrechnungen sind für die Energiebilanz nötig. Es wird kein unerreichbarer Verbrauch als Betriebsergebnis ausgewiesen.

## 5 · Herleitung setzen

```bash
for pass in 1 2
do
  pdflatex -halt-on-error -output-directory="$scratch" "$src/INTEGRATED_DERIVATIONS.tex"
done
```

[Herleitung](INTEGRATED_DERIVATIONS.pdf) · [Numerische Prüfung](NUMERICAL_VERIFICATION.md) · [Ergebnisse](INTEGRATION_PILOT_REPORT.md)
