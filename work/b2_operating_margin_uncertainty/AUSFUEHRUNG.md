# Reproduktion der Phase 6.2b

Die Auswertung benötigt die vollständige Ordnerstruktur der Basis b4a219f147a1e26272b04958292d937701a34fc9 einschließlich der archivierten Ergebnisse. Python 3.12.14 unter Linux, [sechs festgelegte Paketversionen](../b2_physical_sensitivity_model/requirements.txt), keine Zufallsziehung. Assertions müssen aktiv sein. Die Befehle beginnen im Repository-Stamm. Die folgenden Blöcke verwenden dieselbe Shell.

## Bestehendes Archiv und Versionen prüfen

```bash
set -eu
phase="$PWD/work/b2_operating_margin_uncertainty"
parent="$PWD/work/b2_thermal_operating_envelope"
scratch=$(mktemp -d)
python3.12 -m venv "$scratch/env"
source "$scratch/env/bin/activate"
python -m pip install -r work/b2_physical_sensitivity_model/requirements.txt
export OPENMDAO_REPORTS=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
cd "$scratch"
python "$phase/../b2_constant_thrust_physics/verify.py"
python "$parent/verify.py"
python "$phase/audit.py"
```

Der letzte Aufruf prüft die archivierten Eingaben und Ergebnisse ohne Schreibzugriff auf das Archiv. Die Plan-Prüfsummen beziehen sich auf die exakten CSV-Bytes einschließlich LF-Zeilenenden.

## Alle Tabellen und Abbildungen aus den Rohdaten erzeugen

```bash
evaluate_uncertainty() {
  python "$phase/analyze.py" --root "$1" --out "$1/results"
  python "$phase/audit.py" --root "$1" --results "$1/results" --write
  python "$phase/plots.py" --results "$1/results" --out "$1/figures"
}
mkdir -p "$scratch/replay/results"
cp -R "$phase/raw" "$scratch/replay/raw"
python "$phase/design.py" --out "$scratch/replay"
evaluate_uncertainty "$scratch/replay"
diff -r "$phase/results" "$scratch/replay/results"
diff -r "$phase/figures" "$scratch/replay/figures"
```

Bei anderer Plattform können sich Schriftwiedergabe und letzte Dezimalstellen unterscheiden. In der archivierten Umgebung sind die Tabellen und Grafiken deterministisch. Für die Vollrechnung die Modellrevision prüfen und zunächst die Ausgangsvektoren der Phase 6.2a erzeugen. Falls diese noch vorliegen, genügen die passenden unveränderten Dateien aus deren Cache. Der hier dokumentierte Lauf nutzte die bereits erzeugten Startvektoren.

## Neue Modellrechnung

```bash
git clone https://github.com/OpenMDAO/pyCycle.git "$scratch/pyCycle"
git -C "$scratch/pyCycle" checkout --detach 867f1d6acb340d5a9840ce5a53345aa8893ce133
for group in A B
do
  python "$parent/baseline.py" --group "$group" --repo "$scratch/pyCycle" \
      --cache "$scratch/cache" --out "$scratch/anchors"
done
run_hbtf() {
  python "$phase/$1.py" --repo "$scratch/pyCycle" --cache "$scratch/cache" \
    --point "$2" --out "$scratch/fresh"
}
for p in START STEIG_MITTEL STEIG_TEILLAST REF
do
  run_hbtf model "$p"
  run_hbtf retry "$p"
  python "$phase/design.py" --out "$scratch/fresh" --point "$p"
  run_hbtf solve "$p"
done
for p in START STEIG_MITTEL
do
  run_hbtf repeat "$p"
done
evaluate_uncertainty "$scratch/fresh"
```

Je Betriebspunkt die Reihenfolge einhalten. Betriebspunkte können mit eigenen Arbeitsverzeichnissen und identischen absoluten Pfaden parallel laufen. Pro Neurechnung ein leeres Ziel verwenden. Die NumPy-Startvektoren sind temporäre Rechenhilfen. DS05 bleibt unberührt.

- **model.py** lädt die unveränderten Schnittstellen aus 6.1 und 6.2a. Einmalige Schubziele, feste Bedarfs- und Grenzprobleme, unterschiedliche Startvektoren für die Wiederholungen an den inneren Zentren, Rangblöcke und Differenzenendpunkte. Der bedingte REF-Test verwendet zur Prognose die schon vorliegenden einseitigen Werte aus 6.2a.
- **retry.py** wiederholt einen abgewiesenen Differenzenendpunkt über einen halben Zwischenschritt. Die ursprüngliche Zeile bleibt erhalten. Bei fehlender gültiger Referenz endet die Freigabe mit einem Fehler. Kein Austausch des Falls.
- **design.py** prüft die lokalen Ableitungen und schreibt Zentrum, Faktorpaare und Margenprognosen vor jeder zugehörigen Versuchsreihe. Die Verbrauchsprognose ist durch die gespeicherte Zeile des Jacobians und die Störung festgelegt. Sie wird erst für das zulässige Paar in eine Verbrauchsänderung umgerechnet.
- **solve.py** löst das komplette Modell in beiden Modi. Bereits geprüfte Lösungsvektoren dienen als Startwerte. Ein lokales Polynom bis Grad vier in den beiden Faktorabweichungen interpoliert ausschließlich den Startvektor aus höchstens 32 benachbarten Vektoren. Bei REF startet der Löser direkt am Zentrum. Auch bei null äußeren Newton-Schritten erfolgen die Subsystemlösung und die erneute Residual- und Bilanzprüfung. Bei einem Fehler folgt ein Versuch vom Zentrum. Bei identischen Parametern, Lastvorgaben und Flugbedingungen werden identische Grenzprobleme nur einmal gelöst. Die Zuordnung zu jeder Störung bleibt archiviert.
- **repeat.py** rechnet die acht Hauptvergleiche für H3 mit beiden Modi direkt vom Zentrum erneut. Die Zusatzkontrolle ersetzt keine Hauptrechnung. Die Schwellen für H1 und H2 stammen allein aus den vorherigen Zentrumswiederholungen.
- **analyze.py**, **audit.py** und **plots.py** führen die Rechnungen zusammen, prüfen die Fallzählung und erzeugen die Berichte in Tabellenform sowie die vier Grafiken.

## Datenwörterbuch

| Datei | Inhalt |
|---|---|
| raw/references_*.csv, raw/blocks_*.csv | Zentren, Wiederholungen, Störungen beider Achsen und skalierte offene Matrizen wie in 6.2a. Die Zeilen demand_plus und demand_minus konstruieren die Ziele. cap ist die gemeinsame Grenze und erzeugt auch das Ziel für edge. |
| raw/retry_*.csv, raw/repeat_*.csv | Zusätzliche FD-Rechnungen sowie separate Kontrolle der Initialisierung. |
| raw/solves_*.csv, raw/links_*.csv | Alle Versuche je Modellproblem. Der Schlüssel ist Dateipunkt, case und mode. attempt 0 bzw. 1 bezeichnet Erst- und Wiederholungsversuch. links verbindet jede sid mit beiden Problemen und der SHA-256-Prüfsumme ihres Plans. |
| results/centers_*.csv, results/ranks_*.csv, results/fd_*.csv | Lokale Antwort pro steigender Faktoreinheit, absolute Wiederholungsabweichungen, Rang- und Differenzenprüfung. q ist im Defizit operativ undefiniert. FD-Zeilen zum unbeschränkten q dienen allein der numerischen Prüfung. |
| results/plan_*.csv | Exakte synthetische Szenarien. e und w bezeichnen Effizienz und Durchsatz. ee, ew sind die Störungen, be, bw der Bias, s die Skala. n und t sind Normale und Tangente. Bei Richtungsfällen sind die Ensembleparameter inaktiv. |
| results/scenarios.csv | Eine Zeile je sid. A ist die wahre Entscheidung, B die nichtlineare Schätzung und C die lineare Prognose. raw_delta zeigt direkte Differenzen auch bei widersprüchlicher Nullzone. D, L und R bezeichnen freigegebene direkte Differenz, lokale Prognose und Rest. Einheiten MT in K, MF in lbf, q in kg/s. |
| results/h1_pairs.csv, h1.csv, h2.csv, h3.csv | Ausschlussgründe der Quotienten, Tests je Zentrum, Reserve, Skala bzw. Radius. Kleine Fallzahlen oder fehlende Freigaben bleiben offen. |
| results/ensemble_moments.csv | Obere Dreiecksmatrix je Ensemble. Mittel und Standardabweichung beziehen sich auf first. Die Kovarianz bezieht sich auf first und second. margins umfasst die Reserven, fuel_common alle drei Größen auf der gemeinsamen Verbrauchsmenge. |
| results/errors.csv, confusion.csv | Kennzahlen je Zentrum, Gestaltung und Übergang sowie 3×3-Entscheidungsmatrizen. Je Gruppierung separat lesen. Spalten wie infeasible_feasible bezeichnen Bezug gefolgt von Vorhersage. |
| results/solver_audit.csv, failures.csv, center_restart_check.csv, verification.json | Numerische Prüfungen einschließlich verworfener Versuche und Abweichungen beim Neustart. Leere numerische Felder bedeuten undefiniert, nicht erhoben oder nicht anwendbar. |

Die Rohgrößen haben die [Einheiten und Stationen von 6.2a](../b2_thermal_operating_envelope/AUSFUEHRUNG.md). W im Roharchiv ist der Eintrittsstrom. Im T4-Modus ist required_lbf lediglich ein Vergleichswert des früheren Sollpunktes. Die jeweilige Anforderung steht in goal und im Fn-Modus. Bei STEIG_TEILLAST heißt der zugehörige Grenzpunkt STEIG_MITTEL. Die Brennstoffterme unbeschränkter Rohzustände sind für die thermodynamischen Bilanzen erforderlich.

## PDF aus dem LaTeX-Quelltext

```bash
for pass in 1 2
do
  pdflatex -halt-on-error -output-directory="$scratch" "$phase/DIAGNOSTIC_TO_ENERGY_DERIVATIONS.tex"
done
```

## Zusätzliche Ausgabefelder

In scenarios.csv ist delivered_A_lbf, delivered_B_lbf bzw. delivered_C_lbf der auf den geforderten Schub begrenzte Wert in lbf bei eindeutigem Status. M_F bleibt signiert. In h3.csv prüft result die vollständigen direkten Margendifferenzen je glatter Zelle. with_classification zeigt zusätzlich, ob der Vergleich bei Forderung nach vier eindeutigen Betriebsentscheidungen Bestand hätte. Eine widersprüchliche Nullbandklasse lässt die zugrunde liegenden gelösten Margen ablesbar. Eine fehlende Astprüfung würde bereits die direkten Differenzen sperren.
